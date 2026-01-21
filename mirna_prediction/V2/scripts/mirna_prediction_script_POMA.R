############################################################
## miRNA prediction pipeline (miRNA enrichment + z_soft specificity)
## ---------------------------------------------------------------------
## Goal:
##   Predict candidate miRNAs that may be UPregulated by:
##     (1) testing whether their predicted targets are enriched among
##         significantly DOWNregulated genes (from DESeq2), and
##     (2) prioritising miRNAs whose downregulated targets are relatively
##         "specific" to them using a specificity score (z_soft).
##
##   For a miRNA i, consider only its targets that are DOWNregulated.
##     beta_i     = number of downregulated targets of miRNA i
##     soft_sum_i = sum over down targets g of (1 / degree(g))
##     z_soft_i   = soft_sum_i / beta_i
##
## Inputs:
##   - data/deseq2_results.csv
##   - data/targetscan_context_scores.csv  (RAW TargetScan context++ table)
##       must contain: target gene symbol, mirna, weighted context++ score
##       tax id column is optional (if present, human is 9606)
##
## Outputs:
##   1) data/targetscan_mirna_edges.tsv
##      Two-column edge list: mirna    target_gene
##   2) data/predicted_upregulated_miRNAs.tsv
##      Per-miRNA enrichment + z_soft + candidate flag
############################################################

library(data.table)

############################################################
## 0) USER SETTINGS (paths + thresholds)
############################################################

# --- Input files ---
deseq_path <- file.path("data", "deseq2_results.csv")

# IMPORTANT: RAW TargetScan table (NOT the 2-col edges)
targetscan_raw_path <- file.path("data", "targetscan_mirna_targets.csv")

# --- Output files ---
out_edges   <- file.path("data", "targetscan_mirna_edges.tsv")
out_results <- file.path("data", "predicted_upregulated_miRNAs.tsv")
out_debug   <- file.path("data", "DEBUG_counts.txt")

# --- Thresholds (tune as needed) ---
alpha <- 0.05                  # DE significance
species_tax_id <- 9606         # human taxonomy ID (change if needed)
wcs_threshold <- -0.2          # TargetScan filter (more negative = stronger)
min_targets_in_universe <- 20  # ignore miRNAs with very small target sets
min_k <- 5                     # minimum overlap with down genes to consider
fold_enrich_threshold <- 1.5   # enrichment effect size threshold
fdr_threshold <- 0.05          # statistical threshold
zsoft_threshold <- 0.1         # soft specificity threshold (recommended default based on Chen et al., 2013)

############################################################
## Helper: find a column name from candidates
############################################################
pick_col <- function(nms, candidates) {
  hit <- intersect(candidates, nms)
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

############################################################
## 1) READ DESeq2 + define DOWN genes + UNIVERSE (SYMBOLS)
############################################################

deg <- fread(deseq_path)
setnames(deg, trimws(names(deg)))   # fixes "baseMean " -> "baseMean" etc.

# In your dataset, gene_id contains gene symbols. Standardise.
deg[, gene_symbol := toupper(trimws(as.character(gene_id)))]

# Downregulated genes: padj < alpha AND log2FC < 0
down_genes <- deg[
  !is.na(padj) & padj < alpha &
    !is.na(log2FoldChange) & log2FoldChange < -1.5 &
    !is.na(gene_symbol) & gene_symbol != "",
  unique(gene_symbol)
]

# Universe: all genes tested (background)
universe_genes <- deg[
  !is.na(gene_symbol) & gene_symbol != "",
  unique(gene_symbol)
]

cat("Down genes:", length(down_genes), "\n")
cat("Universe genes:", length(universe_genes), "\n")

############################################################
## 2) READ RAW TargetScan table and build clean edges
############################################################

ts <- fread(targetscan_raw_path)
setnames(ts, trimws(names(ts)))
setnames(ts, make.names(names(ts)))  # R-safe names

# Identify relevant columns robustly
gene_symbol_col <- pick_col(names(ts), c("target_gene", "Gene.Symbol", "GeneSymbol"))
mirna_col       <- pick_col(names(ts), c("mirna", "miRNA", "miRNA.family", "miRNA_family"))
tax_id_col      <- pick_col(names(ts), c("Gene.Tax.ID", "Species.ID", "Tax.ID", "TaxID"))

# Weighted context++ score column often becomes "weighted.context..score"
wcs_candidates <- grep("weighted.*context.*score", names(ts), value = TRUE)
wcs_col <- if (length(wcs_candidates) > 0) wcs_candidates[1] else NA_character_

# If weighted score is not found, fall back to any context score column
if (is.na(wcs_col)) {
  ctx_candidates <- grep("context.*score", names(ts), value = TRUE)
  wcs_col <- if (length(ctx_candidates) > 0) ctx_candidates[1] else NA_character_
}

stopifnot(!is.na(gene_symbol_col), !is.na(mirna_col), !is.na(wcs_col))

cat("TargetScan columns used:\n")
cat("  gene_symbol_col:", gene_symbol_col, "\n")
cat("  mirna_col      :", mirna_col, "\n")
cat("  tax_id_col     :", ifelse(is.na(tax_id_col), "<none>", tax_id_col), "\n")
cat("  score_col      :", wcs_col, "\n")

# Build tidy TargetScan table
targets <- ts[, .(
  target_gene = toupper(trimws(as.character(get(gene_symbol_col)))),
  mirna       = trimws(as.character(get(mirna_col))),
  w_context   = suppressWarnings(as.numeric(get(wcs_col))),
  tax_id      = if (!is.na(tax_id_col)) suppressWarnings(as.integer(get(tax_id_col))) else NA_integer_
)]

# Clean
targets <- targets[
  !is.na(target_gene) & target_gene != "" &
    !is.na(mirna) & mirna != "" &
    !is.na(w_context)
]

# Tax filter if present
if (!all(is.na(targets$tax_id))) {
  targets <- targets[tax_id == species_tax_id]
}

# Score filter (stronger sites = more negative)
targets <- targets[w_context <= wcs_threshold]

# Restrict to DE universe (ensures consistent background)
targets <- targets[target_gene %in% universe_genes]

# Collapse duplicates: keep best (most negative) score per miRNA-gene
setorder(targets, mirna, target_gene, w_context)
targets_best <- targets[, .SD[1], by = .(mirna, target_gene)]

# Write 2-col edge list
fwrite(targets_best[, .(mirna, target_gene)], out_edges, sep = "\t")
cat("Wrote edge list:", out_edges, "rows =", nrow(targets_best), "\n")

############################################################
## 3) ENRICHMENT: are miRNA targets over represented in DOWN regulated genes?
############################################################

mirna_target_enrichment <- function(down_genes, edges_dt, universe_genes, min_targets_in_universe = 20) {
  down_genes <- unique(toupper(trimws(as.character(down_genes))))
  universe_genes <- unique(toupper(trimws(as.character(universe_genes))))
  
  edges_dt <- as.data.table(edges_dt)
  stopifnot(all(c("mirna", "target_gene") %in% names(edges_dt)))
  
  # Ensure down genes are subset of universe
  down_genes <- intersect(down_genes, universe_genes)
  
  # Restrict edges to universe
  edges_dt <- edges_dt[target_gene %in% universe_genes]
  
  N <- length(universe_genes)
  n <- length(down_genes)
  
  # m = targets in universe per miRNA
  dt_m <- edges_dt[, .(m = uniqueN(target_gene)), by = mirna]
  
  # k = overlap with down genes per miRNA
  dt_k <- edges_dt[target_gene %in% down_genes, .(k = uniqueN(target_gene)), by = mirna]
  
  res <- merge(dt_m, dt_k, by = "mirna", all.x = TRUE)
  res[is.na(k), k := 0L]
  
  # Filter small target sets
  res <- res[m >= min_targets_in_universe]
  
  # Hypergeometric right-tail P(X >= k)
  res[, p := phyper(k - 1, m, N - m, n, lower.tail = FALSE)]
  
  # Expected overlap under null
  res[, expected := n * (m / N)]
  
  # Fold enrichment
  res[, fold_enrichment := (k / n) / (m / N)]
  
  # Odds ratio from 2x2 table
  res[, `:=`(
    a = k,
    b = m - k,
    c = n - k,
    d = (N - m) - (n - k)
  )]
  res[, odds_ratio := (a * d) / pmax(1, b * c)]
  
  # Multiple testing correction
  res[, fdr := p.adjust(p, method = "BH")]
  
  setorder(res, fdr, -fold_enrichment, -k)
  res[]
}

edges <- fread(out_edges)
enrich_res <- mirna_target_enrichment(down_genes, edges, universe_genes, min_targets_in_universe)

############################################################
## 4) z_soft specificity score (POMA prioritisation)
############################################################

compute_z_soft <- function(edges_dt, down_genes) {
  edges_dt <- as.data.table(edges_dt)
  down_genes <- unique(toupper(trimws(as.character(down_genes))))
  
  edges_dt[, target_gene := toupper(trimws(as.character(target_gene)))]
  edges_dt <- unique(edges_dt[, .(mirna, target_gene)])
  
  # Degree of each gene = number of miRNAs that target it in this network
  gene_degree <- edges_dt[, .(degree = uniqueN(mirna)), by = target_gene]
  
  # Only edges to downregulated genes
  down_edges <- edges_dt[target_gene %in% down_genes]
  if (nrow(down_edges) == 0) {
    return(data.table(
      mirna = character(),
      beta = integer(),
      soft_sum = numeric(),
      mean_degree = numeric(),
      z_soft = numeric()
    ))
  }
  
  down_edges <- merge(down_edges, gene_degree, by = "target_gene", all.x = TRUE)
  
  # beta = number of DOWN targets per miRNA
  beta_dt <- down_edges[, .(beta = uniqueN(target_gene)), by = mirna]
  
  # soft_sum = sum(1/degree) across DOWN targets
  soft_dt <- down_edges[, .(
    soft_sum    = sum(1 / degree),
    mean_degree = mean(degree)
  ), by = mirna]
  
  res <- merge(beta_dt, soft_dt, by = "mirna", all.x = TRUE)
  res[is.na(soft_sum), soft_sum := 0]
  res[, z_soft := ifelse(beta > 0, soft_sum / beta, 0)]
  
  setorder(res, -z_soft, -beta)
  res[]
}

zsoft_res <- compute_z_soft(edges, down_genes)

############################################################
## 5) MERGE: enrichment + z_soft + candidate calling
############################################################

final <- merge(enrich_res, zsoft_res, by = "mirna", all.x = TRUE)

# Fill missing values
final[is.na(beta), beta := 0L]
final[is.na(soft_sum), soft_sum := 0]
final[is.na(z_soft), z_soft := 0]
# mean_degree can stay NA if beta==0

# Candidate definition (adjust thresholds to taste)
final[, candidate := (
  fdr <= fdr_threshold &
    fold_enrichment >= fold_enrich_threshold &
    k >= min_k &
    z_soft >= zsoft_threshold
)]

# Order with candidates first, then best stats
setorder(final, -candidate, fdr, -fold_enrichment, -k, -z_soft)

# Save final ranked table
fwrite(final, out_results, sep = "\t")
cat("Wrote ranked miRNA table:", out_results, "\n")

############################################################
## 6) DEBUG SUMMARY
############################################################

dbg <- c(
  paste("DESeq2 universe genes:", length(universe_genes)),
  paste("DESeq2 down genes:", length(down_genes)),
  paste("Edge list rows:", nrow(edges)),
  paste("Unique miRNAs:", uniqueN(edges$mirna)),
  paste("Unique target genes:", uniqueN(edges$target_gene)),
  paste("Candidates passing filter:", sum(final$candidate)),
  paste("Thresholds: wcs<=", wcs_threshold,
        "; z_soft>=", zsoft_threshold,
        "; fold_enrichment>=", fold_enrich_threshold,
        "; fdr<=", fdr_threshold,
        "; min_k>=", min_k)
)
writeLines(dbg, out_debug)
cat("Wrote debug summary:", out_debug, "\n")

############################################################
## 7) PRINT TOP RESULTS
############################################################

print(head(final, 30))
