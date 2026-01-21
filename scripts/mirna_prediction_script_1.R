############################################################
## miRNA prediction from downregulated genes using TargetScan
## ---------------------------------------------------------
## Idea:
##  If a miRNA is UPregulated, its targets tend to be DOWNregulated.
##  So we test: are the predicted targets of each miRNA overrepresented
##  among the significantly downregulated genes?
##
## Inputs:
##  1) DESeq2 results:  data/deseq2_results.csv
##     - gene_id           : gene identifier (in your file this is SYMBOL)
##     - padj              : adjusted p-value
##     - log2FoldChange    : DESeq2 log2 fold change
##     - baseMean          : mean normalized counts (not used here)
##
##  2) TargetScan context++ file exported to CSV:
##     data/targetscan_mirna_targets.csv
##     Expected columns (or close variants):
##     - target_gene (gene symbol)
##     - mirna
##     - Gene Tax ID (9606 for human)
##     - weighted context++ score (more negative = stronger repression)
##
## Outputs:
##  1) data/targetscan_mirna_edges.tsv
##     Two-column edge list: mirna   target_gene
##
##  2) data/predicted_upregulated_miRNAs.tsv
##     Per-miRNA enrichment results (FDR, fold-enrichment, overlap counts)
##      - mirna            : miRNA identifier
##      - m                : number of target genes for that miRNA in the universe
##      - k                : number of those targets that are downregulated (overlap)
##      - p                : hypergeometric right-tail p-value P(X >= k)
##      - expected         : expected overlap under null = n * (m / N)
##      - fold_enrichment  : (k/n) / (m/N)
##      - a, b, c, d        : 2×2 table cell counts used for odds ratio
##      - odds_ratio       : (a*d)/(b*c) effect size (targets enriched in down genes)
##      - fdr              : BH-adjusted p-value across all tested miRNAs
############################################################

library(data.table)

############################################################
## 1) Read DESeq2 results and define:
##    - downregulated genes (padj < alpha & log2FC < 0)
##    - universe genes (all genes tested in DESeq2 results file)
############################################################

deg <- fread(file.path("data", "deseq2_results.csv"))

# Your DESeq2 export has a trailing space in baseMean header ("baseMean ").
# This line trims all column names so we can reliably refer to them.
setnames(deg, trimws(names(deg)))

# IMPORTANT:
# In your DE file, gene_id contains GENE SYMBOLS (e.g., RPS4Y1, MEG3).
# We standardize them (uppercase + trim whitespace) so matching works.
deg[, gene_symbol := toupper(trimws(as.character(gene_id)))]

# Threshold for defining significant DE genes
alpha <- 0.05

# Downregulated gene set (used as "hits" in enrichment)
down_genes <- deg[
  !is.na(padj) & padj < alpha &
    !is.na(log2FoldChange) & log2FoldChange < 0 &
    !is.na(gene_symbol) & gene_symbol != "",
  unique(gene_symbol)
]

# Universe gene set (background for enrichment)
# Recommended: use ALL genes tested, not only significant ones.
universe_genes <- deg[
  !is.na(gene_symbol) & gene_symbol != "",
  unique(gene_symbol)
]

cat("Down genes:", length(down_genes), "\n")
cat("Universe genes:", length(universe_genes), "\n")


############################################################
## 2) Read TargetScan file and build an edge list:
##    mirna -> target_gene
##
## Steps:
##  a) read file and clean column names
##  b) extract columns (gene symbol, miRNA, tax ID, score)
##  c) filter:
##     - remove empty rows
##     - keep score present
##     - keep human (tax_id == 9606) if available
##     - keep stronger predictions (weighted context++ <= threshold)
##     - keep genes that exist in our DESeq2 universe (important!)
##  d) collapse duplicates:
##     TargetScan can list multiple sites/transcripts for same miRNA-gene.
##     We keep the "best" (most negative) weighted context++ per miRNA-gene.
############################################################

ts <- fread(file.path("data", "targetscan_mirna_targets.csv"))

# Clean headers (remove leading/trailing spaces, convert to R-safe names)
setnames(ts, trimws(names(ts)))
setnames(ts, make.names(names(ts)))

# --- Column mapping ---
# Your file uses "target_gene" for the gene symbol column.
# After make.names() it typically stays "target_gene".
gene_symbol_col <- "target_gene"

# miRNA column is "mirna" in your file.
mirna_col <- "mirna"

# Tax ID column (human = 9606). In your screenshot it was "Gene Tax ID".
# After make.names(), that becomes "Gene.Tax.ID"
tax_id_col <- "Gene.Tax.ID"

# Weighted context++ score column:
# It often becomes something like "weighted.context..score" after make.names()
wcs_col <- grep("weighted.*context.*score", names(ts), value = TRUE)[1]

# If the gene symbol column is not found under that exact name, try alternatives
if (!gene_symbol_col %in% names(ts)) {
  gene_symbol_col <- intersect(c("target_gene", "Gene.Symbol", "GeneSymbol"), names(ts))[1]
}

# Safety checks so you fail fast with a helpful error instead of silent 0 rows
stopifnot(!is.na(wcs_col), gene_symbol_col %in% names(ts), mirna_col %in% names(ts))

# Create a tidy table with consistent column names
targets <- ts[, .(
  gene_symbol = toupper(trimws(as.character(get(gene_symbol_col)))),
  mirna       = trimws(as.character(get(mirna_col))),
  w_context   = suppressWarnings(as.numeric(get(wcs_col))),
  tax_id      = if (tax_id_col %in% names(ts)) suppressWarnings(as.integer(get(tax_id_col))) else NA_integer_
)]

# Remove obviously unusable rows
targets <- targets[
  !is.na(gene_symbol) & gene_symbol != "" &
    !is.na(mirna) & mirna != ""
]

# Drop rows where the score did not parse as numeric
targets <- targets[!is.na(w_context)]

# Keep only human predictions if tax_id exists (9606 = Homo sapiens)
# If tax_id column is missing or NA, this line keeps everything.
targets <- targets[is.na(tax_id) | tax_id == 9606]

# Filter by prediction strength:
# More negative weighted context++ score = stronger predicted repression.
# Start with -0.2 (common) but you can tune:
#  -0.1 (less strict), -0.3 (more strict), etc.
wcs_threshold <- -0.2
targets <- targets[w_context <= wcs_threshold]

# IMPORTANT:
# Restrict to genes in your DESeq2 universe so enrichment background is consistent.
targets <- targets[gene_symbol %in% universe_genes]

# Collapse duplicate miRNA-gene pairs:
# Keep the "best" site (most negative score) for each mirna-gene pair.
setorder(targets, mirna, gene_symbol, w_context)  # ascending => most negative first
targets_best <- targets[, .SD[1], by = .(mirna, gene_symbol)]

# Write a simple 2-column edge list for downstream enrichment
out_edges <- file.path("data", "targetscan_mirna_edges.tsv")
fwrite(targets_best[, .(mirna, target_gene = gene_symbol)], out_edges, sep = "\t")

cat("Wrote:", out_edges, "rows =", nrow(targets_best), "\n")


############################################################
## 3) Enrichment test
##
## For each miRNA, we test if its targets are enriched among downregulated genes.
##
## Contingency table (hypergeometric / Fisher):
##  Universe size (N) = all genes tested (universe_genes)
##  Down genes (n)    = significantly downregulated genes
##  miRNA targets (m) = unique target genes for this miRNA (within universe)
##  overlap (k)       = targets that are also downregulated
##
## We compute:
##  - hypergeometric p-value (right tail): P(X >= k)
##  - fold enrichment: observed/expected
##  - odds ratio (approx from 2x2)
##  - BH-adjusted FDR
############################################################

mirna_target_enrichment <- function(down_genes, targets_dt, universe_genes,
                                    min_targets_in_universe = 20) {
  # Standardize to uppercase symbols
  down_genes <- unique(toupper(trimws(as.character(down_genes))))
  universe_genes <- unique(toupper(trimws(as.character(universe_genes))))
  
  targets_dt <- as.data.table(targets_dt)
  stopifnot(all(c("mirna", "target_gene") %in% names(targets_dt)))
  
  # Ensure down set is subset of universe
  down_genes <- intersect(down_genes, universe_genes)
  
  # Restrict targets to universe
  targets_dt <- targets_dt[target_gene %in% universe_genes]
  
  N <- length(universe_genes)  # universe size
  n <- length(down_genes)      # down gene set size
  
  # m: number of targets per miRNA
  dt_m <- targets_dt[, .(m = uniqueN(target_gene)), by = mirna]
  
  # k: number of down targets per miRNA
  dt_k <- targets_dt[target_gene %in% down_genes, .(k = uniqueN(target_gene)), by = mirna]
  
  # Combine and fill missing overlaps with 0
  res <- merge(dt_m, dt_k, by = "mirna", all.x = TRUE)
  res[is.na(k), k := 0L]
  
  # Filter out miRNAs with very small target sets (unstable p-values)
  res <- res[m >= min_targets_in_universe]
  
  # Hypergeometric test (right tail): enrichment of targets in down genes
  res[, p := phyper(k - 1, m, N - m, n, lower.tail = FALSE)]
  
  # Expected overlap under null
  res[, expected := n * (m / N)]
  
  # Fold enrichment (observed vs expected in proportional terms)
  res[, fold_enrichment := (k / n) / (m / N)]
  
  # Odds ratio (from 2x2 table)
  # a = k (targets & down)
  # b = m-k (targets & not-down)
  # c = n-k (not-targets & down)
  # d = remaining
  res[, `:=`(
    a = k,
    b = m - k,
    c = n - k,
    d = (N - m) - (n - k)
  )]
  res[, odds_ratio := (a * d) / pmax(1, b * c)]
  
  # Multiple-testing correction
  res[, fdr := p.adjust(p, method = "BH")]
  
  # Sort: most significant + strongest enrichment + largest overlap
  setorder(res, fdr, -fold_enrichment, -k)
  
  res[]
}

# Read edge list we just wrote
edges <- fread(out_edges)  # data/targetscan_mirna_edges.tsv

# Run enrichment
res <- mirna_target_enrichment(
  down_genes = down_genes,
  targets_dt = edges,
  universe_genes = universe_genes,
  min_targets_in_universe = 20
)

# View top predicted upregulated miRNAs
print(head(res, 30))

# Save results
out_res <- file.path("data", "predicted_upregulated_miRNAs.tsv")
fwrite(res, out_res, sep = "\t")
cat("Wrote:", out_res, "\n")
