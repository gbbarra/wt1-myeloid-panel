# Reference-gene selection with geNorm (Vandesompele et al., Genome Biol 2002).
# Usage: Rscript R/01_genorm.R data/synthetic/counts.csv results/
# Input: raw read counts of the 5 candidate reference genes (columns PUM1, PSMB2, TRIM27, FBXW2, EIF2B1), one row per sample.
# Ratios between genes do not depend on the total number of reads, so raw counts serve as relative quantities.
# Samples with a zero count in any candidate are left out, because geNorm works on log ratios.

args <- commandArgs(TRUE)
counts_file <- if (length(args) >= 1) args[1] else "data/synthetic/counts.csv"
out_dir <- if (length(args) >= 2) args[2] else "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

CANDIDATES <- c("PUM1", "PSMB2", "TRIM27", "FBXW2", "EIF2B1")
ct <- read.csv(counts_file, stringsAsFactors = FALSE)
x <- as.matrix(ct[, CANDIDATES]); rownames(x) <- ct$sample_id
x <- x[rowSums(x == 0) == 0, , drop = FALSE]
cat("Samples analysed (no zero count in any candidate):", nrow(x), "\n\n")

# 1. geNorm with the packages used in the article (ctrlGene 1.0.1 from the CRAN archive; NormqPCR from Bioconductor).
#    Both are required. Install them with: Rscript R/00_install_packages.R
for (p in c("ctrlGene", "NormqPCR")) if (!requireNamespace(p, quietly = TRUE))
  stop(sprintf("package %s is required, as in the article. Install it with: Rscript R/00_install_packages.R", p), call. = FALSE)
cat("ctrlGene", as.character(packageVersion("ctrlGene")), "\n")
print(ctrlGene::geNorm(x, ctVal = FALSE))
print(ctrlGene::pairwiseV(x, ctVal = FALSE))
suppressMessages(library(NormqPCR))
cat("\nNormqPCR", as.character(packageVersion("NormqPCR")), "\n")
print(selectHKs(x, method = "geNorm", Symbols = colnames(x), minNrHK = 2, log = FALSE)[c("ranking", "variation", "meanM")])

# 2. Check: the same M values from the original formula, with no package: the M of a gene is the mean, over the other genes,
#    of the standard deviation of the log2 ratio between them. The least stable gene is removed at each step.
m_values <- function(m) sapply(colnames(m), function(j)
  mean(sapply(setdiff(colnames(m), j), function(k) sd(log2(m[, j] / m[, k])))))
cat("\nStepwise exclusion (formula):\n")
genes <- colnames(x); steps <- list()
while (length(genes) >= 2) {
  M <- sort(m_values(x[, genes, drop = FALSE]))
  cat(sprintf("%d genes: %s\n", length(genes), paste(sprintf("%s=%.3f", names(M), M), collapse = "  ")))
  steps[[length(steps) + 1]] <- data.frame(n_genes = length(genes), gene = names(M), M = as.numeric(M))
  if (length(genes) == 2) break
  genes <- setdiff(genes, names(M)[length(M)])
}
# Pairwise variation V(n/n+1): SD of the log2 ratio of the normalization factors with n and n+1 genes, in geNorm order
excluded <- character(0); g <- colnames(x)
while (length(g) > 2) { M <- m_values(x[, g, drop = FALSE]); worst <- names(which.max(M)); excluded <- c(worst, excluded); g <- setdiff(g, worst) }
ranking <- c(g, excluded)                                   # most stable first
nf <- function(n) exp(rowMeans(log(x[, ranking[1:n], drop = FALSE])))
V <- sapply(2:(length(ranking) - 1), function(n) sd(log2(nf(n) / nf(n + 1))))
names(V) <- sprintf("V%d/%d", 2:(length(ranking) - 1), 3:length(ranking))
cat("\nPairwise variation (V < 0.15: no further gene needed):\n"); print(round(V, 3))
write.csv(do.call(rbind, steps), file.path(out_dir, "genorm_M.csv"), row.names = FALSE)
write.csv(data.frame(step = names(V), V = V), file.path(out_dir, "genorm_V.csv"), row.names = FALSE)
