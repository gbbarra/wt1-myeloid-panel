# Installs the R packages used in the article.
# Usage: Rscript R/00_install_packages.R
# DESeq2 and NormqPCR come from Bioconductor; ctrlGene 1.0.1 was removed from CRAN and is installed from the CRAN archive.
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("DESeq2", "NormqPCR")) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
if (!requireNamespace("ctrlGene", quietly = TRUE))
  install.packages("https://cran.r-project.org/src/contrib/Archive/ctrlGene/ctrlGene_1.0.1.tar.gz", repos = NULL, type = "source")
for (p in c("DESeq2", "NormqPCR", "ctrlGene"))
  cat(sprintf("%-9s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
