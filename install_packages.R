# R packages the simulation scripts load.
# MeLSI needs R >= 4.5. Versions I ran with: MeLSI 1.1.7, vegan 2.7.3.

cran <- c("vegan", "GUniFrac", "ape", "remotes", "BiocManager")
install.packages(setdiff(cran, rownames(installed.packages())),
                 repos = "https://cloud.r-project.org")

if (!requireNamespace("microbiome", quietly = TRUE)) {
  BiocManager::install("microbiome", ask = FALSE, update = FALSE)
}

if (!requireNamespace("MeLSI", quietly = TRUE)) {
  remotes::install_github("NathanBresette/MeLSI", upgrade = "never")
}
