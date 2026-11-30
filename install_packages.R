# R packages the simulation scripts load.
# MeLSI needs R >= 4.5. Versions I ran with: MeLSI 1.1.7, vegan 2.7.3.
# Used both locally and by the Dockerfile.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# BiocManager installs CRAN and Bioconductor packages (microbiome is Bioconductor)
pkgs <- c("vegan", "GUniFrac", "ape", "remotes", "microbiome", "sessioninfo", "patchwork")
BiocManager::install(setdiff(pkgs, rownames(installed.packages())),
                     ask = FALSE, update = FALSE)

# MELSI_REF pins a commit or tag; the Dockerfile sets it so every build gets the same MeLSI
if (!requireNamespace("MeLSI", quietly = TRUE)) {
  remotes::install_github("NathanBresette/MeLSI",
                          ref = Sys.getenv("MELSI_REF", "HEAD"),
                          upgrade = "never")
}

# install.packages only warns when something fails, so stop here instead
for (p in c(pkgs, "MeLSI")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Package failed to install: ", p)
}
cat("All packages installed. MeLSI", as.character(packageVersion("MeLSI")), "\n")
