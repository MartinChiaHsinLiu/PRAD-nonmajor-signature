#!/usr/bin/env Rscript
# Installs the packages used by the pipeline at the versions of the original run (R 4.6.0, Bioconductor 3.23).
# Full list with versions and sources of all 272 packages (direct + recursive dependencies): environment/R_packages.tsv.
# CRAN packages are installed at the recorded versions with remotes::install_version; Bioconductor packages from Bioconductor 3.23;
# immunedeconv and its GitHub dependencies at the recorded commits.
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = "3.23", ask = FALSE, update = FALSE)
p <- read.delim("environment/R_packages.tsv")
bioc <- p$package[p$source == "Bioconductor 3.23"]
BiocManager::install(bioc[!bioc %in% rownames(installed.packages())], ask = FALSE, update = FALSE)
cran <- p[p$source == "CRAN" & p$direct, ]
for (i in seq_len(nrow(cran))) if (!requireNamespace(cran$package[i], quietly = TRUE) || as.character(packageVersion(cran$package[i])) != cran$version[i])
    remotes::install_version(cran$package[i], version = cran$version[i], upgrade = "never")
gh <- p[grepl("^GitHub", p$source), ]
for (i in seq_len(nrow(gh))) remotes::install_github(sub("^GitHub ", "", gh$source[i]), upgrade = "never", dependencies = FALSE)
remotes::install_github("omnideconv/immunedeconv@e625e6c28ed14a30f9f40f159925cc9f0df4fa49", upgrade = "never")
