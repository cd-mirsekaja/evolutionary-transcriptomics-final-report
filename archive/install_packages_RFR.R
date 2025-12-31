# get BiocManager and load it
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
library(BiocManager)

# install Bioconductor packages
BiocManager::install("DESeq2")
BiocManager::install("edgeR")
BiocManager::install("NOISeq")
BiocManager::install("maSigPro")

# install MASS from the CRAN repository
install.packages("MASS")