#### Preamble ####
# load general packages
library("ggplot2")
library("stringr")
# load specific packages
library("DESeq2")
library("edgeR")
library("NOISeq")
library("maSigPro")
library("MASS")
# load package for interacting with GOterm database
library("gprofiler2")

# set working directory
setwd("~/Documents/Programming/Master_Courses/bio736_Evobio_Transcriptomics/cottus_study")

# save current plotting parameters into hidden variable
.pardefault <- par()

#### Load Data ####
# load the read count matrix
counts_all <- read.delim("Counts_TimeSeries_FINS_All.txt", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)

# read the metadata table
metadata_all <- read.delim("edesignFINS_July2017.txt", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)