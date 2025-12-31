# clear environment
rm(list=ls())
# load project input data
source("initialize_project.R")

#### Transform Data ####

# add a column to the metadata table containing the species (either rhenanus or invasive)
metadata_all$Species <- factor(
  case_when(
    metadata_all$RHE == 1 ~ "RHE",
    metadata_all$INV == 1 ~ "INV",
    TRUE ~ NA
  ),
  levels = c("RHE", "INV")
)

# add a column to the metadata table for the transformed month
metadata_all$Month <- factor(
  case_when(
    metadata_all$Time == 1 ~ "I",
    metadata_all$Time == 88 ~ "II",
    metadata_all$Time == 108 ~ "III",
    metadata_all$Time == 139 ~ "IV",
    metadata_all$Time == 160 ~ "V",
    metadata_all$Time == 179 ~ "VI",
    metadata_all$Time == 203 ~ "VII",
    metadata_all$Time == 250 ~ "VIII",
    metadata_all$Time == 297 ~ "IX",
    TRUE ~ NA
  ),
  levels = c("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX")
)

metadata_all$Time_sampled <- as.factor(metadata_all$Time)

# create a table with the target metadata for all sample numbers
sample_table <- data.frame(row.names=colnames(counts_all), 
                           species=metadata_all$Species, 
                           month=metadata_all$Month,
                           sample_time = metadata_all$Time_sampled)

#### DESeq2 ####

# turn the data into a DESeq object
dds <- DESeqDataSetFromMatrix(countData = counts_all, 
                            colData = sample_table, 
                            design = ~ species + sample_time)

keep_dds <- rowSums(counts(dds)) > 2
dds <- dds[keep_dds,]

# quality assessment
# extract a matrix of normalized values using variance stabilization transform
rld <- vst(dds)

#### PCA ####
# function for rendering the PCA plot for any parsable attribute
render_pca <- function(rld, condition, 
                       legend_title = str_to_title(condition), 
                       plot_title = paste0("Principal Component Analysis for Cottus, by ", condition)) {
  pca_plot <- plotPCA(rld, intgroup = condition, returnData = TRUE)
  
  percent_var <- round(100 * attr(pca_plot, "percentVar"))
  
  final_plot <- ggplot(pca_plot, aes(x = PC1, y = PC2, color = get(condition))) +
    geom_point(size = 3) +
    labs(x = paste0("PC1: ", percent_var[1], "% variance"),
         y = paste0("PC2: ", percent_var[2], "% variance"),
         color = legend_title,
         title = plot_title) +
    theme_bw()
  
  # save the original PCA and the final plot in a list and return it
  out_list <- list(
    pca = pca_plot,
    plot = final_plot
  )
  
  return(out_list)
}

# run the function on both conditions
pca_species <- render_pca(rld, "species")
pca_month <- render_pca(rld, "month")
pca_time <- render_pca(rld, "sample_time", 
                       legend_title = "Days from\nfirst sampling",
                       plot_title = paste0("Principal Component Analysis for Cottus, by sampling time (starting in April 2017)"))

# save the PCA data as a table
write.table(as.data.frame(pca_species$pca), file = "PCA_scores_by_species.csv", sep = ";", dec = ";")
write.table(as.data.frame(pca_month$pca), file = "PCA_scores_by_month.csv", sep = ";", dec = ";")
write.table(as.data.frame(pca_time$pca), file = "PCA_scores_by_samplingtime.csv", sep = ";", dec = ";")

# save the PCA plots
ggsave("PCA_plot_by_species.png", pca_species$plot, width = 12, height = 8)
ggsave("PCA_plot_by_month.png", pca_month$plot, width = 12, height = 8)
ggsave("PCA_plot_by_time.png", pca_time$plot, width = 12, height = 8)
