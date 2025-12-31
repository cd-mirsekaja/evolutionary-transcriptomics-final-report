# clear environment
rm(list=ls())
# load project input data
source("initialize_project.R")

#### Filter & Normalize Data ####
dge <- DGEList(counts = counts_all)
# filter to exclude genes with very low expression levels
keep <- rowSums(cpm(dge) > 1) >= 51
dge <- dge[keep, , keep.lib.sizes = FALSE]
# save filtered data as data frame
counts_filtered <- as.data.frame(dge$counts)
# get the names of the filtered genes
genes_filtered <- rownames(counts_filtered)[startsWith(rownames(counts_filtered), "ENSG")]

# data normalization to relate the reads to each other
counts_normalized <- tmm(counts_filtered, long = 1000, lc = 0)


#### Visualization: Dendrogram ####
counts_transposed <- t(counts_normalized)
distances <- dist(counts_transposed)
clusters <- hclust(distances)
#plot(clusters)

#### Experimental Design ####
# check if the row names of the metadata match the column names of the count matrix
sample_ids_equal <- unique(rownames(metadata_all) == colnames(counts_all))
# make a design matrix
metadata_design_deg2 <- make.design.matrix(edesign = metadata_all, degree = 2)
metadata_design <- make.design.matrix(edesign = metadata_all, degree = 3)

# fit a regression for each gene, calculate p-values to show significant differences between genes
fit_regression <- p.vector(data = counts_normalized, design = metadata_design, Q = 0.05, counts = TRUE, min.obs = 7)

# find significant differences between groups
fit_t <- T.fit(data = fit_regression, step.method = "backward", alfa = 0.01)

# get genes with significant differences in the expression rate
significant_all <- get.siggenes(tstep = fit_t, rsq = 0.6, vars = "all")
significant_groups <- get.siggenes(tstep = fit_t, rsq = 0.6, vars = "groups")
significant_each <- get.siggenes(tstep = fit_t, rsq = 0.6, vars = "each")

#### Visualization: Venn Diagram ####

# create venn diagram of the species groups
venn_group <- suma2Venn(significant_groups$summary)
# this is art, but does not make sense
venn_each <- suma2Venn(significant_each$summary)


#### Visualisation: single gene expression ####

# function for rendering the gene expression plot for one gene.
# gene_id must be a string with a ENSEMBL gene id from the input table
# data must be a matrix with normalized read count values
# suppress must be either "warning" or "none"
render_geneplot <- function(gene_id, data = counts_normalized, suppress = "warning") {
  # reset plotting parameters to startup default, suppress warning messages for this
  suppressWarnings(par(.pardefault), classes = suppress)
  plot.new()
  # get the data for the gene id from the normalized counts table
  gene_data <- data[rownames(data) == gene_id]
  
  # save the gene expression plot into a variable
  gene_plot <- recordPlot(
    # plot the gene expression for this gene for both species at the nine sampling dates
    PlotGroups(gene_data, edesign = metadata_design$edesign,
             main = paste0("Gene expression for ", gene_id),
             cex.main = 1.2,
             col = c(7, 4)
             )
  )
  # return the generated plot
  return(gene_plot)
}

gene_plot <- render_geneplot("ENSGACG00000018363")

gene_plot <- render_geneplot("ENSGACG00000005992")



get_cluster_data <- function(data, cluster_method, k, min_obs) {
  
  #cluster_plot <- recordPlot(
    cluster_data <- see.genes(data$sig.genes,
                          cluster.method = cluster_method,
                          k = k,
                          min.obs = min_obs
                          )
    #)
  
  cluster_genes <- list()
  cluster_genes_filtered <- list()
  for (cluster_id in 1:k) {
    # make a string for the cluster name
    cluster_id_str <- paste0("Cluster_", cluster_id)
    # extract the gene names from the current cluster
    gene_names <- names(cluster_data$cut[cluster_data$cut == cluster_id])
    gene_names_filtered <- gene_names[startsWith(gene_names, "ENSG")]
    # save the gene names for the current cluster into a list
    cluster_current <- list(gene_names)
    # filter out all gene IDs that are not Ensembl IDs
    cluster_filtered <- list(gene_names_filtered)
    
    # set the name of the current cluster list
    cluster_current <- setNames(as.list(cluster_current), cluster_id_str)
    cluster_filtered <- setNames(as.list(cluster_filtered), cluster_id_str)
    
    # concatenate the current cluster gene list to the master list
    cluster_genes <- c(cluster_genes, cluster_current)
    cluster_genes_filtered <- c(cluster_genes_filtered, cluster_filtered)
    
  }
  
  out_list <- list(
    #cluster_plot = cluster_plot,
    cluster_data = cluster_data,
    cluster_genes_ALL = cluster_genes,
    cluster_genes_EMSEMBL = cluster_genes_filtered
  )
  
  return(out_list)
}


clusters_hclust_k3 <- get_cluster_data(significant_all, "hclust", k = 3, min_obs = 15)
clusters_hclust_k4 <- get_cluster_data(significant_all, "hclust", k = 4, min_obs = 15)
clusters_hclust_k9 <- get_cluster_data(significant_all, "hclust", k = 9, min_obs = 15)

clusters_kmeans_k3 <- get_cluster_data(significant_all, "kmeans", k = 3, min_obs = 15)
clusters_kmeans_k4 <- get_cluster_data(significant_all, "kmeans", k = 4, min_obs = 15)
clusters_kmeans_k9 <- get_cluster_data(significant_all, "kmeans", k = 9, min_obs = 15)


#### Get files as GPROFILER input ####

get_gost_files <- function(cluster_genes, background_genes,
                           cluster_name, cluster_method, k) {
  
  # get the query genes for the cluster
  gost_query <- cluster_genes[[cluster_name]]
  
  # get the full background genes
  gost_bg <- background_genes
  file_bg <- paste("genes", cluster_method, "k", k, cluster_name, "bg.txt", sep = "_")
  
  # get the background genes, filtered for query genes
  gost_bg_filtered <- background_genes[!background_genes %in% gost_query]
  file_bg_filtered <- paste("genes", cluster_method, "k", k, cluster_name, "bg_filtered.txt", sep = "_")
  
  # set the name for the query file
  file_query <- paste("genes", cluster_method, "k", k, cluster_name, "query.txt", sep = "_")
  
  # save the two gene name files
  cat(gost_query, file = file_query)
  cat(gost_bg, file = file_bg)
  cat(gost_bg_filtered, file = file_bg_filtered)
  
  # print success message to the console
  print(paste0("Query for ", cluster_name, " saved to ", file_query, "."))
  print(paste0("Background for ", cluster_name, " saved to ", file_bg, "."))
  print(paste0("Filtered Background for ", cluster_name, " saved to ", file_bg_filtered, "."))

  }



# gprofiler link: https://biit.cs.ut.ee/gplink/l/aZaIR5UckQF
get_gost_files(clusters_hclust_k4$cluster_genes_EMSEMBL, genes_filtered,
               "Cluster_1", "hclust", 4)
# gprofiler link: https://biit.cs.ut.ee/gplink/l/aJhaBoWV6Sx
get_gost_files(clusters_hclust_k4$cluster_genes_EMSEMBL, genes_filtered,
               "Cluster_2", "hclust", 4)
# gprofiler link: https://biit.cs.ut.ee/gplink/l/aXoqfCGfkSl
get_gost_files(clusters_hclust_k4$cluster_genes_EMSEMBL, genes_filtered,
               "Cluster_4", "hclust", 4)

# gprofiler link: https://biit.cs.ut.ee/gplink/l/a1m5bs86vQY
get_gost_files(clusters_kmeans_k4$cluster_genes_EMSEMBL, genes_filtered,
               "Cluster_2", "kmeans", 4)
# gprofiler link: 
get_gost_files(clusters_kmeans_k4$cluster_genes_EMSEMBL, genes_filtered,
               "Cluster_4", "kmeans", 4)



#### Some interesting genes ####
# from HCLUST (k4) cluster 4 (51 genes)
ENSGACG00000018363 <- render_geneplot("ENSGACG00000018363")
# from HCLUST (k4) cluster 1 (46 genes)
ENSGACG00000005992 <- render_geneplot("ENSGACG00000005992")

# from KMEANS (k4) cluster 2 (35 genes)
ENSGACG00000005469 <- render_geneplot("ENSGACG00000005469")
ENSGACG00000006375 <- render_geneplot("ENSGACG00000006375")
ENSGACG00000011546 <- render_geneplot("ENSGACG00000011546")


#### Get GOST data directly ####
get_gost_data <- function(cluster_genes, background_genes, cluster_name, filter_query = TRUE) {
  gost_query <- cluster_genes[[cluster_name]]
  if (filter_query == TRUE)
  { gost_bg <- background_genes[!background_genes %in% gost_query] }
  else
  { gost_bg <- background_genes }
  
  gost_result <- gost(gost_query,
                      organism = "gaculeatus",
                      correction_method = "g_SCS",
                      highlight = FALSE,
                      significant = FALSE,
                      domain_scope = "custom",
                      custom_bg = gost_bg)
  
  return(gost_result)
}

gost_hclust_k4_cl51genes_filtered <- get_gost_data(clusters_hclust_k4$cluster_genes_EMSEMBL, 
                                    genes_filtered,
                                    "Cluster_4", 
                                    filter_query = TRUE)



gost_kmeans_k4_cl9genes <- get_gost_data(clusters_kmeans_k4$cluster_genes_EMSEMBL, 
                                    genes_filtered,
                                    "Cluster_4", 
                                    filter_query = FALSE)







