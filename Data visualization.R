# Visualization functions
create_umap_plots <- function(seurat_obj) {
  p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "orig.ident") + ggtitle("Dataset")
  p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + ggtitle("Clusters")
  p3 <- DimPlot(seurat_obj, reduction = "umap", group.by = "timepoint") + ggtitle("Timepoint")
  p4 <- DimPlot(seurat_obj, reduction = "umap", group.by = "celltype") + ggtitle("Cell Type")
  
  return(list(p1, p2, p3, p4))
}

# Calculate enrichment ratios
calculate_enrichment_ratios <- function(seurat_obj) {
  plot_data <- as.data.frame(seurat_obj@meta.data)
  count_data <- plot_data %>% 
    group_by(seurat_clusters, timepoint) %>% 
    summarise(count = n()) %>% 
    spread(key = timepoint, value = count, fill = 0) %>% 
    as.data.frame()
  
  rownames(count_data) <- count_data$seurat_clusters
  count_data <- count_data[,-1]
  count_data$total <- apply(count_data, 1, sum)
  
  # Calculate enrichment ratios
  enrichment_ratios <- count_data
  for(i in 1:nrow(enrichment_ratios)) {
    for(j in 1:(ncol(enrichment_ratios)-1)) {
      enrichment_ratios[i,j] <- count_data[i,j]/((count_data[i,"total"] * sum(count_data[,j]))/sum(count_data[,"total"]))
    }
  }
  
  return(enrichment_ratios[,1:(ncol(enrichment_ratios)-1)])
}

