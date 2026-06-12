.libPaths(library_path)
IMG_Save <- function(IMG,IMGname,width = 7, height = 7, limitsize= FALSE){
    ggsave(IMG, filename=paste0(IMGname,".png"),width=width,height = height, limitsize= FALSE)
    ggsave(IMG, filename=paste0(IMGname,".pdf"),width=width,height = height, limitsize= FALSE)
}
library(dplyr)
try(library(spatstat.core),silent=TRUE)
library(Seurat)
library(ggplot2)
library(pheatmap)
library(reshape2)
library(pryr)
library(future)
library(Matrix)
library(harmony)
options(future.globals.maxSize = 40000000000)

try(library(presto),silent=TRUE)
rds <- readRDS("Merged_Seurat.rds")
samplist <- SplitObject(rds, split.by="sample")
samplist <- lapply(X=samplist, FUN = function(x){
     x <- NormalizeData(x)
       x <- FindVariableFeatures(x,selection.method="vst",nfeatures=2000)
})
for (i in 2:length(samplist)){
  if (i == 2){
      y <- samplist[[i]]
  }else{
      y <- c(y,samplist[[i]])
    }
}
Merge_data <- merge(x=samplist[[1]], y=y)
Merge_data <- NormalizeData(Merge_data)
Merge_data <- FindVariableFeatures(Merge_data, selection.method = "vst", nfeatures = 2000)
Merge_data <- ScaleData(Merge_data, verbose = FALSE)
Merge_data <- RunPCA(Merge_data, npcs = 30, verbose = FALSE)
Merge_data <- RunHarmony(Merge_data, "sample")
Merge_data <- Merge_data %>%
              RunUMAP(reduction = "harmony", dims = 1:30) %>%
              RunTSNE(reduction = "harmony", dims = 1:30) %>%
              FindNeighbors(reduction = "harmony", dims = 1:30) %>%
              FindClusters(resolution = 0.5)
Merge_data.markers <- FindAllMarkers(object = Merge_data, logfc.threshold = 0.25, return.thresh=0.05, min.pct = 0.1)
write.csv(Merge_data.markers,file = "all.cluster.marker.csv",quote = F,row.names = F)
DE.marker <- Merge_data.markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC),.by_group=T) %>% filter(p_val_adj <= 0.05)
write.csv(DE.marker,file = "cluster.marker.csv",quote = F,row.names = F)
Merge_data.markers <- Merge_data.markers %>% filter(p_val_adj <= 0.05)
filter.markers <- Merge_data.markers %>% filter(pct.1>=0.5)
if (all(table(filter.markers$cluster)>=10)){
cat("Merge_data.markers keep pct.1>0.5")
    Merge_data.markers <- filter.markers
}else{
cat("Merge_data.markers keep pct.1>0.1")
    Merge_data.markers <- Merge_data.markers %>% filter(pct.1>=0.1)
}
top3 <- Merge_data.markers %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
top3 <- top3 %>% group_by(cluster) %>% arrange(desc(avg_log2FC), .by_group=T)
top10 <- Merge_data.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10 <- top10 %>% group_by(cluster) %>% arrange(desc(avg_log2FC), .by_group=T)

num_cluster <- levels(Merge_data)
number_cluster <- length(levels(Merge_data))
Merge_data <- ScaleData(Merge_data, features = unique(c(top10$gene,VariableFeatures(Merge_data))))
P_top3_heat_marker <- DoHeatmap(Merge_data, features = unique(top3$gene),label = F)
P_top10_heat_marker <- DoHeatmap(Merge_data, features = unique(top10$gene),label = F)
P_top3_dot_marker <- DotPlot(Merge_data, features = unique(top3$gene)) + RotatedAxis()+ ylab("Cluster")
P_top10_dot_marker <- DotPlot(Merge_data, features = unique(top10$gene)) + RotatedAxis()+ ylab("Cluster")
top10 <- top10 %>% group_by(cluster) %>% arrange(desc(avg_log2FC), .by_group=T)
order_list <- c()
for (i in levels(top10$cluster)){
if (length(top10$cluster[top10$cluster == i]) > 0){
order_list <- append(order_list, c(1:length(top10$cluster[top10$cluster == i])))
}
}
top10$order <- order_list
write.csv(P_top10_dot_marker$data, file = "P_top10_dot_marker_plotdata.csv",quote = F,row.names = F)
IMG_Save(P_top3_heat_marker,IMGname = "Heatmap_top3_markers")
IMG_Save(P_top10_heat_marker,IMGname = "Heatmap_top10_markers")
IMG_Save(P_top3_dot_marker,IMGname = "Dot_top3_markers")
IMG_Save(P_top10_dot_marker,IMGname = "Dot_top10_markers")
top10 <- Merge_data.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
for (i in num_cluster){
  genes <- top10%>%filter(cluster == i)
  if (dim(genes)[1] > 0){
    if (length(intersect(rownames(Merge_data$RNA@scale.data), genes$gene)) >= 1){
      P_heat_marker <- DoHeatmap(Merge_data, features=genes$gene,label=F)
      IMG_Save(P_heat_marker,IMGname =paste0("Cluster.", i, ".Heatmap"),width = 10, height = 7)
    }
    P_Vln_marker <- VlnPlot(Merge_data, features = genes$gene,pt.size=0,stack=T,flip=T)
    P_tsne_marker <- FeaturePlot(Merge_data, features = genes$gene,reduction="tsne",raster=TRUE)
    P_umap_marker <- FeaturePlot(Merge_data, features = genes$gene,reduction="umap",raster=TRUE)
    IMG_Save(P_Vln_marker,IMGname =paste0("Cluster.", i, ".VlnPlot"))
    IMG_Save(P_tsne_marker,IMGname =paste0("Cluster.", i, ".tsne"))
    IMG_Save(P_umap_marker,IMGname =paste0("Cluster.", i, ".umap"))
  }
}
