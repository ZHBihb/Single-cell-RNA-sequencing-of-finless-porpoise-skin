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
options(future.globals.maxSize = 40000000000)

try(library(presto),silent=TRUE)
set.seed(42)
RNGkind("L'Ecuyer-CMRG")
resolution = 0.5
sample_rds <- c(sample1_rds, sample2_rds, sample3_rds)
temp <- list()
tempsamp<-sapply(sample_rds,function(x){temp[[x]]=readRDS(x)})
Merge_data <- merge(x=tempsamp[[1]],y=tempsamp[2:length(tempsamp)],
                    add.cell.ids = c(sample1_name, sample2_name, sample3_name), project = "merge")

split.list <- SplitObject(Merge_data , split.by = "sample")
pancreas.list <- lapply(X=split.list,FUN=function(x){
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
pancreas.anchors <- FindIntegrationAnchors(object.list = pancreas.list, dims = 1:30)
pancreas.integrated <- IntegrateData(anchorset=pancreas.anchors, dims=1:30, verbose=FALSE)
pancreas.integrated <- ScaleData(pancreas.integrated, verbose=FALSE)
pancreas.integrated <- RunPCA(pancreas.integrated, reduction.name="pca", verbose=FALSE)
Merge_data <- pancreas.integrated

Merge_data <- Merge_data %>%
              RunUMAP(reduction="pca", dims=1:30, verbose=FALSE) %>%
              RunTSNE(reduction="pca", dims=1:30,check_duplicates=FALSE, verbose=FALSE) %>%
              FindNeighbors(reduction="pca", dims=1:30, verbose=FALSE) %>%
              FindClusters(resolution=resolution, verbose=FALSE)
saveRDS(Merge_data, file='dimention.rds')
p_pc15_heatmap <- DimHeatmap(object=Merge_data, dims=1:15, cells=500, balanced=TRUE, fast=F)
IMG_Save(IMG=p_pc15_heatmap, IMGname = "PCA_pc15_heatmap")
Merge_data$group <- Merge_data$sample
num_group <- length(unique(Merge_data$group))
num_sample <- length(unique(Merge_data$sample))
reductions <- c('pca', 'umap', 'tsne')
for(item in reductions){
  p_dim <- DimPlot(Merge_data, reduction=item, label=TRUE, repel=TRUE)
  IMG_Save(p_dim, IMGname=paste0(item,'_cluster_dim'))
  p_dim_sample <- DimPlot(Merge_data, reduction=item, label=TRUE,repel=T,split.by="sample")+theme_test()
  IMG_Save(p_dim_sample, IMGname=paste0(item,'_sample_dim'))
  if(length(unique(Merge_data$group))> 1 & 
            !all(unique(Merge_data$group)==unique(Merge_data$sample))){
    p_dim_group <- DimPlot(Merge_data, reduction=item, label=TRUE,repel=T,split.by="group")+theme_test()
    IMG_Save(p_dim_group, IMGname=paste0(item, '_group_dim'))
    p_Combain_Dim <- DimPlot(Merge_data, reduction=item, group.by =c("seurat_clusters", "sample","group"))
    p_split_group_Dim <- DimPlot(Merge_data, reduction=item, label=TRUE,repel=T,split.by="group")
    IMG_Save(p_split_group_Dim,IMGname =paste0(item, "_split_group_dimplot"))
    IMG_Save(p_Combain_Dim,IMGname =paste0(item,"_combain_dimplot"))
  }else{
    p_Combain_Dim <- DimPlot(Merge_data, reduction=item, group.by =c("seurat_clusters", "sample"))
    IMG_Save(p_Combain_Dim,IMGname =paste0(item, "_combain_dimplot"))
  }
}

cluster_Average <- as.data.frame(AverageExpression(Merge_data)$RNA)
names(cluster_Average) <- paste("cluster",levels(Merge_data),sep="")
cor_cluster <- cor(cluster_Average)
write.csv(cor_cluster,file = "cluster_correlation.csv",quote = F,row.names = T)
cluster_Average <- cluster_Average %>% tibble::rownames_to_column("gene_name")
write.csv(cluster_Average,file = "cluster_Average.csv",quote = F,row.names = F)
DefaultAssay(Merge_data) <- "RNA"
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
feature_pare <- names(Merge_data@meta.data)[grep("^percent",names(Merge_data@meta.data))]
cell_cluster <- Merge_data@meta.data %>% tibble::rownames_to_column(var="Barcode") %>% select(Barcode,sample,group,nCount_RNA,nFeature_RNA,all_of(feature_pare),cluster = seurat_clusters)
write.csv(cell_cluster,file = "all_cells_features.csv",quote = F,row.names = F)
cluster_cell <- as.data.frame(table(Merge_data$seurat_clusters)) %>% select(Cluster = Var1,num = Freq)
cluster_cell <- cluster_cell %>% mutate(Percent = num/sum(cluster_cell$num) *100,cluster = paste0("C",Cluster)) %>% select(cluster,cell_num = num ,Percent)
write.csv(cluster_cell,file = "Cluster_cell_pct.csv",quote = F,row.names = F)
df <- Merge_data@meta.data %>% group_by(seurat_clusters,sample) %>%summarize(num=n()) %>% dcast(seurat_clusters ~ sample,fill=0) %>% melt()%>% group_by(variable)
sample_cell <- df %>% summarize(cluster_num = sum(value))
df <- df %>% left_join(sample_cell,by="variable")%>% mutate(percent = value/cluster_num,cluster = paste0("C",seurat_clusters)) %>% select(cluster,sample = variable,cell_num = value,percent)
write.csv(df,file = "Cluster_Sample_cell_pct.csv",quote = F,row.names = F)