.libPaths(library_path)
options(future.globals.maxSize = 40000000000)
library(SCINA)
library(preprocessCore)
library(pheatmap)
library(dplyr)
library(ggplot2)
library(Seurat)
library(patchwork)
library(aplot)
IMG_Save <- function(IMG,IMGname,width = 7, height = 7, limitsize= FALSE){
  ggsave(IMG, filename=paste0(IMGname,".png"),width=width,height = height, limitsize= FALSE)
  ggsave(IMG, filename=paste0(IMGname,".pdf"),width=width,height = height, limitsize= FALSE)
}
Neaten_marker <- function(markers, Seurat_cds){
  marker <- list()
  for (celltype in names(markers)){
    num = 1
    new_markers <- c()
    nu_marker <- paste0(celltype, ": ")
    lower_allgene <- tolower(rownames(Seurat_cds@assays$RNA@data))
    for (i in markers[[celltype]]){
      if (i %in% rownames(Seurat_cds@assays$RNA@data)){
        if(num == 1){
          new_markers <- i
        }else{
          new_markers <- c(new_markers, i)
        }
        num <- num + 1
      }else if(tolower(i) %in% lower_allgene){
        match_loc <- grep(pattern = paste0("^", tolower(i), "$"), x = lower_allgene)
        match_gene <- rownames(Seurat_cds@assays$RNA@data)[match_loc]
        if(num == 1){
          new_markers <- match_gene
        }else{
          new_markers <- c(new_markers, match_gene)
        }
        num <- num + 1
      }else{
        nu_marker <- paste0(nu_marker, ",",i)
      }
    }
    new_markers <- unique(new_markers)
    if(length(new_markers) >= 1){
      if(length(new_markers)==1){
         if(sum(Seurat_cds@assays$RNA@data[new_markers,])>0){
            marker[[celltype]] <- new_markers
         }
      }else{
        marker[[celltype]] <- new_markers
      }
    }
    print(nu_marker)
  }
  return(marker)
}

CelltypeMarkers <- function(markers){
    i <- 1
    for (ct in names(markers)){
        ct_marker <- markers[[ct]]
        dat <- data.frame(celltype=rep(ct,length(ct_marker)), marker=ct_marker)
        if(i == 1){
            ctm <- dat
        }else{
            ctm <- rbind(ctm,dat)
        }
        i <- i + 1
    }
    return(ctm)
}

StackVln <- function(obj, features, marker_dat){
  p_celltype_gene <- ggplot(marker_dat,aes(x=1,y=ystart,color=celltype))+
                     geom_segment(aes(xend=1,yend=yend),size=3)+
                     scale_y_continuous(position = "left",
                                      breaks = marker_dat$label_position,
                                      labels = marker_dat$celltype,expand = c(0,0))+
                     scale_x_continuous(expand = c(0,0))+
                     facet_grid(celltype~.,scales = 'free',space='free_y')+
                     theme(strip.text = element_blank(),
                          strip.background = element_blank(),
                          panel.background = element_blank(),
                          panel.grid = element_blank(),
                          axis.title = element_blank(),
                          axis.text.x = element_blank(),
                          axis.ticks = element_blank(),
                          legend.position = "none")
  p_stack_vln <- VlnPlot(obj, features = as.character(features$marker),
                          pt.size=0,stack=T,flip=T) +
                          theme(axis.text.x=element_text(angle=0, vjust=0.5, hjust=1),
                          axis.title.y=element_blank())+
                          NoLegend()
  p_final <- p_celltype_gene + p_stack_vln + 
              plot_layout(ncol=2, widths=c(0.03,5))
  return(p_final)
}

PlotDot <- function(obj, features){
  p_dot <- DotPlot(obj, features=as.character(features$marker))+
                  theme_test()+
                  theme(axis.title.x=element_blank(),
                        axis.text.x=element_blank(),
                        axis.ticks.x=element_blank(),
                        axis.title.y=element_blank())
  p_celltype_gene <- ggplot(features,aes(y=1, x=marker))+
                            geom_tile(aes(fill=celltype))+
                            scale_y_continuous(expand=c(0, 0))+
                            theme(panel.background=element_blank(),
                                  axis.text.y=element_blank(),
                                  legend.position="right",
                                  legend.title=element_blank(),
                                  axis.ticks.y=element_blank(),
                                  axis.text.x=element_text(angle=90, hjust=1, vjust=0.5))+
                            labs(y=NULL,x="Features")
  p_final <- p_dot %>% insert_bottom(p_celltype_gene ,height=0.02)
  return(p_final)
}


Seurat_cds <- readRDS(merge_rds)
Seurat_cds$group <- Seurat_cds$sample
num_group <- length(unique(Seurat_cds$group))
DefaultAssay(Seurat_cds) <- "RNA"
markers <- preprocess.signatures(marker_list)
marker <- Neaten_marker(markers, Seurat_cds)
Seurat_cds <- subset(Seurat_cds,features = unlist(marker))
results <- SCINA(Seurat_cds@assays$RNA@data, marker, max_iter = 1000, convergence_n = 10, 
                convergence_rate = 0.999, sensitivity_cutoff = 0.9, rm_overlap=1, allow_unknown=1, log_file='SCINA.log')
SingleCellMarker <- data.frame(cell=colnames(Seurat_cds@assays$RNA@data),lables =results$cell_labels)
SingleCellCluster <- data.frame(cluster = Seurat_cds$seurat_clusters, cell = colnames(Seurat_cds@assays$RNA@data))
single <- left_join(SingleCellMarker,SingleCellCluster)
type <- as.data.frame(single %>% group_by(cluster,lables) %>% summarize(num = n()))
write.table(type, file = "All_Cluster_cell_type.xls", sep = "\t", row.names=F, quote=F)
cluster_type <- type %>% group_by(cluster) %>% arrange(desc(num),.by_group=T) %>% top_n(1)
write.csv(SingleCellMarker,file = "all_cell_type.csv",row.names=F,quote=F)
j <- 1
cells_cluster <- data.frame(matrix(nrow=length(levels(cluster_type$cluster)), ncol=2))
colnames(cells_cluster) <- c("cluster","lables")
for(clu in unique(cluster_type$cluster)){
  cell_type <- cluster_type[which(cluster_type$cluster == clu),"lables"]
  num <- 1
  for(k in cell_type$lables){
    if(num == 1){
      res <- k
    }else{
      res <- paste0(res, '&', k)
    }
    num <- num + 1
  }
  if(j == 1){
    cell_num <- paste0(clu, '-',res)
  }else{
    cell_num <- c(cell_num,paste0(clu, '-',res))
  }
  cells_cluster[j,"cluster"] <- clu
  cells_cluster[j,"lables"] <- res
  j <- j + 1
}
ct_levels= cluster_type$cluster
ct_labels= cluster_type$lables
q_test = factor(Seurat_cds@meta.data$seurat_clusters,levels=ct_levels,labels=ct_labels)
Seurat_cds$cell.namesf = q_test
write.table(cells_cluster,file = "label_Cluster_cell_type.xls",sep = "\t",row.names=F,quote=F)
SingleCellSample <- data.frame(sample = Seurat_cds$sample, cell = colnames(Seurat_cds@assays$RNA@data))
single_s <- left_join(SingleCellMarker,SingleCellSample)
s_type <- as.data.frame(single_s %>% group_by(sample,lables) %>% summarize(num = n()))
write.csv(s_type,file = "All_Sample_cell_type.csv",row.names=F,quote=F)
Seurat_cds$cell.name <- SingleCellMarker$lables
cell_scores <- results$probabilities
cell_cluster <- data.frame(cell =colnames(Seurat_cds),cluster=as.integer(Seurat_cds$seurat_clusters)) %>% arrange(cluster)
cell_cluster$cluster  <- cell_cluster$cluster -1
cell_cluster$cluster <- factor(cell_cluster$cluster,levels=as.character(c(min(cell_cluster$cluster):max(cell_cluster$cluster))))
cell_cluster <- tibble::column_to_rownames(cell_cluster,"cell")

p_heat <- pheatmap(cell_scores[,SingleCellCluster[order(as.numeric(SingleCellCluster$cluster)),'cell'],drop=FALSE],cluster_rows=F,cluster_cols=F,annotation_col=cell_cluster,show_colnames=F,silent=T)
IMG_Save(p_heat,IMGname = "cell_score_heatmap")
cell_num_ana=ncol(Seurat_cds)
p_tsne <- DimPlot(Seurat_cds, reduction = "tsne", label = T)+scale_colour_hue(labels = cell_num)
p_umap <- DimPlot(Seurat_cds, reduction = "umap", label = T)+scale_colour_hue(labels = cell_num)
IMG_Save(p_tsne,IMGname = "cluster_tsne_cell_type")
IMG_Save(p_umap,IMGname = "cluster_umap_cell_type")
num_group <- length(unique(Seurat_cds$group))
num_sample <- length(unique(Seurat_cds$sample))
p_umap_sample <- DimPlot(Seurat_cds,split.by="sample",reduction = "umap", label = T) + 
                  scale_colour_hue(labels = cell_num)+theme_test()
p_tsne_sample <- DimPlot(Seurat_cds,split.by="sample",reduction = "tsne", label = T) + 
                  scale_colour_hue(labels = cell_num)+theme_test()
p_umap_group <- DimPlot(Seurat_cds,split.by="group",reduction = "umap", label = T) + 
                  scale_colour_hue(labels= cell_num)+theme_test()
p_tsne_group <- DimPlot(Seurat_cds,split.by="group",reduction = "tsne", label = T) + 
                  scale_colour_hue(labels= cell_num)+theme_test()
IMG_Save(p_tsne_group,"cluster_tsne_split_group_celltype")
IMG_Save(p_tsne_sample,"cluster_tsne_split_sample_celltype")
IMG_Save(p_umap_sample,"cluster_umap_split_sample_celltype")
IMG_Save(p_umap_group,"cluster_umap_split_group_celltype")
new.cluster.ids <- as.character(cells_cluster$lables)
names(new.cluster.ids) <- levels(Seurat_cds)
rds <- RenameIdents(Seurat_cds, new.cluster.ids)
p_tsne_combine <- DimPlot(rds, reduction = "tsne", label = F)
p_umap_combine <- DimPlot(rds, reduction = "umap", label = F)
IMG_Save(p_tsne_combine,IMGname = "cluster_combain_tsne_cell_type")
IMG_Save(p_umap_combine,IMGname = "cluster_combain_umap_cell_type")
p_umap_sample_combine <- DimPlot(rds,split.by="sample",reduction = "umap", label = F)+theme_test()
p_tsne_sample_combine <- DimPlot(rds,split.by="sample",reduction = "tsne", label = F)+theme_test()
p_umap_group_combine <- DimPlot(rds,split.by="group",reduction = "umap", label= F)+theme_test()
p_tsne_group_combine <- DimPlot(rds,split.by="group",reduction = "tsne", label= F)+theme_test()
IMG_Save(p_umap_sample_combine,"combine_umap_split_sample_celltype")
IMG_Save(p_tsne_sample_combine,"combine_tsne_split_sample_celltype")
IMG_Save(p_umap_group_combine,"combine_umap_split_group_celltype")
IMG_Save(p_tsne_group_combine,"combine_tsne_split_group_celltype")
celltypemarker <- CelltypeMarkers(marker)
celltypemarker <- celltypemarker[order(celltypemarker$celltype),]
celltypemarker$marker <- factor(celltypemarker$marker, levels=celltypemarker$marker)
marker_dat <- celltypemarker %>% count(celltype)
marker_dat$yend=cumsum(marker_dat$n)
marker_dat$ystart=marker_dat$yend-marker_dat$n
marker_dat$label_position=marker_dat$ystart+(marker_dat$yend-marker_dat$ystart)/2
marker_dat$celltype <- factor(marker_dat$celltype, levels=unique(celltypemarker$celltype))
p_vln <- StackVln(Seurat_cds, celltypemarker, marker_dat)
p_dot <- PlotDot(Seurat_cds, celltypemarker)
IMG_Save(p_dot, 'celltype.markers.dot')
IMG_Save(p_vln, 'celltype.markers.stack.vln')