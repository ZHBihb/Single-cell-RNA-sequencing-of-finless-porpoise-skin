.libPaths(library_path)
IMG_Save <- function(IMG,IMGname,width = 7, height = 7, limitsize= FALSE){
    ggsave(IMG, filename=paste0(IMGname,".png"),width=width,height = height, limitsize= FALSE)
    ggsave(IMG, filename=paste0(IMGname,".pdf"),width=width,height = height, limitsize= FALSE)
}
suppressMessages(c(library(monocle), library(Seurat), library(ggplot2), library(dplyr)))
setwd("/mnt/ilustre/users/xiaolong.he/work_space/Trans/project/10x/zhanghaobo_MJ20260402099/jiangtun/sub_cluster")
Seurat_cds <- readRDS("Merged_Seurat.rds")
monocle_cds <- as.CellDataSet(Seurat_cds)
number_idents <- length(levels(Seurat_cds))
monocle_cds <- estimateSizeFactors(monocle_cds)
monocle_cds <- estimateDispersions(monocle_cds)
monocle_cds <- detectGenes(monocle_cds, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(monocle_cds), num_cells_expressed >= 10))
pData(monocle_cds)$newLabel <- pData(monocle_cds)[["seurat_clusters"]]
diff_test_res <- differentialGeneTest(monocle_cds[expressed_genes,],fullModelFormulaStr = "~newLabel")
ordering_genes <- row.names(subset(diff_test_res, qval < 0.01))
monocle_cds <- setOrderingFilter(monocle_cds, ordering_genes)
monocle_cds <- reduceDimension(monocle_cds, max_components = 2, reduction_method = "DDRTree")
monocle_cds <- orderCells(monocle_cds)
P_Cluster_trajectory <- plot_cell_trajectory(monocle_cds, color_by = "newLabel",cell_size = 0.3) + 
                        labs(color = "seurat_clusters") + 
                        theme(legend.position = "right")
IMG_Save(P_Cluster_trajectory,IMGname = "pseu.seurat_clusters")
P_Pseudotimey <- plot_cell_trajectory(monocle_cds, color_by = "Pseudotime", cell_size = 0.3) + 
                        theme(legend.position = "right")
IMG_Save(P_Pseudotimey,IMGname = "pseu.Pseudotime"))
P_State <- plot_cell_trajectory(monocle_cds, color_by = "State",cell_size = 0.3) + 
           theme(legend.position = "right")
IMG_Save(P_State,IMGname =paste0(outpath,"/pseu.State"))
p_State_cluster <- plot_cell_trajectory(monocle_cds, color_by = "State") + 
                          facet_wrap(vars(newLabel), ncol = 4)
IMG_Save(p_State_cluster,IMGname = "pseu.split.seurat_clusters", height = 3*ceiling(number_idents/4), width = 12)
num_sample <- length(unique(monocle_cds$sample))
p_State_Sample_cluster <- plot_cell_trajectory(monocle_cds, color_by = "State") + 
                          facet_grid(vars(newLabel), vars(sample))
IMG_Save(p_State_Sample_cluster,IMGname = "pseu.split.sample.seurat_clusters", height=4*length(unique(monocle_cds$newLabel)), width=4*length(unique(monocle_cds$sample)))
p_State_Sample <- plot_cell_trajectory(monocle_cds, color_by = "State") + 
                    facet_wrap(vars(sample), ncol = 4)
IMG_Save(p_State_Sample,IMGname = "pseu.split.sample", height = 6*ceiling(number_idents/4), width = 24)
num_group <- length(unique(monocle_cds$group))
p_State_group_cluster <- plot_cell_trajectory(monocle_cds, color_by = "State") + 
                          facet_grid(vars(newLabel), vars(group))
p_State_group <- plot_cell_trajectory(monocle_cds, color_by = "State") + 
                          facet_wrap(vars(group), ncol = 4)
IMG_Save(p_State_group,IMGname = "pseu.split.group", height = 6, width = 6*num_group)
IMG_Save(p_State_group_cluster,IMGname = "pseu.split.group.seurat_clusters", height=4*length(unique(monocle_cds$newLabel)), width=4*length(unique(monocle_cds$group)))
P_3_plot<-CombinePlots(plots = list(P_Cluster_trajectory, P_Pseudotimey, P_State),ncol=3)
IMG_Save(P_3_plot, IMGname = "pseu.cluster_pseudotime_state",width=21,height=6)
P_Cluster_trajectory_facet <- plot_cell_trajectory(monocle_cds, color_by = "newLabel",cell_size=0.3) +
                              labs(color="Cluster") + theme(legend.position="right") + 
                              facet_wrap(~newLabel,ncol=4) +NoLegend()
IMG_Save(P_Cluster_trajectory_facet,IMGname = "pseu.split_seurat_clusters",height=2 * ceiling(number_idents/4),width=6)
all_Pseudotime <- data.frame(Barcode =colnames(monocle_cds),Pseudotime= monocle_cds@phenoData@data$Pseudotime)
write.table(all_Pseudotime, file = "all_cell_Pseudotime.xls",sep="\t",row.names=F,col.names =T,quote=F)
genes <- read.csv(genelist_file)
png("pseu.geneheatmap.genes.png",height = 480*3,width = 480*3, res = 72*3)
plot_pseudotime_heatmap(monocle_cds[genes$V1,], num_clusters = 4,cores = 1, show_rownames = T)
dev.off()
pdf("pseu.geneheatmap.genes.pdf")
plot_pseudotime_heatmap(monocle_cds[genes$V1,], num_clusters = 4,cores = 1, show_rownames = T)
dev.off()
