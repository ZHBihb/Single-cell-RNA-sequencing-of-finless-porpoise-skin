.libPaths(library_path)
library(Seurat)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(reshape2)
library(future)
library(DoubletFinder)
options(future.globals.maxSize = 40000000000)
MITOgenes <- c("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
RBCgenes <- c("HBM", "HBQ1", "HBZ", "LOC112392006", "LOC112392019", "LOC112392088", "LOC112403646", "LOC112407656", "LOC112409503", "LOC112409551")
RIBOgenes <- c("LOC112391881", "LOC112392220", "LOC112392970", "LOC112393240", "LOC112393401", "LOC112393607", "LOC112394036", "LOC112394209", "LOC112395091", "LOC112395156", "LOC112395189", "LOC112395190", "LOC112395219", "LOC112395328", "LOC112395716", "LOC112395774", "LOC112396029", "LOC112396174", "LOC112396758", "LOC112396986", "LOC112397302", "LOC112397677", "LOC112398551", "LOC112398745", "LOC112398760", "LOC112399115", "LOC112399255", "LOC112399898", "LOC112400045", "LOC112400668", "LOC112400913", "LOC112400917", "LOC112401015", "LOC112401023", "LOC112401126", "LOC112401132", "LOC112401546", "LOC112401634", "LOC112401804", "LOC112402289", "LOC112402725", "LOC112402732", "LOC112403243", "LOC112403547", "LOC112403669", "LOC112404086", "LOC112405322", "LOC112405653", "LOC112405869", "LOC112406054", "LOC112406405", "LOC112406517", "LOC112407255", "LOC112407284", "LOC112407431", "LOC112407466", "LOC112407753", "LOC112407952", "LOC112408230", "LOC112408356", "LOC112408394", "LOC112409079", "LOC112409082", "LOC112409210", "LOC112409552", "LOC112409647", "LOC112410000", "LOC112410222", "LOC112410426", "LOC112410816", "LOC112411038", "LOC112411487", "LOC112411498", "LOC112411988", "LOC112412231", "LOC112413182", "LOC112413193", "LOC112413322", "LOC112413434", "LOC112413537", "LOC112413623", "LOC112413654", "LOC112413745", "LOC112414054", "LOC112414190", "LOC112414282", "LOC112414320", "LOC112414421", "LOC112414571", "LOC112414595", "LOC112415190", "LOC112415206", "MRPL1", "MRPL10", "MRPL11", "MRPL12", "MRPL13", "MRPL14", "MRPL15", "MRPL16", "MRPL17", "MRPL18", "MRPL19", "MRPL2", "MRPL20", "MRPL21", "MRPL22", "MRPL23", "MRPL24", "MRPL27", "MRPL28", "MRPL3", "MRPL30", "MRPL32", "MRPL33", "MRPL34", "MRPL35", "MRPL36", "MRPL37", "MRPL38", "MRPL39", "MRPL4", "MRPL40", "MRPL41", "MRPL42", "MRPL43", "MRPL44", "MRPL45", "MRPL46", "MRPL47", "MRPL48", "MRPL49", "MRPL50", "MRPL51", "MRPL52", "MRPL53", "MRPL54", "MRPL55", "MRPL57", "MRPL58", "MRPL9", "MRPS10", "MRPS11", "MRPS12", "MRPS14", "MRPS15", "MRPS16", "MRPS17", "MRPS18A", "MRPS18B", "MRPS18C", "MRPS2", "MRPS21", "MRPS22", "MRPS23", "MRPS24", "MRPS25", "MRPS26", "MRPS27", "MRPS28", "MRPS30", "MRPS31", "MRPS33", "MRPS34", "MRPS35", "MRPS36", "MRPS5", "MRPS6", "MRPS7", "MRPS9", "RPL10", "RPL10A", "RPL11", "RPL12", "RPL13", "RPL13A", "RPL14", "RPL15", "RPL18", "RPL18A", "RPL19", "RPL21", "RPL22", "RPL22L1", "RPL23", "RPL23A", "RPL24", "RPL26", "RPL26L1", "RPL27", "RPL27A", "RPL28", "RPL29", "RPL3", "RPL30", "RPL31", "RPL32", "RPL34", "RPL35", "RPL35A", "RPL36", "RPL36A", "RPL36AL", "RPL37", "RPL37A", "RPL38", "RPL39", "RPL3L", "RPL4", "RPL5", "RPL6", "RPL7", "RPL7A", "RPL7L1", "RPL8", "RPL9", "RPLP0", "RPLP1", "RPLP2", "RPS10", "RPS11", "RPS13", "RPS14", "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18", "RPS19", "RPS19BP1", "RPS2", "RPS20", "RPS21", "RPS23", "RPS24", "RPS25", "RPS26", "RPS27", "RPS27A", "RPS27L", "RPS28", "RPS29", "RPS3", "RPS3A", "RPS4X", "RPS5", "RPS6", "RPS7", "RPS8", "RPS9", "RPSA", "RRP1", "RRP12", "RRP15", "RRP1B", "RRP7A", "RRP8", "RRP9")
dat1 <- Read10X(dat1_mtx)
sample_name1 <- "YFP1"
cds1 <- CreateSeuratObject(counts = dat1, project = sample_name1, min.cells = 3, min.features = 200)
cds1$sample <- sample_name1
cds1$orig.ident <- sample_name1
cds1[["percent.mito"]] <- PercentageFeatureSet(cds1, features = MITOgenes[MITOgenes %in% rownames(cds1)])
cds1[["percent.redcell"]] <- PercentageFeatureSet(cds1, features = RBCgenes[RBCgenes %in% rownames(cds1)])
cds1[["percent.rb"]] <- PercentageFeatureSet(cds1, features = RIBOgenes[RIBOgenes %in% rownames(cds1)])
print("##### DoubletFinder\n")
cds1 <- NormalizeData(cds1, normalization.method = "LogNormalize", scale.factor = 10000, verbose = F)
cds1 <- FindVariableFeatures(cds1, selection.method = "vst", nfeatures = 2000, verbose = F)
cds1 <- ScaleData(cds1, features = VariableFeatures(object = cds1), verbose = F)
cds1 <- RunPCA(cds1, features = VariableFeatures(object = cds1), verbose = F)
library(DoubletFinder)
library(spam)
library(viridisLite)
library(RColorBrewer)
library(KernSmooth)
library(ROCR)
sweep.res.cds1 <- paramSweep_v3(cds1, PCs = 1:30, sct = F)
sweep.stats_cds1 <- summarizeSweep(sweep.res.cds1, GT = FALSE)
bcmvn_cds1 <- find.pK(sweep.stats_cds1)
mpK1 <- as.numeric(as.vector(bcmvn_cds1$pK[which.max(bcmvn_cds1$BCmetric)]))

# 找最佳 nExp
annotations1 <- cds1@meta.data$seurat_clusters
homotypic.prop1 <- modelHomotypic(annotations1)
nExp_poi1 <- round((round(ncol(cds1)/1000) * 0.004) * ncol(cds1))
nExp_poi.adj1 <- round(nExp_poi1 * (1 - homotypic.prop1))
cds1 <- doubletFinder_v3(cds1, PCs = 1:40, pN = 0.25, pK = mpK1, nExp = nExp_poi1, reuse.pANN = FALSE, sct = T)
names(cds1@meta.data)[(ncol(cds1@meta.data) - 1):ncol(cds1@meta.data)] <- c('doublet_score', 'double_cell')
cds1 <- subset(cds1, subset = nFeature_RNA > 200 &
                            nFeature_RNA < 5506 &
                            nCount_RNA < 21935 & 
                            percent.mito < 29.78)
cds1 <- subset(cds1, subset = double_cell == "Singlet")
saveRDS(cds1, file="YFP1.rds")
dat2 <- Read10X(dat2_mtx)
sample_name2 <- "EAFP1"
cds2 <- CreateSeuratObject(counts = dat2, project = sample_name2, min.cells = 3, min.features = 200)
cds2$sample <- sample_name2
cds2$orig.ident <- sample_name2
cds2[["percent.mito"]] <- PercentageFeatureSet(cds2, features = MITOgenes[MITOgenes %in% rownames(cds2)])
cds2[["percent.redcell"]] <- PercentageFeatureSet(cds2, features = RBCgenes[RBCgenes %in% rownames(cds2)])
cds2[["percent.rb"]] <- PercentageFeatureSet(cds2, features = RIBOgenes[RIBOgenes %in% rownames(cds2)])
print("##### DoubletFinder\n")
cds2 <- NormalizeData(cds2, normalization.method = "LogNormalize", scale.factor = 10000, verbose = F)
cds2 <- FindVariableFeatures(cds2, selection.method = "vst", nfeatures = 2000, verbose = F)
cds2 <- ScaleData(cds2, features = VariableFeatures(object = cds2), verbose = F)
cds2 <- RunPCA(cds2, features = VariableFeatures(object = cds2), verbose = F)
sweep.res.cds2 <- paramSweep_v3(cds2, PCs = 1:30, sct = F)
sweep.stats_cds2 <- summarizeSweep(sweep.res.cds2, GT = FALSE)
bcmvn_cds2 <- find.pK(sweep.stats_cds2)
mpK2 <- as.numeric(as.vector(bcmvn_cds2$pK[which.max(bcmvn_cds2$BCmetric)]))
annotations2 <- cds2@meta.data$seurat_clusters
homotypic.prop2 <- modelHomotypic(annotations2)
nExp_poi2 <- round((round(ncol(cds2)/1000) * 0.004) * ncol(cds2))
nExp_poi.adj2 <- round(nExp_poi2 * (1 - homotypic.prop2))
cds2 <- doubletFinder_v3(cds2, PCs = 1:40, pN = 0.25, pK = mpK2, nExp = nExp_poi2, reuse.pANN = FALSE, sct = T)
names(cds2@meta.data)[(ncol(cds2@meta.data) - 1):ncol(cds2@meta.data)] <- c('doublet_score', 'double_cell')
cds2 <- subset(cds2, subset = nFeature_RNA > 200 &
                            nFeature_RNA < 5837 &
                            nCount_RNA < 22734 & 
                            percent.mito < 9.09)
cds2 <- subset(cds2, subset = double_cell == "Singlet")
saveRDS(cds2, file="EAFP1.rds")
dat3 <- Read10X(dat3_mtx)
sample_name3 <- "EAFP2"
cds3 <- CreateSeuratObject(counts = dat3, project = sample_name3, min.cells = 3, min.features = 200)
cds3$sample <- sample_name3
cds3$orig.ident <- sample_name3
cds3[["percent.mito"]] <- PercentageFeatureSet(cds3, features = MITOgenes[MITOgenes %in% rownames(cds3)])
cds3[["percent.redcell"]] <- PercentageFeatureSet(cds3, features = RBCgenes[RBCgenes %in% rownames(cds3)])
cds3[["percent.rb"]] <- PercentageFeatureSet(cds3, features = RIBOgenes[RIBOgenes %in% rownames(cds3)])
print("##### DoubletFinder\n")
cds3 <- NormalizeData(cds3, normalization.method = "LogNormalize", scale.factor = 10000, verbose = F)
cds3 <- FindVariableFeatures(cds3, selection.method = "vst", nfeatures = 2000, verbose = F)
cds3 <- ScaleData(cds3, features = VariableFeatures(object = cds3), verbose = F)
cds3 <- RunPCA(cds3, features = VariableFeatures(object = cds3), verbose = F)
sweep.res.cds3 <- paramSweep_v3(cds3, PCs = 1:30, sct = F)
sweep.stats_cds3 <- summarizeSweep(sweep.res.cds3, GT = FALSE)
bcmvn_cds3 <- find.pK(sweep.stats_cds3)
mpK3 <- as.numeric(as.vector(bcmvn_cds3$pK[which.max(bcmvn_cds3$BCmetric)]))

# 找最佳 nExp
annotations3 <- cds3@meta.data$seurat_clusters
homotypic.prop3 <- modelHomotypic(annotations3)
nExp_poi3 <- round((round(ncol(cds3)/1000) * 0.004) * ncol(cds3))
nExp_poi.adj3 <- round(nExp_poi3 * (1 - homotypic.prop3))
cds3 <- doubletFinder_v3(cds3, PCs = 1:40, pN = 0.25, pK = mpK3, nExp = nExp_poi3, reuse.pANN = FALSE, sct = T)
names(cds3@meta.data)[(ncol(cds3@meta.data) - 1):ncol(cds3@meta.data)] <- c('doublet_score', 'double_cell')
cds3 <- subset(cds3, subset = nFeature_RNA > 200 &
                            nFeature_RNA < 6771 &
                            nCount_RNA < 29932 & 
                            percent.mito < 12.8)
cds3 <- subset(cds3, subset = double_cell == "Singlet")
saveRDS(cds3, file="EAFP2.rds")