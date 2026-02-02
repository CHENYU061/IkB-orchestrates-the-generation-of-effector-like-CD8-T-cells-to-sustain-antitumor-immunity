#Package
{
  library(Seurat)#"5.3.0"
  library(tidyverse)#‘2.0.0’
  library(scGate)#"1.7.2"
}

# Data Preprocessing ############################################################################
# Figure1-Extended Figure2 ############################################################################
fs <- list.files("/Volumes/")
data <- list()
for (i in 1:length(fs)){
  seurat_data <- Read10X(data.dir = paste0("/Volumes/", fs[i]))
  seurat_obj <- CreateSeuratObject(counts = seurat_data,min.features = 300,min.cells = 3,
                                   project = fs[i])
  Idents(seurat_obj) <- fs[i]
  seurat_obj@meta.data[["orig.ident"]] <- as.factor(fs[i])
  data[[i]] <- assign(fs[i], seurat_obj)
  remove(seurat_data)
  remove(seurat_obj)
}
scp <- merge(x=data[[1]], y = data[-1], add.cell.ids = fs)
scp@meta.data$orig.ident <- as.factor(scp@meta.data$orig.ident)
scp[["mitoRatio"]] <- PercentageFeatureSet(scp, pattern = "^mt-")
scp[["log10GenesPerUMI"]] <- log10(scp$nFeature_RNA)/log10(scp$nCount_RNA)
scp[["HbRatio"]] <- PercentageFeatureSet(scp, pattern = "^Hb[^(p)]")
scp[["rbRatio"]] <- PercentageFeatureSet(scp, pattern = "^Rp[ls]")
scp <- subset(scp, subset = nFeature_RNA > 400 & nFeature_RNA < 4000 & nCount_RNA > 500 & nCount_RNA < 15000 &
                log10GenesPerUMI > 0.80 & HbRatio < 3 & mitoRatio < 7.5 & rbRatio < 50)
table(scp$orig.ident)
scp[["RNA"]] <- JoinLayers(scp[["RNA"]])
scp <- NormalizeData(scp)
load("scGateModels.Rdata")
scp <- scGate(scp, scGateModels$mouse$generic$CD8T, 
              additional.signatures = list("G1S"=scGate::genes.blacklist.default$Mm$cellCycle.G1S,
                                           "G2M"=scGate::genes.blacklist.default$Mm$cellCycle.G2M))
table(scp$is.pure,scp$orig.ident)
scp <- subset(scp, subset=is.pure=="Pure")
scp <- subset(scp,Cd44 > 0,slot = "counts")
scp <- NormalizeData(scp)
scp <- FindVariableFeatures(scp, selection.method = "vst", nfeatures = 1000)
removeGenes <- unique(unique(unlist(scGate::genes.blacklist.default$Mm)))
length(removeGenes)
length(VariableFeatures(scp))
VariableFeatures(scp) <- VariableFeatures(scp)[!VariableFeatures(scp) %in% removeGenes]
length(VariableFeatures(scp))
scp <- ScaleData(scp,features = rownames(scp))
scp <- RunPCA(scp, features = VariableFeatures(object = scp),reduction.name = "pca", ndims.print = 1:5, nfeatures.print = 15)
scp <- FindNeighbors(scp, reduction = "pca", dims = 1:20)
scp <- FindClusters(scp, resolution = seq(0.1,1,0.1))
Idents(scp) <- "RNA_snn_res.0.4"
scp$seurat_clusters <- Idents(scp)
scp <- RunUMAP(scp, dims = 1:20, reduction = "pca")
group <- str_split(colnames(scp@assays$RNA),"_",simplify = T)[,2]
group <- ifelse(str_detect(group,"TdLN"),"TdLN","Tumor")
table(group)
scp$group <- group
table(scp$group)
celltype <- data.frame(clusterID = 0:6,celltype = "unkown")
celltype[celltype$clusterID %in% c(1,2,6),2] = "Tex-int"
celltype[celltype$clusterID %in% c(0,4),2] = "Tex-term"
celltype[celltype$clusterID %in% c(3),2] = "Tex-pre"
celltype[celltype$clusterID %in% c(5),2] = "Tex-prog"
scp@meta.data$celltype <- "NA"
for (i in 1:nrow(celltype)) {
  scp@meta.data[which(scp@meta.data$seurat_clusters == celltype$clusterID[i]),"celltype"] <- celltype$celltype[i]
}
table(scp@meta.data$celltype)
Idents(scp) <- "celltype"

save(scp,file = "scp.Rdata")

# Figure3-Extended Figure4 ############################################################################
fs <- list.files("/Volumes/")
data <- list()
for (i in 1:length(fs)){
  seurat_data <- Read10X(data.dir = paste0("/Volumes/", fs[i]))
  seurat_obj <- CreateSeuratObject(counts = seurat_data,min.features = 300,min.cells = 3,
                                   project = fs[i])
  Idents(seurat_obj) <- fs[i]
  seurat_obj@meta.data[["orig.ident"]] <- as.factor(fs[i])
  data[[i]] <- assign(fs[i], seurat_obj)
  remove(seurat_data)
  remove(seurat_obj)
}
scp1 <- merge(x=data[[1]], y = data[-1], add.cell.ids = fs)
scp1@meta.data$orig.ident <- as.factor(scp1@meta.data$orig.ident)
scp1[["mitoRatio"]] <- PercentageFeatureSet(scp1, pattern = "^mt-")
scp1[["log10GenesPerUMI"]] <- log10(scp1$nFeature_RNA)/log10(scp1$nCount_RNA)
scp1[["HbRatio"]] <- PercentageFeatureSet(scp1, pattern = "^Hb[^(p)]")
scp1[["rbRatio"]] <- PercentageFeatureSet(scp1, pattern = "^Rp[ls]")
scp1 <- subset(scp1, subset = nFeature_RNA > 400 & nFeature_RNA < 4000 & nCount_RNA > 500 & nCount_RNA < 15000 &
                 log10GenesPerUMI > 0.80 & HbRatio < 3 & mitoRatio < 7.5 & rbRatio < 50)
table(scp1$orig.ident)
Idents(scp1) <- "orig.ident"
scp1[["RNA"]] <- JoinLayers(scp1[["RNA"]])
scp1 <- NormalizeData(scp1)
load("scGateModels.Rdata")
scp1 <- scGate(scp1, scGateModels$mouse$generic$CD8T, 
               additional.signatures = list("G1S"=scGate::genes.blacklist.default$Mm$cellCycle.G1S,
                                            "G2M"=scGate::genes.blacklist.default$Mm$cellCycle.G2M))
table(scp1$is.pure,scp1$orig.ident)
scp1 <- subset(scp1, subset=is.pure=="Pure")
scp1 <- subset(scp1,Pdcd1 > 0,slot = "counts")
scp1 <- NormalizeData(scp1)
scp1 <- FindVariableFeatures(scp1, selection.method = "vst", nfeatures = 2000)
removeGenes <- unique(unique(unlist(scGate::genes.blacklist.default$Mm)))
length(removeGenes)
length(VariableFeatures(scp1))
VariableFeatures(scp1) <- VariableFeatures(scp1)[!VariableFeatures(scp1) %in% removeGenes]
length(VariableFeatures(scp1))
scp1 <- ScaleData(scp1,features = rownames(scp1))
scp1 <- RunPCA(scp1, features = VariableFeatures(object = scp1),reduction.name = "pca")
scp1 <- FindNeighbors(scp1, reduction = "pca", dims = 1:20)
scp1 <- FindClusters(scp1, resolution = seq(0.1,1,0.1))
Idents(scp1) <- "RNA_snn_res.0.8"
scp1$seurat_clusters <- Idents(scp1)
scp1 <- RunUMAP(scp1, dims = 1:20, reduction = "pca")
celltype <- data.frame(clusterID = 0:8,celltype = "unkown")
celltype[celltype$clusterID %in% c(0,1),2] = "Tex-term"
celltype[celltype$clusterID %in% c(4,3,2,6),2] = "Tex-int"
celltype[celltype$clusterID %in% c(5),2] = "Tex-prog"
scp1@meta.data$celltype <- "NA"
for (i in 1:nrow(celltype)) {
  scp1@meta.data[which(scp1@meta.data$seurat_clusters == celltype$clusterID[i]),"celltype"] <- celltype$celltype[i]
}
table(scp1@meta.data$celltype)
group <- str_split(colnames(scp1@assays$RNA),"_",simplify = T)[,1]
group <- ifelse(str_detect(group,"WT"),"Control","CKO")
table(group)
scp1$group <- group
table(scp1$group)
scp1$group <- factor(scp1$group,levels = c("Control","CKO"))

save(scp1,file = "scp1.Rdata")

# Extended Figure4 ############################################################################
fs <- list.files("/Volumes/")
data <- list()
for (i in 1:length(fs)){
  seurat_data <- Read10X(data.dir = paste0("/Volumes/", fs[i]))
  seurat_obj <- CreateSeuratObject(counts = seurat_data,min.features = 300,min.cells = 3,
                                   project = fs[i])
  Idents(seurat_obj) <- fs[i]
  seurat_obj@meta.data[["orig.ident"]] <- as.factor(fs[i])
  data[[i]] <- assign(fs[i], seurat_obj)
  remove(seurat_data)
  remove(seurat_obj)
}
scp2 <- merge(x=data[[1]], y = data[-1], add.cell.ids = fs)
scp2@meta.data$orig.ident <- as.factor(scp2@meta.data$orig.ident)
scp2[["mitoRatio"]] <- PercentageFeatureSet(scp2, pattern = "^mt-")
scp2[["log10GenesPerUMI"]] <- log10(scp2$nFeature_RNA)/log10(scp2$nCount_RNA)
scp2[["HbRatio"]] <- PercentageFeatureSet(scp2, pattern = "^Hb[^(p)]")
scp2[["rbRatio"]] <- PercentageFeatureSet(scp2, pattern = "^Rp[ls]")
scp2 <- subset(scp2, subset = nFeature_RNA > 400 & nFeature_RNA < 4000 & nCount_RNA > 500 & nCount_RNA < 15000 &
                 log10GenesPerUMI > 0.80 & HbRatio < 3 & mitoRatio < 7.5 & rbRatio < 50)
table(scp2$orig.ident)
Idents(scp2) <- "orig.ident"
scp2[["RNA"]] <- JoinLayers(scp2[["RNA"]])
scp2 <- NormalizeData(scp2)
scp2 <- subset(scp2,Cd44 > 0,slot = "counts")
load("scGateModels.Rdata")
scp2 <- scGate(scp2, scGateModels$mouse$generic$CD8T, 
               additional.signatures = list("G1S"=scGate::genes.blacklist.default$Mm$cellCycle.G1S,
                                            "G2M"=scGate::genes.blacklist.default$Mm$cellCycle.G2M))
table(scp2$is.pure,scp2$orig.ident)
scp2 <- subset(scp2, subset=is.pure=="Pure")
scp2 <- NormalizeData(scp2)
scp2 <- FindVariableFeatures(scp2, selection.method = "vst", nfeatures = 2000)
removeGenes <- unique(unique(unlist(scGate::genes.blacklist.default$Mm)))
length(removeGenes)
length(VariableFeatures(scp2))
VariableFeatures(scp2) <- VariableFeatures(scp2)[!VariableFeatures(scp2) %in% removeGenes]
length(VariableFeatures(scp2))
scp2 <- ScaleData(scp2,features = rownames(scp2))
scp2 <- RunPCA(scp2, features = VariableFeatures(object = scp2),reduction.name = "pca")
scp2 <- FindNeighbors(scp2, reduction = "pca", dims = 1:20)
scp2 <- FindClusters(scp2, resolution = seq(0.1,1,0.1))
Idents(scp2) <- "RNA_snn_res.0.4"
scp2$seurat_clusters <- Idents(scp2)
scp2 <- RunUMAP(scp2, dims = 1:20, reduction = "pca")
celltype <- data.frame(clusterID = 0:4,celltype = "unkown")
celltype[celltype$clusterID %in% c(2,4),2] = "Tex-prog"
celltype[celltype$clusterID %in% c(0,1,3),2] = "Tex-pre"
scp2@meta.data$celltype <- "NA"
for (i in 1:nrow(celltype)) {
  scp2@meta.data[which(scp2@meta.data$seurat_clusters == celltype$clusterID[i]),"celltype"] <- celltype$celltype[i]
}
table(scp2@meta.data$celltype)

save(scp2,file = "scp2.Rdata")

