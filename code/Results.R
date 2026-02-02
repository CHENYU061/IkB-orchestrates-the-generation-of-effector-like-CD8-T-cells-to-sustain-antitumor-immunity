#Package
{
  library(Seurat)#'5.3.0'
  library(tidyverse)#'2.0.0'
  library(ggpubr)#'0.6.1'
  library(AUCell)#'1.30.1'
  library(ProjecTILs)#'3.6.0'
  library(scCustomize)#'3.1.3'
  library(pheatmap)#'1.0.13'
  library(monocle)#'2.32.0'
  library(monocle3)#'1.4.26'
}

load("scp.Rdata")

#Figure 1a########
DimPlot(scp,reduction = "umap",label = T,label.size = 7,pt.size = 1,cols=c("#0CB702","#00A9FF","#FF9301","#C77CFF"))+
  theme( legend.text = element_text(size=20))

#Figure 1b########
markers <- c("Tcf7","Sell","Satb1","Xcl1","Ifng","Gzmb","Tox","Pdcd1","Ctla4","Tbx21","Nfkbiz")
VlnPlot(scp, features = markers, 
        stack = TRUE, 
        cols = c("#FF9301","#0CB702","#00A9FF","#C77CFF"),
        split.by =  "celltype" , #每种cluster 一个颜色
        flip = TRUE) +
  theme(legend.position = "none",
        panel.grid = element_blank(), 
        axis.text.y = element_text(size = 10,color = "black"),
        axis.text.x = element_text(size = 12,face = "bold",angle = 45,hjust = 0.5,vjust=0.5,color = "black"),
        axis.title.y = element_text(size = 15,color = "black"))+ xlab(NULL)

#Figure 1c########
expr_matrix <- scp@assays$RNA$counts
pd <- scp@meta.data 
f_data <- data.frame(gene_short_name = row.names(scp),
                     row.names = row.names(scp))
pre_cds <- new_cell_data_set(expr_matrix,
                             cell_metadata = pd,
                             gene_metadata = f_data)
pData(pre_cds) %>% colnames()
cds3 <- preprocess_cds(pre_cds)  #标准化+PCA降维
seurat_umap <- Embeddings(scp, reduction = "umap")[colnames(cds3),]
cds3@int_colData$reducedDims$UMAP <- seurat_umap
cds3 <- cluster_cells(cds3)
cds3 <- learn_graph(cds3)
cds3 <- order_cells(cds3) 
plot_cells(cds3, color_cells_by = "pseudotime",  cell_size = 0.5,
           cell_stroke = 0.5,alpha = 1, trajectory_graph_segment_size = 1,
           label_cell_groups = FALSE, graph_label_size = 3,
           label_leaves = F,  
           label_branch_points = T)

#Figure 1d########
Track_genes <- graph_test(cds3, neighbor_graph="principal_graph")
Track_genes <- Track_genes[,c(5,2,3,4,1,6)] %>% 
  dplyr::arrange(desc(morans_I),q_value)
plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[2667],] , min_expr=0.01)

#Figure 1e########
plot_cells(cds3, genes="Nfkbiz", cell_size = 0.7,scale_to_range = T, trajectory_graph_segment_size = 1,
           show_trajectory_graph=T,
           label_cell_groups=FALSE,
           label_leaves=FALSE)+ scale_color_gradient2(low='grey', mid = 'purple', high = 'green')

#Extended Figure 2a########
DimPlot(scp,reduction = "umap",group.by = "group",pt.size = 1,cols=c("#00A9FF","#FF286E")) +
  theme( legend.text = element_text(size=15))+ggtitle("")

#Extended Figure 2b########
my_comparisons <- list( c("TdLN", "Tumor"))
VlnPlot(scp,"Nfkbiz",layer = "data",pt.size = 0,cols=c("#00A9FF","#FF286E"))+
  stat_compare_means(comparisons = my_comparisons,label = "p.signif") +
  ylim(0, 3.5) + theme(legend.position = "none") + xlab(NULL)

#Extended Figure 2c########
df<- data.frame(scp@meta.data, scp@reductions$umap@cell.embeddings)
class_avg <- df %>%
  group_by(celltype) %>%
  summarise(
    umap_1 = median(umap_1),
    umap_2 = median(umap_2)
  )
R1F1 <- ggplot(df, aes(umap_1, umap_2))  +
  geom_point(aes(colour  = stemlike)) + viridis::scale_color_viridis(option="A") +
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            size = 6,
                            label.size = 0,
                            segment.color = NA
  )+   theme(legend.position = "none") + theme_bw()+ labs(colour = "");R1F1
R1F2 <- ggplot(df, aes(umap_1, umap_2))  +
  geom_point(aes(colour  = effective)) + viridis::scale_color_viridis(option="A") +
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            size = 6,
                            label.size = 0,
                            segment.color = NA
  )+   theme(legend.position = "none") + theme_bw()+ labs(colour = "");R1F2
R1F3 <- ggplot(df, aes(umap_1, umap_2))  +
  geom_point(aes(colour  = exhaustion)) + viridis::scale_color_viridis(option="A") +
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            size = 6,
                            label.size = 0,
                            segment.color = NA
  )+   theme(legend.position = "none") + theme_bw()+ labs(colour = "");R1F3
R1F1 | R1F2 | R1F3

#Extended Figure 2d########
expr_matrix <- scp@assays$RNA$counts
sample_sheets <- scp@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(scp))
rownames(gene_annotation) <- rownames(scp)
pd <- new("AnnotatedDataFrame",data = sample_sheets)
fd <- new("AnnotatedDataFrame",data = gene_annotation)
cds <- newCellDataSet(expr_matrix,phenoData = pd,featureData = fd,expressionFamily = negbinomial.size())
cds <- detectGenes(cds,min_expr = 0.1)
expressed_genes <- row.names(subset(fData(cds),num_cells_expressed >= 10))
cds <- cds[expressed_genes, ]
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds,min_expr = 0.1)
expressed_genes <- row.names(subset(fData(cds),num_cells_expressed >= 10))
diff_celltype <- differentialGeneTest(cds[expressed_genes,],fullModelFormulaStr = "~ celltype",cores = 4)
diff_celltype <- subset(diff_celltype,qval < 0.01)
diff_celltype <- diff_celltype[order(diff_celltype$qval),]
ordering_genes <- row.names(diff_celltype)[1:2000]
cds <- setOrderingFilter(cds,ordering_genes = ordering_genes)
plot_ordering_genes(cds)
cds <- reduceDimension(cds,method = "DDRTree")
cds <- orderCells(cds)
cds$celltype <- factor(cds$celltype, levels= c("Tex-pre","Tex-prog","Tex-int","Tex-term"))
p1 <- plot_cell_trajectory(cds,color_by = "celltype")+
  theme(text = element_text(size = 14))+
  scale_colour_manual(values = c("#0CB702","#00A9FF","#FF9301","#C77CFF")) ;p1
p2 <- plot_cell_trajectory(cds,color_by = "Pseudotime")+
  theme(text = element_text(size = 14));p2
p1/p2

#Extended Figure 2e########
Mgenes <- c("Tcf7","Sell","Slamf6","Ifng","Gzmb","Cx3cr1","Pdcd1","Entpd1","Havcr2")
plot_cells(cds3, genes=Mgenes, cell_size = 1,scale_to_range = T, trajectory_graph_segment_size = 1,
           show_trajectory_graph=T,
           label_cell_groups=FALSE,
           label_leaves=FALSE)

#Extended Figure 2f########
PTcf7 <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[18],] ,min_expr=0.1);PTcf7
PLy108 <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[1248],] ,min_expr=0.1);PLy108
PIfng <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[351],] ,min_expr=0.1);PIfng
PGzmb <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[14],] ,min_expr=0.1);PGzmb
PCx3cr1 <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[1621],] ,min_expr=0);PCx3cr1
PEntpd1 <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[1391],] ,min_expr=0);PEntpd1
Ppdcd1 <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[36],] ,min_expr=0.5);Ppdcd1
Psell <- plot_genes_in_pseudotime(cds3[Track_genes$gene_short_name[1],] ,min_expr=0.5);Psell
(PTcf7/PLy108/PIfng/PGzmb) | (Psell/PCx3cr1/Ppdcd1/PEntpd1)



load("scp1.Rdata")

#Figure 3c########
DimPlot(scp1,reduction = "umap",label = T,label.size = 7,pt.size = 1,cols=c("#00A9FF","#FF9301","#C77CFF"))+
  theme( legend.text = element_text(size=20))
Cellratio <- prop.table(table(scp1$celltype, scp1$group), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("Celltype","Var2","Freq")
Cellratio$Celltype <- factor(Cellratio$Celltype,levels = c("Tex-prog","Tex-int","Tex-term"))
Cellratio$Var2 <- factor(Cellratio$Var2,levels = c("Control","CKO"))
ggplot(Cellratio,aes(x =Var2, y= Freq, fill = Celltype)) + 
  geom_bar(stat = "identity",width = 0.7,size = 0.5,colour = 'black')+ 
  geom_text(aes(label = paste(round(Freq*100, 1),"%")),position = position_stack(vjust = 0.5),size = 7)+
  theme_classic() +
  labs(x='',y = '')+
  scale_fill_manual(values = c("#00A9FF","#FF9301","#C77CFF"))+
  theme(legend.position = "none") +
  theme(axis.text = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=15, colour = "black"))+
  theme(axis.title.y = element_text(size=12, colour = "black")) +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

#Extended Figure 4a########
DimPlot(scp1,reduction = "umap",split.by = "group",pt.size = 0.1,cols=allcolours,ncol = 1)

#Extended Figure 4b-d########
reference_map <- readRDS("ref_TILAtlas_mouse_v1.rds")
refCols <- c("#edbe2a", "#A58AFF", "#53B400", "#F8766D", "#00B6EB", "#d1cfcc", "#FF0000",
             "#87f6a5", "#e812dd")
data.seurat.CD8.projected <- make.projection(scp1,ref = reference_map,filter.cells = F)
plot.projection(reference_map, data.seurat.CD8.projected[, data.seurat.CD8.projected$celltype == "Tex-prog"]) + ggtitle("Tex-prog")
plot.projection(reference_map, data.seurat.CD8.projected[, data.seurat.CD8.projected$celltype == "Tex-int"]) + ggtitle("Tex-int")
plot.projection(reference_map, data.seurat.CD8.projected[, data.seurat.CD8.projected$celltype == "Tex-term"]) + ggtitle("Tex-term")
query.projected <- cellstate.predict(ref = reference_map, query = data.seurat.CD8.projected)
Cellratio <- prop.table(table(query.projected$functional.cluster, scp1$group,scp1$celltype), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("Celltype","Var2","Var3","Freq")
Cellratio$Var2 <- factor(Cellratio$Var2, levels= c("Control","CKO"))
Cellratio$Var3 <- factor(Cellratio$Var3, levels= c("Tex-prog","Tex-int","Tex-term"))
Cellratio$Celltype <- factor(Cellratio$Celltype, levels= c("CD8_Tex","CD8_Tpex","CD8_EffectorMemory",
                                                           "CD8_EarlyActiv","CD8_NaiveLike",
                                                           "Tfh","Th1","Treg" ))
ggplot(Cellratio,aes(x =Var2, y= Freq, fill = Celltype)) + 
  geom_bar(stat = "identity",width = 0.7,size = 0.5,colour = 'black',position = "fill")+ 
  facet_wrap(~Var3)+
  theme_classic() +
  labs(x='',y = '')+
  scale_fill_manual(values = c("#edbe2a", "#A58AFF", "#53B400", "#F8766D", "#00B6EB", "#FF0000",
                               "#87f6a5", "#e812dd"))+
  theme(axis.text = element_text(size=10, colour = "black"), 
        axis.text.y = element_text(size = 10,color = "black"),
        axis.text.x = element_text(size = 10,angle = 45,hjust = 0.5,vjust=0.5,color = "black"),
        panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        strip.background = element_blank(),
        strip.text.x = element_text(size = 15, colour = "black"),
        legend.position = "none")

load("scp2.Rdata")

#Extended Figure 4e########
DimPlot(scp2,reduction = "umap",label = T,label.size = 7,pt.size = 1,cols=c("#0CB702","#00A9FF"))+
  theme( legend.text = element_text(size=15))
markers <- c("Tcf7","Sell","Il7r","Tox")
Stacked_VlnPlot(seurat_object = scp2, features = markers, x_lab_rotate = TRUE,
                colors_use = allcolours)
Cellratio <- prop.table(table(scp2$celltype, scp2$group), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("Celltype","Var2","Freq")
Cellratio$Var2 <- factor(Cellratio$Var2, levels= c("Control","CKO"))
ggplot(Cellratio,aes(x =Var2, y= Freq, fill = Celltype)) + 
  geom_bar(stat = "identity",width = 0.7,size = 0.5,colour = 'black')+ 
  geom_text(aes(label = paste(round(Freq*100, 1),"%")),position = position_stack(vjust = 0.5),size = 5)+
  theme_classic() +
  labs(x='',y = '')+
  scale_fill_manual(values = allcolours)+
  theme(axis.text.x = element_text(size=12, colour = "black"))+
  theme(axis.title.y = element_text(size=12, colour = "black")) +
  theme(legend.text = element_text(size=15))+
  theme(axis.text = element_text(size=12, colour = "black"))+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

#Figure 5a########
Plot_Density_Joint_Only(seurat_object = scp,features = c("Nfkbiz", "Tbx21"))

#Extended Figure 5a-b########
genes <- c("Nfkbiz","Tbx21","Eomes","Tcf7","Ikzf1","Stat5a","Stat5b","Ets1","Rbpj","Tox","Satb1")
seurat_obj <- scp
get_gene_correlation_heatmap <- function(seurat_obj, genes, assay = "RNA", layer = "data") {
  expr_matrix <- GetAssayData(seurat_obj, assay = assay, layer = layer)
  selected_genes <- intersect(genes, rownames(expr_matrix))
  if (length(selected_genes) < length(genes)) {
    warning("Some genes not found in the dataset")
  }
  gene_expr <- t(as.matrix(expr_matrix[selected_genes, ]))
  cor_matrix <- matrix(NA, nrow = length(selected_genes), ncol = length(selected_genes))
  colnames(cor_matrix) <- selected_genes
  rownames(cor_matrix) <- selected_genes
  for (i in 1:length(selected_genes)) {
    for (j in 1:length(selected_genes)) {
      gene1_expr <- gene_expr[, i]
      gene2_expr <- gene_expr[, j]
      non_zero_cells <- which(gene1_expr > 0 & gene2_expr > 0)
      if (length(non_zero_cells) >= 3) {
        cor_matrix[i, j] <- cor(gene1_expr[non_zero_cells], 
                                gene2_expr[non_zero_cells], 
                                method = "spearman")
      }
    }
  }
  pheatmap(cor_matrix,
           main = "",
           color = colorRampPalette(c("#FFFFCC","#FEB24C","#800026"))(6),
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           display_numbers = TRUE,
           number_format = "%.2f",
           na_col = "lightgray",
           fontsize = 12,
           fontsize_number = 9,filename = "Corheatmap.pdf")
  return(cor_matrix)
}



