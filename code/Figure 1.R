### Figure 1 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(reshape2)

# read in data
# Due to the space limit, here we only provide the demo data for the OMRD cohort. 
# The results from demo data will be slightly different from the results reported in the manuscript using the whole cohort data. 
# The main aim here is to demonstrate the data processing and analysis workflow.
OMRD_demo_exp_mat <- readRDS("../data/OMRD_demo_exp_mat.rds")
OMRD_demo_meta <- readRDS("../data/OMRD_demo_meta.rds")

# set up Seurat object
OMRD_demo <- CreateSeuratObject(counts = OMRD_demo_exp_mat, meta.data = OMRD_demo_meta)

# data processing
OMRD_demo[["RNA"]] <- split(OMRD_demo[["RNA"]], f = OMRD_demo$sample_ID)
OMRD_demo <- NormalizeData(OMRD_demo, scale.factor = 10000, normalization.method = 'LogNormalize')
OMRD_demo <- FindVariableFeatures(OMRD_demo, nfeatures = 3000)
OMRD_demo <- ScaleData(OMRD_demo, features=rownames(OMRD_demo))
OMRD_demo <- RunPCA(OMRD_demo, assay = "RNA", npcs = 50)
OMRD_demo <- IntegrateLayers(object = OMRD_demo, method = RPCAIntegration,
                             orig.reduction = "pca", new.reduction = "integrated.rpca",
                             k.weight = 50, verbose = TRUE)
# Here some users may encounter errors in the IntegrateLayers step due to package version issue. 
# In this case, please download the source data from the Zenodo repository, which will allow for running the full pipeline.
# Otherwise, users may directly use the UMAP coordinates provided below for downstream analyses.

OMRD_demo <- FindNeighbors(OMRD_demo, reduction = "integrated.rpca", dims = 1:40, k.param=50, graph.name=c("nn.rpca","snn.rpca"))
OMRD_demo <- FindClusters(OMRD_demo, resolution = 0.5, graph.name="snn.rpca", cluster.name = "rpca_clusters")
OMRD_demo <- RunUMAP(OMRD_demo, reduction = "integrated.rpca", dims = 1:40, reduction.name = "umap.rpca")

# here we directly provide the UMAP coordinates for the whole cohort, which is generated from the above code.
# The UMAP coordinates are stored in the meta.data of the Seurat object.

### pathology layers ###
library(ggsankey)

# sat up color list for pathology annotation layers
Pathol_layer1 = c("Tumor","Non_tumor","Necrosis","Other")
layer1_color_list = c("#80b1d3","#bebada","#8dd3c7","#d9d9d9")
names(layer1_color_list) <- Pathol_layer1

Pathol_layer2 = c("Tumor_cell_containing","Tumor_bed","Tumor_stroma","Tumor_other","Non tumor_connective tissue","Non tumor_Adipose tissue",
                  "Non tumor_immune cells","Non tumor_mesothelium","Non tumor_vessel","Non_tumor_appendix","Non_tumor_liver","Non_tumor_muscle",
                  "Non_tumor_ovary","Non_tumor_small_intestine", "Necrosis_layer2","Other_layer2")
layer2_color_list = c("#80b1d3","#ff7f00","#96F148","#D10000","#df65b0","#ffff33","#0000FF","#006837",
                      "#fccde5","#ffffcc","#d6604d","#02818a","#fdb462","#bebada","#8dd3c7","#d9d9d9")
names(layer2_color_list) <-  Pathol_layer2

# Sankey plot of two pathology annotation layers
pathology_annotation <- OMRD_demo@meta.data[, c("Pathology_annotation_layer1", "Pathology_annotation_layer2")]
pathology_annotation$Pathology_annotation_layer1 <- as.character(pathology_annotation$Pathology_annotation_layer1)
pathology_annotation$Pathology_annotation_layer2 <- as.character(pathology_annotation$Pathology_annotation_layer2)
pathology_annotation$Pathology_annotation_layer2[which(pathology_annotation$Pathology_annotation_layer2 == "Necrosis")] <- "Necrosis_layer2"
pathology_annotation$Pathology_annotation_layer2[which(pathology_annotation$Pathology_annotation_layer2 == "Other")] <- "Other_layer2"

pathology_annotation$Pathology_annotation_layer1 <- factor(pathology_annotation$Pathology_annotation_layer1, levels=Pathol_layer1)
pathology_annotation$Pathology_annotation_layer2 <- factor(pathology_annotation$Pathology_annotation_layer2, levels=Pathol_layer2)

pathology_annotation$id <- seq_len(nrow(pathology_annotation))
pathology_annotation_sankey <- make_long(pathology_annotation, Pathology_annotation_layer1, Pathology_annotation_layer2)
pathology_annotation_sankey$node <- factor(pathology_annotation_sankey$node,levels=rev(unique(c(Pathol_layer1,Pathol_layer2))))
pathology_annotation_sankey$next_node <- factor(pathology_annotation_sankey$next_node,levels=rev(unique(c(Pathol_layer1,Pathol_layer2))))

pdf("pathology_annotation_sankey.pdf",width=10,height=8)
ggplot(pathology_annotation_sankey, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
    geom_sankey(flow.alpha = 0.5, node.color = "black") +
    geom_sankey_label(size = 3, color = "black") +
    theme_sankey(base_size = 12)+
    scale_fill_manual(values = c(layer1_color_list,layer2_color_list))
dev.off()

# Spot number of different pathologically annotated tissue regions
pathology_annotation_layer2_num <- as.data.frame(table(pathology_annotation$Pathology_annotation_layer2))
colnames(pathology_annotation_layer2_num) <- c("Pathology_annotation_layer2","Count")
pathology_annotation_layer2_num$logCount <- log2(pathology_annotation_layer2_num$Count)
pathology_annotation_layer2_num$Pathology_annotation_layer2 <- factor(pathology_annotation_layer2_num$Pathology_annotation_layer2, levels=Pathol_layer2)

pdf("pathology_annotation_spot_num.pdf",width=6,height=8)
ggplot(pathology_annotation_layer2_num, aes(x=Pathology_annotation_layer2, y=logCount, fill=Pathology_annotation_layer2))+
    geom_bar(stat = "identity",position = "stack")+
    coord_flip()+
    scale_x_discrete(limits = rev)+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    scale_fill_manual(values = layer2_color_list)
dev.off()

# UMI count and gene count of different pathologically annotated tissue regions
Pathol_count <- select(OMRD_demo@meta.data, c("Pathology_annotation_layer2", "nCount_RNA", "nFeature_RNA"))
Pathol_count$Pathology_annotation_layer2 <- as.character(Pathol_count$Pathology_annotation_layer2)
Pathol_count$Pathology_annotation_layer2[which(Pathol_count$Pathology_annotation_layer2 == "Necrosis")] <- "Necrosis_layer2"
Pathol_count$Pathology_annotation_layer2[which(Pathol_count$Pathology_annotation_layer2 == "Other")] <- "Other_layer2"
Pathol_count$Pathology_annotation_layer2 <- factor(Pathol_count$Pathology_annotation_layer2, levels=Pathol_layer2)
Pathol_count$logCount <- log2(Pathol_count$nCount_RNA + 1)
Pathol_count$logGene <- log2(Pathol_count$nFeature_RNA + 1)

pdf("pathol_layer2_sample_count.pdf",width=6,height=8)
    ggplot(Pathol_count, aes(x=Pathology_annotation_layer2, y=logCount, fill=Pathology_annotation_layer2))+
    geom_boxplot(outliers = FALSE, box.linewidth = 0.3, median.linewidth = 0.3, whisker.linewidth = 0.3)+
    coord_flip()+
    scale_x_discrete(limits = rev)+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    scale_fill_manual(values = layer2_color_list)
dev.off()

pdf("pathol_layer2_sample_gene.pdf",width=6,height=8)
    ggplot(Pathol_count, aes(x=Pathology_annotation_layer2, y=logGene, fill=Pathology_annotation_layer2))+
    geom_boxplot(outliers = FALSE, box.linewidth = 0.3, median.linewidth = 0.3, whisker.linewidth = 0.3)+
    coord_flip()+
    scale_x_discrete(limits = rev)+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))+
    scale_fill_manual(values = layer2_color_list)
dev.off()


# Gene expression profiles of different pathologically annotated tissue regions across the whole cohort
pathology_genes <- c("KLK8","FOLR1","KLK6","PAX8","ERBB4","KLK10","MSLN","MUC16","CLDN6","EHF","SCGB2A1","CLDN6",
                     "EHF","SCGB2A1", "SERPINE1","MMP19","RGCC","ADAMTS4","NR4A3","CRISPLD2","MMP11","COL10A1",
                     "INHBA","CXCL10","GNLY","IL7R","IGHM","CILP","FBLN2","CCN5","DPT","OGN","COL1A1","COL1A2",
                     "LPL","ADIPOQ","PLIN1","PLIN4","FABP4","CD36","FASN","MS4A1","BANK1", "FCER2","CD79A","CD3D",
                     "LTB","SELL","CCL19","CCR7","TNFRSF13C","ALOX15","CALB2","UPK3B","CPA4","PLA2G2A","CFB","VWF",
                     "CLDN5","EPAS1","MCAM","ACTA2","ACTA1","CKM","MYL2","MYH2","MB","TCAP")
pathology_names <- c("Tumor-cell-containing","Tumor-bed","Tumor-stroma","Non tumor-connective tissue","Non tumor-Adipose tissue",
                     "Non tumor-immune cells","Non tumor-mesothelium","Non tumor-vessel","Non-tumor-muscle")                 


OMRD_pathology <- OMRD_demo
Idents(OMRD_pathology) <- OMRD_pathology$Pathology_annotation_layer2
OMRD_pathology_aggreg <- AggregateExpression(OMRD_pathology,return.seurat = TRUE)
OMRD_pathology_aggreg_scale <- OMRD_pathology_aggreg@assays$RNA$scale.data[pathology_genes,pathology_names]
OMRD_pathology_aggreg_scale[OMRD_pathology_aggreg_scale > 2.7] <- 2.7
col_min <- abs(min(OMRD_pathology_aggreg_scale))*100
col_max <- abs(max(OMRD_pathology_aggreg_scale))*100

pdf("pathology_gene_expression.pdf",width=20,height=5)
pheatmap::pheatmap(t(OMRD_pathology_aggreg_scale),
        show_rownames = T, show_colnames = T,
        cluster_rows = F, cluster_cols = F,
        cellwidth = 15, cellheight = 15, border_color = "white",
        fontsize = 10, fontsize_row = 8, fontsize_col = 8, angle_col = 45,
        color = c(colorRampPalette(c('#2166ac','#f7f7f7'))(col_min),
                colorRampPalette(c('#f7f7f7','#b2182b'))(col_max)))
dev.off()


# Gene expression profiles of different clinical groups among each pathologically annotated tissue region
#tumor-cell-containing region
OMRD_demo <- JoinLayers(OMRD_demo)
OMRD_demo$MRD_status_Timepoint <- paste0(OMRD_demo$MRD_status, "_", OMRD_demo$Timepoint)
OMRD_demo$MRD_status_Timepoint <- factor(OMRD_demo$MRD_status_Timepoint, levels=c("Positive_Pre_tx","Positive_Debulking","Positive_SLL",
                                                                                  "Negative_Pre_tx","Negative_Debulking","Negative_SLL"))
OMRD_demo_tumor_cell <- subset(OMRD_demo, Pathology_annotation_layer2=="Tumor_cell_containing" & MRD_status_Timepoint != "Negative_SLL")
OMRD_demo_tumor_cell <- NormalizeData(OMRD_demo_tumor_cell, scale.factor = 10000, normalization.method = 'LogNormalize')

tumor_markers <- c("CCNE1","ITGB6","INHBB","SPP1","FZD8","PROM1","LGR5","MAFF","ATF3","CCN2","LIF","HMGCS1","CLDN16",
                   "KLK11","SLC17A1","HOXB9","IGF2BP1","NRG3","GDF10","PRLR","CTNND2","MAGEB2","EEF1A2","POU3F1")
  
pdf("tumor_cell_markers.pdf",width=10,height=5)
DotPlot(OMRD_demo_tumor_cell, features = tumor_markers, group.by="MRD_status_Timepoint", scale.by="size", scale.max=60)+
    scale_y_discrete(limits = rev)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
    scale_color_gradientn(values = seq(0,1,0.1),colours = c("#4575b4","#5c94c2", "#7bb9d6","#abd9e9",
                                                            "#e0f3f8","#ffffbf","#d73027","#800026"))
dev.off()

# same analysis can be done for tumor stroma and tumor bed regions
