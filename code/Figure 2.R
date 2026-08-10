### Figure 2 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(reshape2)

# Data reading, setting up seurat object, and data processing is the same as done in Figure 1.R

# UMAP embedding of the data colored by spatial niches
pdf("OMRD_umap.pdf",width=7.5,height=5)
ggplot(OMRD_demo@meta.data, aes(x=UMAP1, y=UMAP2, color=spatial_niche)) +
  geom_point(size=2) +
  scale_color_manual(values = c("#80b1d3","#ff7f00","#96F148","#6a3d9a","#df65b0","#D10000","#0000FF",
                                "#006837","#fccde5","#ffed6f","#d6604d","#02818a","#fdb462","#d9d9d9")) +
  theme_classic() +
  theme(legend.position = "right", legend.title = element_blank(), legend.text = element_text(size=12),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank())
dev.off()

# marker genes for different spatial niches
Spatial_niche_marker <- c("CD3D","CD3E","CD8A","MS4A1","CXCL13","IGHG1","IGHA1","JCHAIN","XBP1",
                          "CD68","CD163","LIPA","SPP1", "DPT","COL14A1","IGFBP6","INHBA","POSTN",
                          "FAP","FN1","VWF","EGFL7","PECAM1","CD34","CNN1","MCAM","ACTA2","RGS5",
                          "CSPG4","CKM","MYH7","MB","MYH1","MYL1","CALB2","LRRN4","ITLN1","UPK3B",
                          "ADIPOQ","PLIN1","PLIN4","CD36","LPL","AKR1C4","FGG","APOA2","ALDOB","ALB",
                          "PAX8","EPCAM","WFDC2","SOX17","CLDN7")

pdf("OMRD_spatial_niche_marker_exp.pdf",width=15,height=5)
DotPlot(OMRD_demo, features = Spatial_niche_marker, group.by="spatial_niche", scale.by="size")+
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))+
    scale_color_gradientn(values = seq(0,1,0.1),colours = c("#4575b4","#5c94c2", "#7bb9d6","#abd9e9",
                                                            "#e0f3f8","#ffffbf","#d73027","#800026"))
dev.off()



# TME spatial niche composition of different clinical groups
TME_niches <- c("T/B_cell_enriched", "Plasma_cell_enriched", "Macrophage_enriched", "Fib_IGFBP6", "CAF_FAP", 
                "Endothelial_enriched", "Vessel&SMC", "Muscle", "Mesothelial_enriched", "Adipocyte")
OMRD_demo_TME <- filter(OMRD_demo@meta.data, Pathology_annotation_layer1=="Tumor" & 
                                             spatial_niche %in% TME_niches & 
                                             MRD_status_Timepoint != "Negative_SLL") # here we only look at TME in the tumor region
OMRD_demo_TME$MRD_status_Timepoint <- as.character(OMRD_demo_TME$MRD_status_Timepoint)
OMRD_demo_TME$spatial_niche <- as.character(OMRD_demo_TME$spatial_niche)

group_TME_compos_table <- as.data.frame(prop.table(table(OMRD_demo_TME$MRD_status_Timepoint, OMRD_demo_TME$spatial_niche),margin=1))
colnames(group_TME_compos_table) <- c("MRD_status_Timepoint", "spatial_niche", "Prop")
group_TME_compos_table <- group_TME_compos_table %>%
                          reshape2::dcast(formula= MRD_status_Timepoint ~ spatial_niche, value.var="Prop") %>%
                          column_to_rownames(var="MRD_status_Timepoint")

group_TME_compos_table_scale <- scale(group_TME_compos_table)
group_TME_compos_table_scale[group_TME_compos_table_scale > 1.5] = 1.5
group_TME_compos_table_scale[group_TME_compos_table_scale < -1.5] = -1.5

# here we provide results from the whole cohort
group_TME_compos_table_scale <- readRDS("../data/group_TME_compos_table_scale.rds")

# plot the heatmap
pheatmap::pheatmap(group_TME_compos_table_scale, 
    color = c(colorRampPalette(c("#276419", "#f7f7f7"))(150),
                colorRampPalette(c("#f7f7f7", "#c51b7d"))(150)), 
    show_colnames = T, show_rownames = T, 
    cluster_cols = T, cluster_rows = T, 
    clustering_distance_rows = "euclidean", 
    clustering_distance_cols = "euclidean", 
    clustering_method = "ward.D2",
    cellwidth = 35, cellheight = 35, border_color = "white",
    angle_col = "45", fontsize_row = 15, fontsize_col = 15,
    width = 10, height = 5, file ="TME_composition.pdf")



# Comparison of individual cell prop
# Here we use plasma cell as an example for patient-matched analysis
cell_prop_paired_plasma <- readRDS("../data/cell_prop_paired_plasma.rds")

pdf("Plasma_prop.pdf",width=3,height=4)
ggplot(cell_prop_paired_plasma, aes(x=group, y= Prop))+
    geom_boxplot(width=0.4, outlier.alpha=0, aes(color=group))+
    geom_point(size = 5, alpha = 1, aes(color=group)) +
    geom_line(aes(group=patient_ID),color="grey") +
    ggtitle("Plasma")+
    theme_classic()+
    theme(axis.ticks.length = unit(0.2,'cm'),axis.text.x = element_text(angle = 45, hjust = 1),legend.position = "none")+
    scale_color_manual(values = c("#feb24c","#fc4e2a","#74a9cf","#0570b0"))+
    guides(fill=guide_legend(title = NULL))
dev.off()


# Analyze the spatial distribtuion of different spatial niches
# We calculate univariate Moran's I to measure spatial auto-correlation, ie, spatial aggregration of niches;
# we use bivariant Moran's I to measure spatial co-localization among different niches
library(spdep)
spatial_moran <- function(obj, featureA, featureB, k = 18, assay = "gene") {
                moran_dataframe <- matrix(0, nrow = 1, ncol = 8)
                colnames(moran_dataframe) <- c("Moran", featureA, featureB, "PCC", "Diff", paste0(featureA, "_Self"),  paste0(featureB, "_Self"), "Max")
                if (assay == "gene"){
                                feature1 <- obj@assays$Spatial@data[featureA, ]  # replace gene 1
                                feature2 <- obj@assays$Spatial@data[featureB, ]  # replace gene 2
                }else if(assay == "meta"){
                                feature1 <- obj@meta.data[,featureA ]  # replace gene 1
                                feature2 <- obj@meta.data[,featureB ]  # replace gene 2
                }else if(assay == "gene_meta"){
                                feature1 <- obj@assays$Spatial@data[featureA, ]  # replace gene 1
                                feature2 <- obj@meta.data[,featureB ]  # replace gene 2
                }
                
                gene1 <- feature1
                gene2 <- feature2

                coords <- as.data.frame(obj@images[[1]]$centroids@coords)  # image coordinates
                x <- coords$x
                y <- coords$y
                coords_matrix <- as.matrix(cbind(x, y))
                knn <- knearneigh(coords_matrix, k = k) 
                nb <- knn2nb(knn)
                listw <- nb2listw(nb, style = "W")

                gene2_lag <- lag.listw(listw, gene2)
                gene1_lag <- lag.listw(listw, gene1)

                bivariate_moran1 <- cor(gene1, gene2_lag)
                bivariate_moran2 <- cor(gene2, gene1_lag)
                corrlation_raw <- cor(gene1, gene2)

                moran_dataframe[,1] <- c(bivariate_moran1 + bivariate_moran2) / 2
                moran_dataframe[,2] <- bivariate_moran1
                moran_dataframe[,3] <- bivariate_moran2
                moran_dataframe[,4] <- corrlation_raw
                moran_dataframe[,5] <- moran_dataframe[,1] - moran_dataframe[,4]

                moran_gene1 <- moran(gene1, listw, length(nb), Szero(listw))
                #print(geneA);print(moran_gene1[[1]])
                moran_gene2 <- moran(gene2, listw, length(nb), Szero(listw))
                #print(geneB);print(moran_gene2[[1]])
                moran_dataframe[,6] <-  moran_gene1[[1]]
                moran_dataframe[,7] <-  moran_gene2[[1]]
                moran_dataframe[,8] <-  max(c(bivariate_moran1, bivariate_moran2))
                return (moran_dataframe)
                
}

# need to prepare a data.frame with spot barcode, annotations, sample_ID and spatial coordinates, then apply the above function for Moran's I calculation
# Here we provide results from the whole cohort
spatial_niche_univariate_moran <- readRDS("../data/spatial_niche_univariate_moran.rds")

spatial_niche_univariate_moran_pre <- spatial_niche_univariate_moran[c(1,4),]
# cap exterme values for better visualization
spatial_niche_univariate_moran_pre[spatial_niche_univariate_moran_pre > 0.2] <- 0.2
spatial_niche_univariate_moran_pre[spatial_niche_univariate_moran_pre < 0.05] <- 0.05

pheatmap::pheatmap(t(spatial_niche_univariate_moran_pre),
        color = c(colorRampPalette(c("#ffffcc", "#ffeda0"))(100),
                    colorRampPalette(c("#ffeda0", "#fed976"))(100),
                    colorRampPalette(c("#fed976", "#feb24c"))(100),
                    colorRampPalette(c("#feb24c", "#fd8d3c"))(100),
                    colorRampPalette(c("#fd8d3c", "#fc4e2a"))(100),
                    colorRampPalette(c("#fc4e2a", "#e31a1c"))(100),
                    colorRampPalette(c("#e31a1c", "#bd0026"))(100),
                    colorRampPalette(c("#bd0026", "#800026"))(100)), 
        show_colnames = T, show_rownames = T,
        cluster_cols = T, cluster_rows = T, 
        clustering_distance_rows = "euclidean", 
        clustering_distance_cols = "euclidean", 
        clustering_method = "ward.D2",
        cellwidth = 35, cellheight = 35, border_color = "white",
        angle_col = "45", fontsize_row = 15, fontsize_col = 15,
        width = 5, height = 10,
        file ="spatial_niche_univariate_moran_pre.pdf")
# similar for plotting debulking samples

# For density ridge plot of bivariant Moran's I
# Given some samples have multiple isolated tissue regions (such as samples with several core biopies),
# we have manually separated each region before calculating spatial matrices
spatial_niche_bivariate_moran <- readRDS("../data/spatial_niche_bivariate_moran.rds")

library(ggridges)
pdf("Bivaraint Moran_TB_Tumor_MRD_pos.pdf",width=5,height=1)
ggplot(filter(spatial_niche_bivariate_moran, 
                spatial_niche_pair == "T/B_cell_enriched:Tumor_enriched" & 
                MRD_status_Timepoint %in% c("Positive_Pre_tx","Positive_Debulking")),
    aes(x = Moran, y = 0, fill = MRD_status_Timepoint)) +
    geom_density_ridges(alpha = 0.5) +
    scale_fill_manual(values=c("#6baed6","#e31a1c"))+
    theme_classic()
dev.off()
# similar for plotting other spatial niche pairs


# Spatial community analysis
# We clustered spatial niches by their the neighborhood compositions, and defined spatial communities (SCs)
# SC compositions
SC_composition <- readRDS("../data/SC_composition.rds")
SC_composition$spatial_niche <- factor(SC_composition$spatial_niche, 
                                        levels=c("T/B_cell_enriched", "Plasma_cell_enriched", "Macrophage_enriched", "Fib_IGFBP6",
                                                 "CAF_FAP", "Endothelial_enriched", "Vessel&SMC", "Muscle", "Mesothelial_enriched",
                                                 "Adipocyte", "Hepatocyte", "Tumor_enriched", "Mixed_epithelial"))

pdf("SC_composition.pdf",width=5,height=3)
ggplot(SC_composition, aes(SC, Freq, fill=spatial_niche))+
    geom_bar(stat = "identity",position = "fill")+
    coord_flip()+
    scale_x_discrete(limits = rev)+
    theme_classic()+
    scale_fill_manual(values=c("#80b1d3","#ff7f00","#96F148","#6a3d9a","#df65b0","#D10000","#0000FF",
                               "#006837","#fccde5","#ffed6f","#d6604d","#02818a","#fdb462","#d9d9d9"))+
    theme(axis.ticks.length = unit(0.1,'cm'))+
    guides(fill=guide_legend(title = NULL))
dev.off()

# Next we calculate the enrichment of SCs within the tumor regions of different clinical groups, and do the Roe plot
SC_group_Roe <- readRDS("../data/SC_group_Roe.rds")
col_min <- (1-min(SC_group_Roe))*100
col_max <- (max(SC_group_Roe)-1)*100

pheatmap::pheatmap(t(SC_group_Roe),
    color = c(colorRampPalette(c("#4575b4",'white'))(col_min), 
              colorRampPalette(c('white',"#d73027"))(col_max)),
    cluster_rows = T, cluster_cols = F,
    clustering_distance_cols = "euclidean",
    clustering_method = "ward.D2",
    cellwidth = 35, cellheight = 35, border_color = "white",
    angle_col = "45", fontsize_row = 15, fontsize_col = 15,
    width = 5, height = 10,
    file ="SC_clinical_group_Roe.pdf")
