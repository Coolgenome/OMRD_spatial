### Figure 3 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(reshape2)

# TLS presence across different samples 
OMRD_sample_TLS_presence <- readRDS("../data/OMRD_sample_TLS_presence.rds")

sample_count <- as.data.frame(table(OMRD_sample_TLS_presence$MRD_status_Timepoint, OMRD_sample_TLS_presence$TLS_sample_present))
colnames(sample_count)<-c("Group","TLS_present","Num")

pdf("TLS_presence.pdf",width=4,height=4)
ggplot(sample_count, aes(Group, Num, fill=TLS_present))+
    geom_bar(stat = "identity",position = "fill")+
    theme_classic()+
    scale_fill_manual(values=c("0"="#cefce5","1"="#33a02c"))+
    theme(axis.text.x = element_text(angle = 45, hjust = 1), 
          axis.ticks.length = unit(0.2,'cm'),
          legend.position = "right")+
    guides(fill=guide_legend(title = NULL))
dev.off()


# Tissue area occupied by TLS across different pathologically annotated regions
# Here we only focus on the tumor region, and use ridge plot to represent regional TLS densities
# It should be noted that in the fitted curve, the peak in the left side essentially represents samples with no or very low TLS spots in the analyzed regions, 
# so peaks that emerge in the right side of the curve are what we aim to compare between groups
TLS_prop_by_path_region <- readRDS("../data/TLS_prop_by_path_region.rds")
  
library(ggridges)
library(scales)

pdf("TLS_spot_prop_debulking_stroma.pdf",width=3,height=1)
ggplot(filter(TLS_prop_by_path_region, path_region=="Tumor_stroma" & Timepoint == "Debulking"), 
    aes(x = all_TLS_prop, y = 0, fill = MRD_status)) +
    geom_density_ridges(alpha = 0.5, scale=1, from = 0) +
    scale_fill_manual(values=c("#fdb462","#80b1d3"))+
    theme_classic()
dev.off()

# simialr way to plot others, the fitting and plotting limit can be adjusted accordingly


# TLS maturation status and expression profile
# We aggregated TLS regions as pseudobulk
TLS_region_exp <- readRDS("../data/TLS_region_exp.rds")
TLS_region_meta <- readRDS("../data/TLS_region_meta.rds")

# set up Seurat object and processing
TLS_region <- CreateSeuratObject(counts = TLS_region_exp, meta.data = TLS_region_meta)
TLS_region <- NormalizeData(TLS_region, scale.factor = 10000, normalization.method = 'LogNormalize')
TLS_region <- FindVariableFeatures(TLS_region, nfeatures = 3000)
TLS_region <- ScaleData(TLS_region, features=rownames(TLS_region))

# pie chart to show the counts of TLS at different maturation status
TLS_num <- as.data.frame(table(TLS_region$TLS_class))
colnames(TLS_num)<-c("TLS_class","Num")

pdf("TLS_class_count.pdf",width=3,height=3)
ggplot(TLS_num, aes("",Num,fill=TLS_class))+
    geom_bar(stat = "identity",position = "fill")+
    coord_polar(theta = "y") + 
    theme_void() + 
    scale_fill_manual(values=c("E_TLS"="#8dd3c7","P_TLS"="#fb8072","S_TLS"="#bebada"))
dev.off()

# TLS expression profile
# Here we show the expression of key TLS/immune functional markers expressed across TLSs from different groups
# Despite not all the genes are statistically significant given the relatively limited sample size in each comparative group 
# (TLS in different maturation staus across different clinical groups), we nevertheless aim to present an overall trend here.
TLS_genes_pre <- c("CCL19","CXCL13","CXCR5","CCR7","CD27","CD22","CD37","CD69","TNFRSF13B",
                   "TNFRSF13C","ICOS","CD40","CD40LG","CD86","CD83","VEGFA","CD276")

TLS_genes_debulking <- c("CD80","CD86","CD27","CD69","TNFRSF13C","TNFRSF9","ICOS","CD40","CD40LG",
                         "CCL19","CCL21","CXCL13","CD70","CXCR4","CXCR5","IL2RB","IFNGR2","FCRL4",
                         "FCRL5","IL10","CD22","CD72","IL17RB","IL16","IL4R","IL5","IL6","CCL14",
                         "CXCL6","TGFBR2","VEGFA")

TLS_region$group_TLS_class <- paste0(TLS_region$MRD_status_Timepoint, "_", TLS_region$TLS_class)
TLS_region$group_TLS_class <- factor(TLS_region$group_TLS_class, levels=c("Positive_Pre_tx_E_TLS","Positive_Debulking_E_TLS","Positive_Debulking_P_TLS","Positive_Debulking_S_TLS",
                                                                    "Positive_SLL_E_TLS","Positive_SLL_P_TLS","Positive_SLL_S_TLS","Negative_Pre_tx_E_TLS","Negative_Pre_tx_P_TLS",
                                                                    "Negative_Pre_tx_S_TLS","Negative_Debulking_E_TLS","Negative_Debulking_P_TLS","Negative_Debulking_S_TLS",
                                                                    "Negative_SLL_E_TLS"))

pdf("TLS_exp_pre.pdf",width=10,height=5)
DotPlot(subset(TLS_region, Timepoint %in% c("Pre_tx")),
        features = TLS_genes_pre, group.by="group_TLS_class", scale.by="size")+
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))+
    scale_color_gradientn(values = seq(0,1,0.1),colours = c("#4575b4","#7bb9d6","#abd9e9","#e0f3f8",
                                                            "#ffffbf","#fdb462","#d73027","#800026"))
dev.off()

pdf("TLS_exp_debulking.pdf",width=12,height=5)
DotPlot(subset(TLS_region, Timepoint %in% c("Debulking")),
        features = TLS_genes_debulking, group.by="group_TLS_class", scale.by="size")+
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))+
    scale_color_gradientn(values = seq(0,1,0.1),colours = c("#4575b4","#7bb9d6","#abd9e9","#e0f3f8",
                                                            "#ffffbf","#fdb462","#d73027","#800026"))
dev.off()
