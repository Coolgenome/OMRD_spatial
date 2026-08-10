### Figure 5 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(reshape2)
library(infercnv)
library(SpatialInferCNV)
library(ape)
library(ggtree)
library(phangorn)
library(e1071)

# spatial inferCNV analysis and building phylogenetic tree
# after running spatial infercnv, we identify tumor clones based on phylogenetic tree and CNA profiles, 
# we then calculate the average CNA profile for each tumor clone, here we provide the CNA profiles
Acc67_clone_profile <- readRDS("../data/Acc67_clone_profile.rds")
Acc67_clone_anno <- readRDS("../data/Acc67_clone_anno.rds")

Acc67_clone_dist <- dist(Acc67_clone_profile)
Acc67_clone_treeNJ  <- nj(Acc67_clone_dist)
Acc67_clone_treeNJ <- root(Acc67_clone_treeNJ, outgroup = "ref", resolve.root = TRUE)
Acc67_clone_treeNJ <- as.phylo(Acc67_clone_treeNJ)

allnode = Acc67_clone_treeNJ$tip.label
cluster = allnode
names(cluster) = allnode

groupInfo <- lapply(levels(as.factor(cluster)), function(cc, cluster, allnode){
    return(names(cluster)[cluster == cc])
},	cluster, allnode)					 
names(groupInfo) <- names(table(cluster))

Acc67_clone_treeNJ_w_anno = groupOTU(Acc67_clone_treeNJ, groupInfo)

# processing clone annotation data
Acc67_clone_sample_df <- Acc67_clone_anno %>% rownames_to_column(var="Barcode")
Acc67_clone_sample_df$sample_ID <- str_extract(Acc67_clone_sample_df$Barcode, "[A-Za-z0-9]+_\\d+[A-Za-z]+")
clone_composition <- table(Acc67_clone_sample_df$sample_ID, Acc67_clone_sample_df$Node)
clone_composition_df <- data.frame(matrix(as.vector(clone_composition), ncol = ncol(clone_composition)))
rownames(clone_composition_df) <- rownames(clone_composition)
colnames(clone_composition_df) <- colnames(clone_composition)
clone_composition_df<- as.data.frame(t(clone_composition_df))
clone_composition_df$node <- c(1, 2, 3, 4, 5, 6)

# plot clone tree
Tissue_col <- c("#dd3497","#7a0177","#fa9fb5")
names(Tissue_col) <- colnames(clone_composition_df)[1:3]

clone_color=c("#a6cee3","#1f78b4","#b2df8a","#33a02c","#fb9a99","#e31a1c","#d9d9d9")
names(clone_color) <- c("Clone 1","Clone 2","Clone 3","Clone 4","Clone 5", "Clone 6","ref")

gp <- ggtree(Acc67_clone_treeNJ_w_anno, aes(color = group), size = 2) + 
        theme_tree() +
        #geom_text(aes(label = node)) +
        scale_color_manual(values=clone_color)+
        geom_tippoint(size=10)
        
gp <- flip(gp, 9,12)

pie_df <- nodepie(clone_composition_df, cols = 1:3, color =  Tissue_col)
dis_node <- gp$data[gp$data$isTip,]
gp_combo <- inset(gp, pie_df, height = 0.3, width = 0.3, hjust = c(-0.8 - max(dis_node$x) + 
                dis_node$x[1:dim(dis_node)[1]-1]),  vjust = 0.05) 

pdf("Acc67_clone_tree_w_anno.pdf",width=3.5,height=5)
gp_combo
dev.off()

# heatmap of CNA profiles
clone_order <- get_taxa_name(gp_combo)
Acc67_clone_profile <- Acc67_clone_profile[clone_order,]
# make two sides (gain and loss) balanced before plotting
min_end_val <- min(max(Acc67_clone_profile)-1, 1-min(Acc67_clone_profile))
if(max(Acc67_clone_profile)-1 == min_end_val){
    Acc67_clone_profile[Acc67_clone_profile < 1-min_end_val] <- 1-min_end_val
}else {
   Acc67_clone_profile[Acc67_clone_profile > 1+min_end_val] <- 1+min_end_val
}
# denoise
Acc67_clone_profile[Acc67_clone_profile < 1.03 & Acc67_clone_profile > 0.97] <- 1
# plot
pheatmap::pheatmap(Acc67_clone_profile, scale = 'none', 
        color = colorRampPalette(c("navy", "white", "firebrick"))(50),
        cluster_cols = F, cluster_rows = F, 
        gaps_row = NULL, gaps_col = seg.chr, 
        angle_col = "90", fontsize = 8,
        annotation_col = col_anno_clean, 
        show_colnames = F, show_rownames = F, 
        border_color = NA,
        width = 10,height = 3,
        file="Acc67_clone_cna_heatmap.pdf")



# Phenotypic profiles and TME architecture of tumor clones
# Here we use the demo data that we have set up in Figure 4 (Tumor_enriched_obj) to demonstrate the workflow.
Tumor_enriched_obj_ACC67 <- subset(Tumor_enriched_obj, patient_ID=="Acc67")
Tumor_enriched_obj_ACC67 <- NormalizeData(Tumor_enriched_obj_ACC67, scale.factor = 10000, normalization.method = 'LogNormalize')
Tumor_enriched_obj_ACC67 <- FindVariableFeatures(Tumor_enriched_obj_ACC67, nfeatures = 3000)
Tumor_enriched_obj_ACC67 <- ScaleData(Tumor_enriched_obj_ACC67, features=rownames(Tumor_enriched_obj_ACC67))

# add clone information
rownames(Acc67_clone_anno) <- gsub("Acc67_", "", rownames(Acc67_clone_anno))
Tumor_enriched_obj_ACC67 <- AddMetaData(Tumor_enriched_obj_ACC67, Acc67_clone_anno)

# calculate the signature scores for important tumor-related signatures/metaprograms
tumor_related_signature <- readRDS("../data/tumor_related_signature.rds")

library(GSVA)
Tumor_ACC67_sig <- gsva(Tumor_enriched_obj_ACC67@assays$RNA$data, tumor_related_signature, method="ssgsea")
Tumor_ACC67_sig <- as.data.frame(t(Tumor_ACC67_sig))
colnames(Tumor_ACC67_sig) <- names(tumor_related_signature)
Tumor_enriched_obj_ACC67 <- AddMetaData(Tumor_enriched_obj_ACC67, Tumor_ACC67_sig)

pdf("Acc67_MYC_signaling.pdf",width=4,height=3)
VlnPlot(Tumor_enriched_obj_ACC67, features = "Gavish_MP20.MYC", group.by="Node", pt.size=0, col=clone_color) +
    stat_summary(fun = median, geom = "point", color = "black")
dev.off()
# similar method for plotting other signatures

# For the TME architectures of tumor clones, we used the min. dist. matrix calculated in Figure 4, and map the tumor clones defined here.
Tumor_TME_min_dist <- readRDS("../data/Tumor_TME_min_dist.rds")
Tumor_TME_min_dist_Acc67 <- filter(Tumor_TME_min_dist, center_cell_barcode %in% rownames(Acc67_clone_anno))
Tumor_TME_min_dist_Acc67 <- left_join(Tumor_TME_min_dist_Acc67, 
                                rownames_to_column(Acc67_clone_anno, var="center_cell_barcode"), 
                                by = "center_cell_barcode")

pdf("Acc67_clone_CAF_min_dist.pdf",width=4.5,height=4)
ggplot(Tumor_TME_min_dist_Acc67, aes(Node, CAF_FAP))+
    geom_violin(scale="width", aes(fill=Node, color=Node))+
    geom_boxplot(outlier.alpha=0.1, outlier.size=0.1, width=0.15, fill="#f0f0f0")+
    ggtitle("Min dist of tumor clones to CAF_FAP")+
    theme_classic()+
    theme(axis.ticks.length = unit(0.2,'cm'))+
    theme(axis.text.x = element_text(angle=60,hjust = 1))+
    guides(fill=guide_legend(title = "group"))+
    scale_color_manual(values = clone_color)+
    scale_fill_manual(values = clone_color)
dev.off()
# similar method for plotting the min. dist. of tumor clone to other TME niches



# MYC copy number analysis
# The inferred MYC copy number was extracted from original spatial InferCNV output
Acc67_MYC_inferCNV <- readRDS("../data/Acc67_MYC_inferCNV.rds")

pdf("Acc67_MYC_inferCNV.pdf",width=4.5,height=4)
ggplot(Acc67_inferCNV_for_plot, aes(x=sample_ID, y=MYC, fill=sample_ID))+
    geom_violin(adjust=3)+
    geom_boxplot(width=0.3, fill="white")+
    scale_fill_manual(values=Tissue_col)+
    theme_classic()+
    theme(axis.ticks.length = unit(0.2,'cm'))+
    theme(axis.text.x = element_text(angle=60,hjust = 1))
dev.off()

# MYC FISH results
Acc67_MYC_FISH <- readRDS("../data/Acc67_MYC_FISH.rds")

pdf("Acc67_MYC_FISH.pdf",width=4.5,height=4)
ggplot(Acc67_MYC_FISH, aes(x=sample_ID, y=Ratio, fill=sample_ID))+
    geom_violin(adjust=1,scale="width")+
    geom_boxplot(width=0.3, fill="white")+
    scale_fill_manual(values=Tissue_col)+
    theme_classic()+
    theme(axis.ticks.length = unit(0.2,'cm'))+
    theme(axis.text.x = element_text(angle=60,hjust = 1))
dev.off()


# TGFb pathway gene expression analysis
# We calculated the DEGs of all tumor-enriched niches across 5 clinical groups, and identified genes that are related to the TGFb pathway across different groups.
bg <- read.csv("../data/TGFb_tumor_expression.csv", check.names = FALSE)
sig <- read.csv("../data/TGFb_tumor_statistics.csv")

# Processing the expression values, formating, scaling
bg_long <- bg %>% pivot_longer(-gene, names_to = "cluster", values_to = "avg_expression")
bg_long <- bg_long %>%
  group_by(gene) %>%
  dplyr::mutate(z = pmin(pmax((avg_expression - mean(avg_expression)) / sd(avg_expression), -2), 2)) %>%
  ungroup()

# set up group orders
group_order  <- c("Positive_Pre_tx","Positive_Debulking","Positive_SLL",
                   "Negative_Pre_tx","Negative_Debulking")

# order genes by avg_log2FC
gene_order <- sig %>%
  group_by(gene) %>%
  slice_max(order_by = avg_log2FC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::mutate(group_rank = match(cluster, group_order)) %>%
  arrange(group_rank, desc(avg_log2FC)) %>%
  pull(gene)

bg_long$cluster <- factor(bg_long$cluster, levels = rev(group_order))
bg_long$gene    <- factor(bg_long$gene, levels = gene_order)
sig$cluster     <- factor(sig$cluster, levels = rev(group_order))
sig$gene        <- factor(sig$gene, levels = gene_order)

# plotting
p <- ggplot() +
  geom_tile(data = bg_long, aes(x = gene, y = cluster, fill = z)) +
  scale_fill_gradientn(
    colors = c("#053061", "#2166ac", "#4393c3", "#92c5de", "#d1e5f0","#f7f7f7",
                "#fddbc7", "#f4a582", "#d6604d", "#b2182b", "#67001f"),
    limits = c(-2, 2), values = scales::rescale(c(-2, -1.6, -1.2, -0.8, -0.4, 0, 0.4, 0.8, 1.2, 1.6, 2)),
    name = "Avg. exp.") +
  geom_point(data = sig, aes(x = gene, y = cluster, size = avg_log2FC),
             shape = 21, fill = "white", color = "black", stroke = 1.1) +
  scale_size_continuous(range = c(1, 9), breaks = c(1, 2, 3), name = "Avg. logFC") +
  labs(title = "TGFb pathway gene expression") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 9),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    plot.title  = element_text(size = 12, hjust = 0),
    plot.caption = element_text(size = 8, face = "italic", color = "grey40"),
    legend.position = "right"
  )

ggsave("TGFb_tumor_exp_heatmap.pdf", p, width = 20, height = 4.2)