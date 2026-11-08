### Figure 6 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(ggrepel)
library(reshape2)
library(ape)
library(ggtree)
library(phangorn)
library(e1071)

### Expression of tumor-related signatures in tumor-enriched niches across different clinical groups
Tumor_signature_exp <- readRDS("../data/Tumor_signature_exp_by_clinical_group.rds")

Tumor_signature_exp_scale <- scale(Tumor_signature_exp)
Tumor_signature_exp_scale[Tumor_signature_exp_scale > 1.5] <- 1.5
Tumor_signature_exp_scale[Tumor_signature_exp_scale < -1.5] <- -1.5

signature_dist <- dist(t(Tumor_signature_exp_scale))
signature_hclust <- hclust(signature_dist)
signature_tree <- as.phylo(signature_hclust)
ggtree_obj <- ggtree(signature_tree, layout = "slanted")
sig_order <- get_taxa_name(ggtree_obj)

pdf("Tumor_sig_tree.pdf",width=20,height=3)
 ggtree_obj +
 scale_y_reverse() +
 scale_x_reverse() +
 coord_flip()
dev.off()

signature_anno <- data.frame(signature = colnames(Tumor_signature_exp))
signature_anno$source <- c(rep("Gavish et al., Nature 2023", 25), rep("KEGG", 21), rep("Barkley et al., Nat Genet 2022", 10), rep("MSigDB Hallmark", 47))
signature_anno <- column_to_rownames(signature_anno, var="signature")

pheatmap::pheatmap(Tumor_signature_exp_scale[,sig_order], scale = 'none', 
    color = colorRampPalette(c("#66BB6A", "white", "#7E57C2"))(100),
    cluster_cols = F, cluster_rows = F,
    show_colnames = T, show_rownames = T,
    annotation_col = signature_anno, 
    annotation_colors = list("source"=c("Gavish et al., Nature 2023"="#e31a1c", 
                                "Barkley et al., Nat Genet 2022"="#fdbf6f", 
                                "MSigDB Hallmark"="#a6cee3", "KEGG"="#33a02c")),
    cellwidth = 30, cellheight = 30, border_color = NA,
    angle_col = "90", fontsize_row = 12, fontsize_col = 12,                                     
    width = 20, height = 5,
    file="Tumor_sig_heatmap.pdf")


### TGFb pathway gene expression analysis ###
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



### Quantification of tumor expression profiles (intra-sample heterogeneities, signaling entropy, inter-sample similarities)
# Intra-sample heterogeneities, measured by average pairwise distance (APD) in the transcriptomic space
# Here we use the demo data to demonstrate the workflow. Note that due to too few cells for some samples in the demo data, the data normalization processing may generate errors, but with the full dataset of enough spots, it should work well.
Tumor_enriched_obj$patient_Timepoint <- paste0(Tumor_enriched_obj$patient_ID,"_",Tumor_enriched_obj$Timepoint)
spot_count <- table(Tumor_enriched_obj$patient_Timepoint)
patient_timepoint_list <- names(spot_count)[which(spot_count>=2)] # note this step is only for the successful run of demo data since in the demo data some samples have very few spots
Tumor_APD <- data.frame(patient_Timepoint = patient_timepoint_list, APD = NA)

for(i in 1:length(patient_timepoint_list)){
    patient_timepoint_id = patient_timepoint_list[i]
    obj <- subset(Tumor_enriched_obj, patient_Timepoint==patient_timepoint_id)
    obj <- NormalizeData(obj, scale.factor = 10000, normalization.method = 'LogNormalize')
    APD <- mean(dist(t(obj@assays$RNA$data)))
    Tumor_APD$APD[which(Tumor_APD$patient_Timepoint==patient_timepoint_id)] <- APD
}

patient_Timepoint_meta <- dplyr::select(Tumor_enriched_obj@meta.data, c("patient_Timepoint","MRD_status_Timepoint")) %>% unique()
Tumor_APD <- left_join(Tumor_APD, patient_Timepoint_meta, by="patient_Timepoint")

pdf("Tumor_APD.pdf",width=5,height=4)
ggplot(Tumor_APD, aes(x=MRD_status_Timepoint, y=APD, color=MRD_status_Timepoint))+
    geom_boxplot(width=0.3, outlier.size=0)+
    geom_point(size=1)+
    scale_color_manual(values=c("#feb24c","#fc4e2a","#bd0026","#74a9cf","#0570b0","#023858"))+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.ticks.length = unit(0.1,'cm'))
dev.off()

# Signaling entropy rate (measuring cell differentiation potency)
library(SCENT)
data(net17Jan16)
library(org.Hs.eg.db)
library(AnnotationDbi)

gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = rownames(net17Jan16.m),
                       column = "SYMBOL",
                       keytype = "ENTREZID",
                       multiVals = "first")
net17Jan16.m.hugo <- net17Jan16.m
rownames(net17Jan16.m.hugo) <- gene_symbols
colnames(net17Jan16.m.hugo) <- gene_symbols

Tumor_exp <- Tumor_enriched_obj@assays$RNA$data
integ.l <- DoIntegPPI(exp.m = Tumor_exp, ppiA.m = net17Jan16.m.hugo)
sr.o <- CompSRana(integ.l, local = TRUE, mc.cores = 20)

cell_SR <- data.frame(SR = sr.o$SR)
rownames(cell_SR) <- integ.l$expMC@Dimnames[[2]]
Tumor_enriched_obj <- AddMetaData(Tumor_enriched_obj, cell_SR)

pdf("Tumor_signaling_entropy.pdf",width=5,height=4)
    ggplot(filter(Tumor_enriched_obj@meta.data, MRD_status_Timepoint!="Negative_SLL"), 
            aes(x=MRD_status_Timepoint, y=SR, fill=MRD_status_Timepoint))+
    geom_violin(scale="width")+
    geom_boxplot(width=0.2, fill="white", outlier.size=0.1, outlier.color="lightgrey", outlier.alpha=0.5)+
    scale_fill_manual(values=c("#feb24c","#fc4e2a","#bd0026","#74a9cf","#0570b0","#023858"))+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.ticks.length = unit(0.2,'cm'))
dev.off()

# Inter-sample transcriptomic similarities
# Here we also use the demo data to show the workflow
Tumor_enriched_subset <- subset(Tumor_enriched_obj, patient_Timepoint %in% patient_timepoint_list) # again, this step is only for the successful run of demo data since in the demo data some samples have very few spots
Tumor_enriched_subset_agg <- AggregateExpression(Tumor_enriched_subset, group.by="patient_Timepoint", return.seurat=TRUE)
Tumor_enriched_subset_agg_exp <- Tumor_enriched_subset_agg@assays$RNA$data
Tumor_enriched_subset_agg_exp <- t(Tumor_enriched_subset_agg_exp)
Tumor_enriched_subset_agg_exp_dist <- dist(Tumor_enriched_subset_agg_exp)

Tumor_enriched_subset_agg_exp_treeUPGMA  <- upgma(Tumor_enriched_subset_agg_exp_dist, method="ward.D2")	
Tumor_enriched_subset_agg_exp_treeUPGMA <- as.phylo(Tumor_enriched_subset_agg_exp_treeUPGMA)

# note this tree from demo data will look different from that presented in the paper, but just aim to demonstrate the workflow
pdf("Tumor_enriched_sample_tree.pdf",width=15,height=5)
ggtree(Tumor_enriched_subset_agg_exp_treeUPGMA, layout="slanted")+
        geom_tiplab(angle = 90, offset=-10)+
        scale_x_reverse() +
        coord_flip()
dev.off()
