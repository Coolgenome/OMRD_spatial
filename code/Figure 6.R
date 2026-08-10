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



### Spatially informed MRD composite score
# We calculated the MRD composite score (see Methods for score construction) on the pseudobulk expression profile of IDS samples.
# here we provide the calculation results from the whole cohort
Patient_MRD_composite_score <- readRDS("../data/Patient_MRD_composite_score.rds")

# here we use Firth bias reduced regression for modeling of MRD outcome
library(logistf)
firth_combined_score_model <- logistf(MRD_outcome ~ MRD_composite_score + HRD_Status + Gross_residual_disease + Neoadjuvant_cycle_num, 
                                data = Patient_MRD_composite_score, control = logistf.control(maxit = 1000))
summary(firth_combined_score_model)

# Forest plot
library(broom)
coef_df <- tibble(
    term = names(firth_combined_score_model$coefficients),
    estimate = firth_combined_score_model$coefficients,
    conf.low = firth_combined_score_model$ci.lower,
    conf.high = firth_combined_score_model$ci.upper
) %>%
filter(term != "(Intercept)")

coef_df <- coef_df %>%
    mutate(logOR = estimate,
        OR = exp(estimate),
        OR_low = exp(conf.low),
        OR_high = exp(conf.high))

coef_df$term <- factor(coef_df$term, levels=coef_df$term)

pdf("MRD_predict_logOR.pdf",width=7,height=5)
ggplot(coef_df, aes(x = term, y = logOR, ymin = conf.low, ymax = conf.high)) +
    geom_pointrange() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    coord_flip() +
    labs(x = "Predictors", y = "Odds Ratio (95% CI)", 
        title = "Forest Plot of Logistic Regression") +
    theme_classic()
dev.off()

# MRD composite score expression in the study cohort
# We constructed pseudobulk profiles and calculated MRD composite score at the sample level, then compared it across different clinical groups
Study_cohort_sample_MRD_score <- readRDS("../data/Study_cohort_sample_MRD_score.rds")
      
pdf("MRD_composit_score_sample.pdf",width=3,height=4)
ggplot(Study_cohort_sample_MRD_score,
       aes(x=MRD_status_Timepoint, y=MRD_composite_score, color=MRD_status_Timepoint))+
    geom_boxplot(width=0.4, outlier.alpha=0)+
    geom_jitter(width=0.1)+
    scale_color_manual(values=c("#feb24c","#fc4e2a","#74a9cf","#0570b0"))+
    theme_classic()+
    theme(axis.text.x=element_text(angle = 45, hjust = 1))+
    theme(axis.ticks.length = unit(0.1,'cm'), legend.position = "none")
dev.off()

# survival analysis using MRD composite score as a cutoff
library(survival)
library(survminer)

surv_object <- Surv(time = Patient_MRD_composite_score$OS, 
                    event = Patient_MRD_composite_score$OS_censor)

# identify optimal cutoff value
os_cut_res <- surv_cutpoint(
    data = Patient_MRD_composite_score,
    time = "OS",
    event = "OS_censor",
    variables = "MRD_composite_score",
    minprop = 0.1
)

Patient_MRD_composite_score$OS_group <- surv_categorize(os_cut_res)$MRD_composite_score
surv_fit <- survfit(surv_object ~ OS_group, data = Patient_MRD_composite_score)

pdf("Survival_by_MRD_risk.pdf",width=7,height=7)
ggsurvplot(surv_fit, 
           data = Patient_MRD_composite_score,
           pval = TRUE, 
           conf.int = FALSE,
           surv.median.line = "hv",
           risk.table = TRUE,
           legend.labs = levels(Patient_MRD_composite_score$OS_group), 
           palette=c("#d6604d","#4393c3"),
           ggtheme = theme_classic())
dev.off()



### Correlation of tumor signature with published cancer metaprograms
# the signature score was calculated on tumor-enriched niches, here we provide the results from the whole cohort
MRD_sig_correlation <- readRDS("../data/MRD_sig_correlation.rds")

# plot with top pathways labeled
pdf("MRD_sig_cor.pdf",width=8,height=5)
ggplot(MRD_sig_correlation, 
        aes(x=signature, y=Pearson, color=Pearson_pval_adj_inv, 
            size=Pearson_abs, label=signature))+
    geom_point()+
    scale_color_gradient2(low ="#ffffbf", mid ="#fee090", high ="#a50026")+
    theme_classic()+
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())+
    geom_text_repel(data = filter(MRD_sig_correlation, Pearson > 0.466 | Pearson < -0.25),
                    size = 2, point.padding = 0, color = "black",  min.segment.length = 0, 
                    box.padding = .2, max.overlaps = 50)
dev.off()



# Analysis in the TCGA cohort
# The MRD composite score was calculated in TCGA bulk data using similar method.
TCGA_MRD_score <- readRDS("./.data/TCGA_MRD_score.rds")

# association with disese stage and gross residual disease
pdf("TCGA_MRD_score_stage.pdf",width=4,height=4)
ggplot(filter(TCGA_MRD_score, stage %in% c("stage2","stage3","stage4")), 
        aes(x=stage, y=MRD_composite_score, fill=stage))+
    geom_violin(scale="width")+
    stat_summary(fun = "median", geom='point', size = 3, colour = "black")+
    scale_fill_manual(values=c("#a6cee3","#fdbf6f","#e31a1c"))+
    ggtitle("TCGA disease stage")+
    theme_classic()+
    theme(axis.text.x=element_text(angle = 45, hjust = 1))+
    theme(axis.ticks.length = unit(0.1,'cm'), legend.position = "none")
dev.off()

pdf("TCGA_MRD_score_residual_disease.pdf",width=3,height=4)
ggplot(filter(TCGA_MRD_score, residual_disease %in% c("Yes","No")), 
        aes(x=residual_disease, y=MRD_composite_score, fill=residual_disease))+
    geom_violin(scale="width")+
    stat_summary(fun = "median", geom='point', size = 3, colour = "black")+
    scale_fill_manual(values=c("#a6cee3","#fdbf6f"))+
    ggtitle("TCGA gross residual disease")+
    theme_classic()+
    theme(axis.text.x=element_text(angle = 45, hjust = 1))+
    theme(axis.ticks.length = unit(0.1,'cm'), legend.position = "none")
dev.off()

# survival analysis
TCGA_surv_object_OS <- Surv(time = TCGA_MRD_score$OS_MONTHS, event = TCGA_MRD_score$OS_status)
os_cut_res <- surv_cutpoint(
    data = TCGA_MRD_score,
    time = "OS_MONTHS",
    event = "OS_status",
    variables = "MRD_composite_score",
    minprop = 0.1
)
TCGA_MRD_score$OS_group <- surv_categorize(os_cut_res)$MRD_composite_score
TCGA_surv_fit_OS <- survfit(TCGA_surv_object_OS ~ OS_group, data = TCGA_MRD_score)

pdf("TCGA_OS_by_MRD_risk.pdf",width=7,height=7)
ggsurvplot(TCGA_surv_fit_OS, 
           data = TCGA_MRD_score,
           pval = TRUE, 
           conf.int = FALSE,
           risk.table = TRUE,
           surv.median.line = "hv",
           legend.labs = levels(TCGA_MRD_score$OS_group), 
           palette=c("#d6604d","#4393c3"),
           ggtheme = theme_classic())
dev.off()

TCGA_surv_object_DFS <- Surv(time = TCGA_MRD_score$DFS_MONTHS, event = TCGA_MRD_score$DFS_status)
dfs_cut_res <- surv_cutpoint(
    data = TCGA_MRD_score,
    time = "DFS_MONTHS",
    event = "DFS_status",
    variables = "MRD_composite_score",
    minprop = 0.1
)
TCGA_MRD_score$DFS_group <- surv_categorize(dfs_cut_res)$MRD_composite_score
TCGA_surv_fit_DFS <- survfit(TCGA_surv_object_DFS ~ DFS_group, data = TCGA_MRD_score)

pdf("TCGA_DFS_by_MRD_risk.pdf",width=7,height=7)
ggsurvplot(TCGA_surv_fit_DFS, 
           data = TCGA_MRD_score,
           pval = TRUE, 
           conf.int = FALSE,
           risk.table = TRUE,
           surv.median.line = "hv",
           legend.labs = levels(TCGA_MRD_score$DFS_group), 
           palette=c("#d6604d","#4393c3"),
           ggtheme = theme_classic())
dev.off()
