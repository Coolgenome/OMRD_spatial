### Figure 4 ###
# load essential libraries
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(reshape2)

# The spatial network for each clincial group was done using CellTrek #
# The basic functions for the analysis are shown below
library(CellTrek)
celltrek_DT <- CellTrek::scoloc(data_obj, col_cell='cell_type', use_method='DT')
celltrek_DT_mst_cons <- celltrek_pos_pre_DT$mst_cons
cell_class <- as.data.frame(table(data_obj$cell_type))
colnames(cell_class) <- c("id","freq")
CellTrek::scoloc_vis(celltrek_DT_mst_cons, meta_data=cell_class)

# Quantification of minimum spatial distance from the tumor-enriched niche to TME niches
euclidean_distance <- function(x1, y1, x2, y2) {
    return(sqrt((x1 - x2)^2 + (y1 - y2)^2))
}
      
calculate_min_distances <- function(position) {
    min_distances <- list()

    for (i in 1:nrow(position)) {
        spot_name <- position$bar[i]
        spot_row <- position$row[i]
        spot_col <- position$col[i]

        cluster_min_dist <- setNames(rep(Inf, length(unique(position$anno))), unique(position$anno))
        for (cluster in unique(position$anno)) {
        cluster_spots <- position[position$anno == cluster, ]
        distances <- apply(cluster_spots, 1, function(row) {
            euclidean_distance(spot_row, spot_col, as.numeric(row['row']), as.numeric(row['col']))
        })

        cluster_min_dist[cluster] <- min(distances)
        }
        min_distances[[spot_name]] <- cluster_min_dist
    }

    min_distances_df <- do.call(rbind, min_distances)
    rownames(min_distances_df) <- names(min_distances)

    return(min_distances_df)
}

# need to prepare a data.frame with spot barcode, annotations, sample_ID and spatial coordinates, then apply the above function for min. dist. calculation
# Here we directly provide the results from the whole cohort
Tumor_TME_min_dist <- readRDS("../data/Tumor_TME_min_dist.rds")

pdf("Tumor_CAF_min_dist.pdf",width=4.5,height=4)
ggplot(Tumor_TME_min_dist,
        aes(MRD_status_Timepoint, CAF_FAP))+
    geom_violin(scale="width", aes(fill=MRD_status_Timepoint, color=MRD_status_Timepoint))+
    geom_boxplot(outlier.alpha=0.1, outlier.size=0.1, width=0.15, fill="#f0f0f0")+
    ggtitle("Min dist of tumor to CAF_FAP")+
    theme_classic()+
    theme(axis.ticks.length = unit(0.1,'cm'))+
    theme(axis.text.x = element_text(angle=60,hjust = 1))+
    guides(fill=guide_legend(title = "group"))+
    scale_color_manual(values = c("#fddf90","#f46d43","#a50026","#e1f3f8","#74add1"))+
    scale_fill_manual(values = c("#fddf90","#f46d43","#a50026","#e1f3f8","#74add1"))
dev.off()
# similar for plotting the min distance of tumor to other TME cell types

# Quantification of spatial gradient of gene expression in T/B-cell-enriched niches surrounding tumor
# We calculated the expression of T/B-cell-enriched niches surrounding each tumor-enriched niche across five concentric layers.
# Here we only analyzed surgical samples with relatively large tissue area, allowing the expanding of neighborhood quantification to 5 layers of spots.
# The expression presented was based on sample-level average
Tumor_neighboring_TB_exp <- readRDS("../data/Tumor_neighboring_TB_exp.rds")

pdf("Tumor_neighboring_TB_PDCD1.pdf",width=8,height=5)
ggplot(Tumor_neighboring_TB_exp, 
       aes(x = Layer, y = PDCD1_to_CD3D_mean, group = MRD_status_Timepoint, 
           color = MRD_status_Timepoint, fill = MRD_status_Timepoint)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = PDCD1_to_CD3D_mean-PDCD1_to_CD3D_sem, 
                    ymax = PDCD1_to_CD3D_mean+PDCD1_to_CD3D_sem), 
                alpha = 0.2, color = NA) +
    labs(x = "Layer surrounding tumor-enriched niches", 
         y = "Expression level (mean ± sem)",
         title = "PDCD1 exp. / (CD3D exp. + 1)",
        color = "MRD Status @ Timepoint", fill = "MRD Status @ Timepoint") +
    scale_color_manual(values=c("Positive_Debulking"="#f46d43","Positive_SLL"="#a50026","Negative_Debulking"="#74add1"))+
    scale_fill_manual(values=c("Positive_Debulking"="#f46d43","Positive_SLL"="#a50026","Negative_Debulking"="#74add1"))+
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),text = element_text(size = 12))
dev.off()
# similar for plotting other genes


# Cell communication analysis
# We first compared the relative contribution of pathways in MRD+ SLL samples to MRD+ IDS samples
communication_SLL2IDS <- readRDS("../data/communication_SLL2IDS.rds")
gene_highlight <- c("PERIOSTIN","THY1","ApoE","CLDN","FGF","GAP")

pdf("Communication_MRD+_SLL_IDS.pdf",width=7,height=5)
ggplot(communication_SLL2IDS, 
       aes(x = posSLL_contribution.scaled, y = posIDS_contribution.scaled, 
           color = padj_inv, size = abs_diff_scaled, label=name))+
    geom_point()+
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey")+
    scale_color_viridis_c(option = "plasma", direction = 1, end = 0.9)+
    xlab("Scaled contribution in MRD+ SLL")+
    ylab("Scaled contribution in MRD+ IDS")+
    ggtitle("Overall pathway contribution in MRD+ cases")+
    geom_text_repel(data = subset(communication_SLL2IDS, name %in% gene_highlight),
                color = "black", size = 3, point.padding = 0.3, box.padding = 0.7, 
                min.segment.length = 0, segment.size = 0.3, max.overlaps = 500)+
    theme_classic()
dev.off()

# Then we specifically focus on the periostin pathway, with senders from CAF_FAP niche
Periostin_commun_prob <- readRDS("../data/Periostin_commun_prob.rds")

pdf("Periostin_commun_prob_CAF.pdf",width=8,height=6)
pheatmap::pheatmap(Periostin_commun_prob,
             cluster_rows = T,cluster_cols = F,
             show_row_names = T, show_column_names = T,
             color = viridis::magma(100),
             cellwidth = 35, cellheight = 35, border_color = "white",
             angle_col = "45", fontsize_row = 15, fontsize_col = 15,
            )
dev.off()

# Expression of periostin receptors and integrin-related signatures in the tumor compartment
# Here due to the size limit, we only use the demo data to show the analysis workflow
# The process of setting up the overall Seurat object is the same as described in Figure 1

# Note that in a few research SLL samples of patients with clinical diagnosis of negative surgical MRD status, we also identified few tumor cells, 
# despite all the diagnostic materials evaluated by clinical pathologists were negative for tumors. Therefore, after careful discussions with clinicians
# and pathologists, we think these incidential findings from research samples only will not change the patient's clinical diagnosis.
# Here we only analyze clinical groups with a good number of tumor cells.

Tumor_enriched_obj <- subset(OMRD_demo, spatial_niche=="Tumor_enriched" & MRD_status_Timepoint!="Negative_SLL")
Tumor_enriched_obj <- NormalizeData(Tumor_enriched_obj, scale.factor = 10000, normalization.method = 'LogNormalize')
Tumor_enriched_obj <- FindVariableFeatures(Tumor_enriched_obj, nfeatures = 3000)
Tumor_enriched_obj <- ScaleData(Tumor_enriched_obj, features=rownames(Tumor_enriched_obj))

# For plotting integrin gene expression
pdf("Tumor_ITGAV.pdf",width=5,height=4.5)
VlnPlot(Tumor_enriched_obj, features=c("ITGAV"), group.by="MRD_status_Timepoint", pt.size=0)+
    ggtitle("ITGAV")+
    scale_fill_manual(values=c("#feb24c","#fc4e2a","#bd0026","#74a9cf","#0570b0"))+
    stat_summary(fun = "median", geom='point', size = 3, colour = "black")
dev.off()

# calculate integrin-related signatures
library(GSVA)
integrin_pathway <- c("SOS1","BCR","CAPNS1","RAP1A","ZYX","MAPK3","ACTA1","ACTN1","ACTN2","ACTN3","CSK","SHC1","HRAS","PPP1R12B","BCAR1","CAV1","CAPN1","RHOA","FYN","GRB2",
                       "ITGB1","JUN","MAPK1","MAPK8","MAP2K1","RAF1","CRKL","RAPGEF1","ROCK1","TLN1","VCL","TNS1","MAP2K2","CAPNS2")
  
rac1_gtpase_cycle <- c("ALS2","ARHGAP33","BAIAP2L1","FARP2","ARHGAP44","NOX1","PLEKHG6","NISCH","WAS","RALBP1","DEF6","VRK2","FAM13B","ARHGAP31","DEPDC1B","TRIO","PREX2",
                        "ARAP2","VAMP3","ARHGEF5","CYBA","CYFIP2","NCKAP1","PKN2","NGEF","CDC42","ARHGAP10","TFRC","FERMT2","NOX3","PLD1","RAB7A","ARHGAP15","MCAM","PAK3",
                        "OPHN1","DOCK9","DOCK3","GMIP","ARHGAP4","PLEKHG2","SNAP23","SYDE2","MYO9B","SH3BP1","NCF4","SOS2","ARHGAP5","PAK5","JAG1","MCF2","EMD","ARHGEF7",
                        "PARD6A","ARHGEF10","ARHGEF18","SLC1A5","PIK3R2","CAV1","CHN2","WASL","YKT6","DOCK8","ARHGAP21","GIT1","ARHGDIB","WASF1","ERBIN","RASGRF2",
                        "ECT2","SOS1","WIPF1","DOCK7","NCF2","PIK3R3","GNA13","PLEKHG1","ARAP3","TMPO","PIK3CA","WIPF3","CIT","PKN1","ARHGAP9","NCKAP1L","PREX1","MCF2L",
                        "KTN1","PLEKHG3","CDC42EP1","DOCK4","CHN1","ARHGAP22","PLD2","ARHGEF6","DOCK6","PAK4","ARHGEF11","WASF3","SWAP70","VAV3","DOCK2","ARHGAP32",
                        "TAOK3","DOCK10","ARHGEF4","RAC1","ABI1","ARHGEF39","ARHGAP20","PAK6","ARHGAP29","ABI2","ARHGAP24","FAM13A","AMIGO2","GIT2","ESYT1","DIAPH3",
                        "IQGAP1","ARHGAP17","ARHGDIA","VAV1","EPHA2","ARHGEF19","ABL2","CDC42BPA","LBR","PIK3R1","IQGAP2","ARHGAP26","TIAM2","DOCK11","DOCK5","ARHGAP39",
                        "PAK1","LAMTOR1","MPP7","ITGB1","DOCK1","FARP1","FGD5","TIAM1","WASF2","NCF1","ARHGAP27","ABR","ARHGAP35","KALRN","VAV2","RACGAP1","ARHGAP25",
                        "TAGAP","DLC1","CYBB","ARHGAP12","ARHGAP42","GARRE1","WIPF2","VANGL1","LEMD3","ARHGAP1","BAIAP2","CDC42EP4","PAK2","ARHGAP45","SPATA13",
                        "IQGAP3","FMNL1","ARHGAP30","ARAP1","BCR","NHS","NOXA1","PLEKHG4","SRGAP3","NOXO1","SRGAP1","ARHGEF15","ARHGEF25","BRK1","SRGAP2","CYFIP1",
                        "ARHGAP23")

integrin_signature_list <- list("integrin_pathway"=integrin_pathway, "rac1_gtpase_cycle"=rac1_gtpase_cycle)

Tumor_exp <- Tumor_enriched_obj@assays$RNA$data
integrin_sig_score <- gsva(Tumor_exp, integrin_signature_list, method="ssgsea")
integrin_sig_score <- as.data.frame(t(integrin_sig_score))
Tumor_enriched_obj <- AddMetaData(Tumor_enriched_obj, integrin_sig_score)

pdf("Tumor_integrin_pathway.pdf",width=5,height=4.5)
VlnPlot(Tumor_enriched_obj, features=c("integrin_pathway"), group.by="MRD_status_Timepoint", pt.size=0)+
    ggtitle("Integrin pathway")+
    scale_fill_manual(values=c("#feb24c","#fc4e2a","#bd0026","#74a9cf","#0570b0"))+
    stat_summary(fun = "median", geom='point', size = 3, colour = "black")
dev.off()
# similar for plotting Rac1 GTPase cycle signature