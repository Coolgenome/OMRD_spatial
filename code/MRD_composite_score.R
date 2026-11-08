## =============================================================================
##  MRD composite score analytical pipeline
##
##  Part 1  Discovery cohort
##  Part 2  TCGA-OV
##  Part 3  External cohorts

##  MRD composite score = z(z(Tumor_sig) + z(CAF_sig) − z(TLS_sig))
## =============================================================================

## ---- 0. Configuration --------------------------------------------------------
ROOT     <- "../MRD_composite_score"
SIG_RDS  <- file.path(ROOT, "composite_signature_list.rds")   # Tumor_sig, CAF_sig, TLS_sig
OUT      <- file.path(ROOT, "pipeline_output")

## Discovery cohort
DISC_SCORES     <- file.path(ROOT, "study_cohort/study_cohort_pseudobulk_signature.rds")
DISC_CLIN_COLS  <- c(id = "patient_ID", mrd = "SLLoutcome", hrd = "HRD_Status",
                     residual = "TRSresidual", nact_cycles = "NeoadjuNumber")

## TCGA
TCGA_DIR   <- file.path(ROOT, "TCGA")
TCGA_HRD   <- file.path(TCGA_DIR, "HRD_status.csv")
TCGA_age_meta <- file.path(TCGA_DIR, "patient_age_meta.csv") # age metadata was from TCGA pan cancer study

## External cohorts
MIN_SAMPLES <- 10; MIN_GENE_FRAC <- 0.5; MIN_EVENTS <- 0

## Common GSVA settings
GSVA_ARGS  <- list(kcdf = "Gaussian", tau = 1, maxDiff = TRUE, absRanking = FALSE, minSize = 1, maxSize = Inf)
SSGSEA_ARGS <- list(alpha = 0.25, normalize = TRUE, minSize = 1, maxSize = Inf)
COL <- c(low = "#2a78d6", high = "#eb6834", mid = "#8a8980")

## ---- 1. Packages ---------------------------------------------------------------
bioc <- c("GSVA", "curatedOvarianData", "Biobase")
cran <- c("survival", "survminer", "logistf", "metafor", "ggplot2", "dplyr", "tidyr", "pROC", "patchwork")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE)
for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({
  library(GSVA); library(curatedOvarianData); library(Biobase); library(survival); library(survminer)
  library(logistf); library(metafor); library(ggplot2); library(dplyr); library(tidyr); library(pROC); library(patchwork)
})
for (d in c("1_discovery", "2_TCGA", "3_external")) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

## ---- 2. Shared helpers -----------------------------------------------------------
sigs <- readRDS(SIG_RDS)[c("Tumor_sig", "CAF_sig", "TLS_sig")]
zs <- function(v) as.numeric(scale(v))
fmt_p <- function(p) ifelse(p < 2.2e-16, "p < 2.2e-16", sprintf("p = %.3f", p))

clean_matrix <- function(m) {
  m <- m[rowSums(is.na(m)) == 0, , drop = FALSE]
  m[apply(m, 1, sd) > 0, , drop = FALSE]
}
score_gsva <- function(m) {
  m <- clean_matrix(m)
  gs <- gsva(do.call(gsvaParam, c(list(m, lapply(sigs, intersect, rownames(m))), GSVA_ARGS)), verbose = FALSE)
  as.data.frame(t(gs[names(sigs), , drop = FALSE]))
}
score_ssgsea <- function(m) {
  m <- clean_matrix(m)
  gs <- gsva(do.call(ssgseaParam, c(list(m, lapply(sigs, intersect, rownames(m))), SSGSEA_ARGS)), verbose = FALSE)
  as.data.frame(t(gs[names(sigs), , drop = FALSE]))
}
## composite score calculation
add_composite <- function(df, cohort = NULL) {
  grp <- if (is.null(cohort)) rep(1, nrow(df)) else df[[cohort]]
  f <- function(i) zs(zs(df$Tumor_sig[i]) + zs(df$CAF_sig[i]) - zs(df$TLS_sig[i]))
  df$MRD_composite <- NA_real_
  for (g in unique(grp)) { i <- which(grp == g); df$MRD_composite[i] <- f(i) }
  df
}
## within-cohort quantile grouping
quartile_group <- function(x, cohort = NULL) {
  grp <- if (is.null(cohort)) rep(1, length(x)) else cohort
  out <- rep(NA_character_, length(x))
  for (g in unique(grp)) {
    i <- which(grp == g); q <- quantile(x[i], c(.25, .75), na.rm = TRUE)
    out[i] <- ifelse(x[i] <= q[1], "Bottom 25%", ifelse(x[i] >= q[2], "Top 25%", "Middle"))
  }
  factor(out, levels = c("Bottom 25%", "Middle", "Top 25%"))
}
## Cox summary row
cox_row <- function(fit, term) {
  s <- summary(fit); ci <- s$conf.int[term, ]
  data.frame(term = term, HR = ci["exp(coef)"], lower = ci["lower .95"], upper = ci["upper .95"],
             p = s$coefficients[term, "Pr(>|z|)"], n = s$n, events = s$nevent, row.names = NULL)
}
## KM: top vs bottom quartile (Cox stratified by cohort when several cohorts)
km_quartile <- function(df, time, event, title, cohort = NULL, xmax = 120) {
  d <- df[!is.na(df[[time]]) & !is.na(df[[event]]) & df[[time]] > 0, ]
  d$qgrp <- quartile_group(d$MRD_composite, if (is.null(cohort)) NULL else d[[cohort]])
  d <- droplevels(d[d$qgrp != "Middle", ]); d$time <- d[[time]]; d$event <- d[[event]]
  f <- if (is.null(cohort)) Surv(time, event) ~ qgrp else as.formula(paste0("Surv(time, event) ~ qgrp + strata(", cohort, ")"))
  cr <- cox_row(coxph(f, data = d), "qgrpTop 25%")
  lr <- survdiff(Surv(time, event) ~ qgrp, data = d); plr <- 1 - pchisq(lr$chisq, 1)
  fit <- survfit(Surv(time, event) ~ qgrp, data = d)
  med <- summary(fit)$table[, c("median","0.95LCL","0.95UCL")]
  lab <- sprintf("HR %.2f (%.2f–%.2f), %s\nlog-rank %s\nMedian %.1f vs %.1f months",
                 cr$HR, cr$lower, cr$upper, fmt_p(cr$p), fmt_p(plr), med[2,1], med[1,1])
  g <- ggsurvplot(fit, data = d, palette = unname(COL[c("low", "high")]), conf.int = TRUE, conf.int.alpha = .12,
                  censor.shape = "|", censor.size = 2.5, xlim = c(0, xmax), break.time.by = ifelse(xmax > 60, 20, 12),
                  legend.title = "MRD composite", legend.labs = paste0(levels(d$qgrp), " (n=", table(d$qgrp), ")"),
                  xlab = "Months", ylab = "Survival probability", title = title, surv.median.line = "hv",
                  risk.table = TRUE, risk.table.height = .22, risk.table.y.text = FALSE, fontsize = 3.2,
                  tables.theme = theme_cleantable(), ggtheme = theme_classic(base_size = 10))
  g$plot <- g$plot + annotate("text", x = xmax, y = 1, label = lab, hjust = 1, vjust = 1, size = 3.1, colour = "grey30") +
    theme(legend.position = c(.25, .15), legend.background = element_blank(), plot.title = element_text(face = "bold"))
  list(plot = g, summary = cbind(endpoint = title, cr, p_logrank = plr, 
                                 median_top = med[2,1], median_top_LCL = med[2,2], median_top_UCL = med[2,3],
                                 median_bottom = med[1,1], median_bottom_LCL = med[1,2], median_bottom_UCL = med[1,3]))
}
## generic forest plot from data frame (label, HR, lower, upper, p)
forest_plot <- function(df, title, xlab = "Hazard ratio (95% CI)") {
  df$label <- factor(df$label, levels = rev(unique(df$label)))
  df$txt <- sprintf("%.2f (%.2f–%.2f)  %s", df$HR, df$lower, df$upper, fmt_p(df$p))
  ggplot(df, aes(HR, label)) + geom_vline(xintercept = 1, colour = "grey70") +
    geom_errorbar(aes(xmin = lower, xmax = upper), width = 0, colour = "grey30", orientation = "y") +
    geom_point(aes(colour = p < 0.05), shape = 15, size = 2.6) +
    geom_text(aes(x = max(upper) * 1.35, label = txt), hjust = 0, size = 3) +
    scale_colour_manual(values = c(`TRUE` = COL[["high"]], `FALSE` = "grey55"), guide = "none") +
    scale_x_log10(expand = expansion(mult = c(.05, 1.1)), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) + labs(x = xlab, y = NULL, title = title) +
    theme(plot.title = element_text(face = "bold"), axis.ticks.y = element_blank(), axis.line.y = element_blank())
}
save_plot <- function(p, file, w, h) {
  ggsave(paste0(file, ".pdf"), p, width = w, height = h); ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 300)
}
save_km_pair <- function(a, b, file) {
  comb <- arrange_ggsurvplots(list(a$plot, b$plot), print = FALSE, ncol = 2, nrow = 1)
  ggsave(paste0(file, ".pdf"), comb, width = 13, height = 6.5); ggsave(paste0(file, ".png"), comb, width = 13, height = 6.5, dpi = 300)
}

## =============================================================================
## PART 1 — Discovery cohort
## =============================================================================
O1 <- file.path(OUT, "1_discovery")
disc <- readRDS(DISC_SCORES)
disc <- add_composite(disc)
disc$MRD_label <- factor(ifelse(disc$mrd == 1, "MRD+", "MRD−"), levels = c("MRD−", "MRD+"))

## ROC curve and Firth bias-reduced logistic regression for MRD status
mv <- data.frame(MRD = disc$mrd, MRD_composite = disc$MRD_composite,
                 HRD = factor(disc$hrd, levels = c("nonHRD", "HRD")),
                 Residual = factor(disc$residual),
                 NACT_cycles = disc$nact_cycles)

roc_comp <- roc(mv$MRD, mv$MRD_composite, levels = c(0, 1), direction = "<", quiet = TRUE)
n <- length(roc_comp$cases) + length(roc_comp$controls)
set.seed(42)
ci_auc   <- ci.auc(roc_comp, method = "bootstrap", boot.n = 2000)      # bootstrap 95% CI

p <- ggroc(roc_comp, legacy.axes = TRUE, colour = "#d62728", linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  annotate("text", x = 0.97, y = 0.06, hjust = 1, size = 3.6,
           label = sprintf("AUC %.2f (95%% CI %.2f–%.2f)", auc(roc_comp), ci_auc[1], ci_auc[3])) +
  coord_equal() + scale_x_continuous(breaks = seq(0, 1, .2)) + scale_y_continuous(breaks = seq(0, 1, .2)) +
  labs(x = "1 − Specificity", y = "Sensitivity",
       title = sprintf("MRD composite score — discovery cohort (n = %d)", n)) +
  theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(O1,"ROC_MRD_composite_discovery.pdf"), p, width = 4.5, height = 4.6)


mv <- mv[complete.cases(mv), ]
firth <- logistf(MRD ~ MRD_composite + HRD + Residual + NACT_cycles, data = mv)
ft <- data.frame(label = names(coef(firth))[-1], HR = exp(coef(firth))[-1],
                 lower = exp(firth$ci.lower)[-1], upper = exp(firth$ci.upper)[-1], p = firth$prob[-1])
ft$label <- recode(ft$label, MRD_composite = "MRD composite (per 1 SD)", 
                   HRDHRD = "HRD vs non-HRD", 
                   NACT_cycles = "NACT cycles (per cycle)")
ft$label <- sub("^Residual(.*)$", "Residual disease (TRS \\1 vs 0)", ft$label)
write.csv(ft, file.path(O1, "Firth_logistic_MRD.csv"), row.names = FALSE)
save_plot(forest_plot(ft, sprintf("Firth logistic regression for MRD status (n = %d)", nrow(mv)), "Odds ratio (95% profile CI)"),
          file.path(O1, "Firth_logistic_MRD_forest"), 7, 2.8)


## survival analysis
disc$MRD_composite_binary <- NA
disc$MRD_composite_binary[disc$MRD_composite >= median(disc$MRD_composite)] <- "high"
disc$MRD_composite_binary[disc$MRD_composite < median(disc$MRD_composite)] <- "low"
surv_object <- Surv(time = disc$OS, event = disc$OSCensor)
surv_fit <- survfit(surv_object ~ MRD_composite_binary, data = disc)

pdf(file.path(O1, "OS_by_MRD_composite.pdf"), 6, 5)
ggsurvplot(surv_fit, data = disc,
           pval = TRUE, 
           surv.median.line = "hv",
           risk.table = TRUE,
           legend.labs = levels(disc$MRD_composite_binary), 
           palette=c("#eb6834","#2a78d6"),
           ggtheme = theme_classic())
dev.off()

surv_object_pfs <- Surv(time = disc$PFS, event = disc$PFSCensor)
surv_fit_pfs <- survfit(surv_object_pfs ~ MRD_composite_binary, data = disc)

pdf(file.path(O1, "PFS_by_MRD_composite.pdf"), 6, 5)
ggsurvplot(surv_fit_pfs, data = disc,
           pval = TRUE, 
           #conf.int = TRUE,
           surv.median.line = "hv",
           risk.table = TRUE,
           legend.labs = levels(disc$MRD_composite_binary), 
           palette=c("#eb6834","#2a78d6"),
           ggtheme = theme_classic())
dev.off()


## =============================================================================
## PART 2 — TCGA-OV
## =============================================================================
# Data cleaning, metadata, MRD compisite score calculation
O2 <- file.path(OUT, "2_TCGA")
ex <- read.delim(file.path(TCGA_DIR, "data_mrna_agilent_microarray.txt"), check.names = FALSE)
ex <- ex[!is.na(ex$Hugo_Symbol) & ex$Hugo_Symbol != "" & !duplicated(ex$Hugo_Symbol), ]
m <- as.matrix(ex[, -(1:2)]); rownames(m) <- ex$Hugo_Symbol
tc <- score_gsva(m); tc$SAMPLE_ID <- rownames(tc); tc$PATIENT_ID <- substr(tc$SAMPLE_ID, 1, 12)

rd <- function(f) read.delim(file.path(TCGA_DIR, f), comment.char = "#", check.names = FALSE)
cs <- rd("data_clinical_sample.txt"); cp <- rd("data_clinical_patient.txt")
age_meta <- read.csv(TCGA_age_meta)
hrd <- read.csv(TCGA_HRD)

tc <- tc |>
  left_join(cs[, c("SAMPLE_ID", "TUMOR_STAGE_2009", "GRADE", "TUMOR_RESIDUAL_DISEASE")], by = "SAMPLE_ID") |>
  left_join(cp[, c("PATIENT_ID", "OS_STATUS", "OS_MONTHS", "DFS_STATUS", "DFS_MONTHS")], by = "PATIENT_ID") |>
  left_join(age_meta, by = "PATIENT_ID") |>
  mutate(Sample = substr(SAMPLE_ID, 9, 12)) |> left_join(hrd, by = "Sample")

tc <- add_composite(tc)
tc <- tc |> mutate(
  os_time = OS_MONTHS, os_event = as.integer(grepl("^1", OS_STATUS)),
  pfs_time = DFS_MONTHS, pfs_event = as.integer(grepl("^1", DFS_STATUS)),
  stage = case_when(grepl("^IV", TUMOR_STAGE_2009) ~ "IV",
                    grepl("^III", TUMOR_STAGE_2009) ~ "III", 
                    grepl("^II", TUMOR_STAGE_2009) ~ "II"),
  stage = factor(stage, levels = c("III", "II", "IV")),
  gross_residual = factor(ifelse(TUMOR_RESIDUAL_DISEASE == "No Macroscopic disease", "No gross residual", "Gross residual"), levels = c("No gross residual", "Gross residual")),
  HRD = factor(HRD_status, levels = c("HR-proficient", "HR-deficient")))
write.csv(tc, file.path(O2, "TCGA_scores_clinical.csv"), row.names = FALSE)


## clinical association
assoc_plot <- function(var, title) {
  d <- tc[!is.na(tc[[var]]), ]
  test <- if (nlevels(droplevels(d[[var]])) > 2) kruskal.test(d$MRD_composite ~ d[[var]]) else wilcox.test(d$MRD_composite ~ d[[var]])
  ggplot(d, aes(.data[[var]], MRD_composite)) + geom_boxplot(outlier.shape = NA, width = .55, colour = "grey55") +
    geom_jitter(width = .15, size = .8, alpha = .45, colour = COL[["low"]]) +
    labs(x = NULL, y = "MRD composite (z)", title = title, subtitle = paste(test$method, fmt_p(test$p.value))) +
    theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 8))
}
pa <- assoc_plot("stage", "FIGO stage") | assoc_plot("gross_residual", "Gross residual disease")
save_plot(pa, file.path(O2, "MRD_composite_by_stage_residual"), 10, 6)


## survival analysis
k_os <- km_quartile(tc, "os_time", "os_event", "TCGA — overall survival", xmax = 120)
k_dfs <- km_quartile(tc, "pfs_time", "pfs_event", "TCGA — progression-free survival", xmax = 60)
save_km_pair(k_os, k_dfs, file.path(O2, "KM_top_vs_bottom_quartile"))

### os - HRD
d <- tc[!is.na(tc[["os_time"]]) & !is.na(tc[["os_event"]]) & tc[["os_time"]] > 0 & !is.na(tc[["HRD"]]) , ]
d$qgrp <- quartile_group(d$MRD_composite); d <- droplevels(d[d$qgrp != "Middle", ])
d$qgrp_hrd <- paste0(d$qgrp, "_", d$HRD)

surv_object <- Surv(d$os_time, d$os_event)
surv_fit <- survfit(surv_object ~ qgrp_hrd, data = d)
p1 <- ggsurvplot(surv_fit, data = d, pval = TRUE, conf.int = FALSE, surv.median.line = "hv", 
           risk.table = TRUE, xlim = c(0, 120), break.time.by = 20,
           legend.labs = levels(d$qgrp_hrd), palette=c("#9ecae1","#4393c3","#fcbba1","#d6604d"),
           ggtheme = theme_classic())

### dfs - HRD ###
d <- tc[!is.na(tc[["pfs_time"]]) & !is.na(tc[["pfs_event"]]) & tc[["pfs_time"]] > 0 & !is.na(tc[["HRD"]]) , ]
d$qgrp <- quartile_group(d$MRD_composite); d <- droplevels(d[d$qgrp != "Middle", ])
d$qgrp_hrd <- paste0(d$qgrp, "_", d$HRD)

surv_object <- Surv(d$pfs_time, d$pfs_event)
surv_fit <- survfit(surv_object ~ qgrp_hrd, data = d)
p2 <- ggsurvplot(surv_fit, data = d, pval = TRUE, conf.int = FALSE, surv.median.line = "hv",
                 risk.table = TRUE,  xlim = c(0, 60), break.time.by = 12,
                 legend.labs = levels(d$qgrp_hrd), palette=c("#9ecae1","#4393c3","#fcbba1","#d6604d"),
                 ggtheme = theme_classic())

comb <- arrange_ggsurvplots(list(p1, p2), print = FALSE, ncol = 2, nrow = 1)
ggsave(file.path(O2, "KM_MRD_comps_HRD.pdf"), comb, width = 15, height = 6)


## multivariate analysis
tc$qgrp <- quartile_group(tc$MRD_composite); tc <- droplevels(tc[tc$qgrp != "Middle", ])

fit_os <- coxph(Surv(os_time, os_event) ~ qgrp + age + stage + HRD, data = tc)
s <- summary(fit_os)
fit_os_model <- data.frame(endpoint = "OS", label = rownames(s$conf.int), HR = s$conf.int[, 1], lower = s$conf.int[, 3],
                           upper = s$conf.int[, 4], p = s$coefficients[, 5], n = s$n, row.names = NULL)
p1 <- forest_plot(fit_os_model, "TCGA - OS")

fit_dfs <- coxph(Surv(pfs_time, pfs_event) ~ qgrp + age + stage + HRD, data = tc)
s <- summary(fit_dfs)
fit_dfs_model <- data.frame(endpoint = "OS", label = rownames(s$conf.int), HR = s$conf.int[, 1], lower = s$conf.int[, 3],
                           upper = s$conf.int[, 4], p = s$coefficients[, 5], n = s$n, row.names = NULL)
p2 <- forest_plot(fit_dfs_model, "TCGA - DFS")

save_plot(p1 | p2, file.path(O2, "multivariable_model_forest"), 13, 3.6)


## =============================================================================
## PART 3 — External cohorts (curatedOvarianData, HGSOC, TCGA excluded)
## =============================================================================
O3 <- file.path(OUT, "3_external")
nms <- grep("_eset$", data(package = "curatedOvarianData")$results[, "Item"], value = TRUE)
nms <- nms[!grepl("mirna|^TCGA", nms, ignore.case = TRUE)]
ext <- list()
for (nm in nms) {
  e <- new.env(); data(list = nm, package = "curatedOvarianData", envir = e); es <- get(nm, envir = e); p <- pData(es)
  chr <- function(v) if (is.null(p[[v]])) rep(NA_character_, nrow(p)) else as.character(p[[v]])
  surv_ok <- (!is.na(p$days_to_death) & !is.na(p$vital_status)) | (!is.na(p$days_to_tumor_recurrence) & !is.na(p$recurrence_status))
  keep <- chr("sample_type") %in% "tumor" & chr("histological_type") %in% "ser" & chr("summarygrade") %in% "high" & surv_ok
  if (sum(keep) < MIN_SAMPLES) next
  es <- es[, keep]; p <- pData(es); m <- clean_matrix(exprs(es))
  if (any(sapply(sigs, function(g) mean(g %in% rownames(m))) < MIN_GENE_FRAC)) next
  s <- score_gsva(m)
  s$cohort <- sub("_eset$", "", nm); s$sample_id <- rownames(s)
  s$os_time <- p$days_to_death / 30.44; s$os_event <- as.integer(chr("vital_status") == "deceased")
  s$pfs_time <- p$days_to_tumor_recurrence / 30.44; s$pfs_event <- as.integer(chr("recurrence_status") == "recurrence")
  s$age10 <- suppressWarnings(as.numeric(p$age_at_initial_pathologic_diagnosis)) / 10
  ts <- suppressWarnings(as.numeric(chr("tumorstage")))
  s$stage3 <- ifelse(ts %in% 1:2, "I-II", ifelse(ts %in% 4, "IV", ifelse(ts %in% 3, "III", NA)))
  ext[[nm]] <- add_composite(s); message(nm, ": n = ", nrow(s))
}
ext <- do.call(rbind, ext); rownames(ext) <- NULL
ext$stage3 <- relevel(factor(ext$stage3), ref = "III")
write.csv(ext, file.path(O3, "external_scores.csv"), row.names = FALSE)

## Survival analysis
k_os <- km_quartile(ext, "os_time", "os_event", "External cohorts — overall survival", cohort = "cohort", xmax = 120)
k_pfs <- km_quartile(ext, "pfs_time", "pfs_event", "External cohorts — progression-free survival", cohort = "cohort", xmax = 60)
save_km_pair(k_os, k_pfs, file.path(O3, "KM_top_vs_bottom_quartile"))
write.csv(rbind(k_os$summary, k_pfs$summary), file.path(O3, "KM_quartile_summary.csv"), row.names = FALSE)

## multivariate Cox regression
mvx <- list()
for (ep in names(EP)) {
  t <- EP[[ep]][1]; e <- EP[[ep]][2]
  d0 <- ext[!is.na(ext[[t]]) & !is.na(ext[[e]]) & ext[[t]] > 0, ]
  d0$qgrp <- quartile_group(d0$MRD_composite, d0$cohort)
  d0 <- droplevels(d0[d0$qgrp != "Middle", ])
  for (cov in list(c("stage3"), c("stage3", "age10"))) {
    d <- d0[complete.cases(d0[, c("qgrp", cov)]), ]
    fit <- coxph(as.formula(paste0("Surv(", t, ",", e, ") ~ qgrp + ", paste(cov, collapse = " + "),
                                   " + strata(cohort)")), data = d)
    s <- summary(fit)
    mvx[[length(mvx) + 1]] <- data.frame(endpoint = ep, model = paste(c("MRD quartile", cov), collapse = " + "),
                                         label = rownames(s$conf.int), HR = s$conf.int[, 1], lower = s$conf.int[, 3],
                                         upper = s$conf.int[, 4], p = s$coefficients[, 5], n = s$n, events = s$nevent,
                                         cohorts = length(unique(d$cohort)), row.names = NULL)
  }
}
mvx <- do.call(rbind, mvx)
mvx$label <- dplyr::recode(mvx$label, "qgrpTop 25%" = "MRD composite: top vs bottom 25%",
                           "stage3I-II" = "Stage I–II vs III", "stage3IV" = "Stage IV vs III", age10 = "Age (per 10 years)")
write.csv(mvx, file.path(O3, "multivariable_stratified_quartile.csv"), row.names = FALSE)

pm <- lapply(c("OS", "PFS"), function(ep) {
  d <- mvx[mvx$endpoint == ep & mvx$model == "MRD quartile + stage3", ]
  forest_plot(d, sprintf("External %s — MRD top vs bottom 25%% + stage (%d cohorts, n=%d)", ep, d$cohorts[1], d$n[1]))
})
save_plot(pm[[1]] | pm[[2]], file.path(O3, "multivariable_quartile_stage_forest"), 13, 2.8)

