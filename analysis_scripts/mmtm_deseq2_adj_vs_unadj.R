##############################################################
# MMTM metatranscriptome: adjusted vs unadjusted models
#
# Runs each comparison two ways and reports both:
#
#   unadjusted  ~ Timepoint + Cervix.Vagina        (cervix vs vagina)
#               ~ Cervix.Vagina + Timepoint        (timepoint 1 vs 2)
#   adjusted    ~ Ext.Participant.ID + ... as above
#
# The adjusted models include participant as a blocking factor,
# which accounts for the correlation between samples collected
# from the same woman.
#
# Preprocessing matches the original analysis exactly: reads
# >= 1e6 per sample, KEGG features with > 50 total reads, and a
# pseudo-count of 1.
#
# Outputs
#   RESULTS_*.csv          per-model results tables
#   COMPARISON_*.csv       per-feature side-by-side, both models
#   TableS_pairing.csv     participants / pairs per comparison
#   TableS_concordance.csv directional agreement + hit counts
##############################################################

library("DESeq2")
library("dplyr")

setwd("/Users/ichaudry/Library/CloudStorage/OneDrive-UniversityofMarylandSchoolofMedicine/research/ravel_lab/MMTM/analysis/01_mt_microbe_analysis/deseq2/responseToReviewer")

kegg_path <- "/Users/ichaudry/Library/CloudStorage/OneDrive-UniversityofMarylandSchoolofMedicine/research/ravel_lab/MMTM/analysis/01_mt_microbe_analysis/virgo2/taxa_filt_mmtm_mt_virgo2_kegg_counts_06122024_junk-genes-removed.csv"
cst_path  <- "/Users/ichaudry/Documents/OneDrive - University of Maryland School of Medicine/research/ravel_lab/MMTM/analysis/01_mt_microbe_analysis/cst_assignments/mmtm_mt_cst_assingments_06122024_renamed.csv"
meta_path <- "/Users/ichaudry/Documents/OneDrive - University of Maryland School of Medicine/research/ravel_lab/MMTM/analysis/mmtm_metadata.csv"

MIN_READS    <- 1e6
MIN_KEGG_SUM <- 50
ALPHA        <- 0.05

##############################################################
# Data preparation (identical to the original pipeline)
##############################################################

prep <- function(target_cst, label) {

  counts <- read.csv(kegg_path, header = TRUE, row.names = 1)
  counts <- counts[, colSums(counts) >= MIN_READS]
  counts <- select(counts, starts_with("MT"))
  colnames(counts) <- gsub("^MT_([A-Za-z0-9]+)_ZYMO$", "\\1", colnames(counts))

  sample_csts <- read.csv(cst_path, sep = ",", row.names = 1, header = TRUE)
  meta <- read.csv(meta_path, sep = ",", row.names = 1)
  meta <- meta[rownames(meta) %in% colnames(counts), , drop = FALSE]
  meta <- merge(sample_csts, meta, by = "row.names")
  rownames(meta) <- meta$Row.names

  counts <- counts[, colnames(counts) %in% rownames(meta), drop = FALSE]
  counts <- counts[rowSums(counts) > MIN_KEGG_SUM, ]

  meta   <- meta[meta$CST %in% target_cst, , drop = FALSE]
  counts <- counts[, colnames(counts) %in% rownames(meta), drop = FALSE]
  meta   <- meta[colnames(counts), , drop = FALSE]
  stopifnot(identical(colnames(counts), rownames(meta)))

  meta$Cervix.Vagina      <- factor(meta$Cervix.Vagina)
  meta$Timepoint          <- factor(meta$Timepoint)
  meta$CST                <- factor(meta$CST)
  meta$Ext.Participant.ID <- droplevels(factor(meta$Ext.Participant.ID))
  meta$Visit <- droplevels(interaction(meta$Ext.Participant.ID, meta$Timepoint,
                                       drop = TRUE, sep = "_"))

  cat("\n===", label, "=== samples:", ncol(counts),
      "participants:", nlevels(meta$Ext.Participant.ID), "\n")

  list(counts = as.matrix(counts) + 1, meta = meta, label = label)
}

##############################################################
# Sample accounting
##############################################################

pairing_row <- function(d, comparison, model) {
  m <- d$meta
  visit_sizes <- table(m$Visit)

  # participants contributing a cervical AND a vaginal sample
  # at the same visit
  n_cv_pairs <- sum(visit_sizes == 2)
  parts_with_pair <- length(unique(
    m$Ext.Participant.ID[m$Visit %in% names(which(visit_sizes == 2))]))

  # participants sampled at both timepoints
  tp_per_part <- tapply(m$Timepoint, m$Ext.Participant.ID,
                        function(x) length(unique(x)))

  data.frame(
    comparison                      = comparison,
    model                           = model,
    n_samples                       = nrow(m),
    n_participants                  = nlevels(m$Ext.Participant.ID),
    n_visits                        = nlevels(m$Visit),
    n_complete_cervix_vagina_pairs  = n_cv_pairs,
    n_participants_with_a_CV_pair   = parts_with_pair,
    n_unpaired_visits               = sum(visit_sizes == 1),
    n_participants_both_timepoints  = sum(tp_per_part == 2),
    n_cervical_samples              = sum(m$Cervix.Vagina == "C"),
    n_vaginal_samples               = sum(m$Cervix.Vagina == "V"),
    n_timepoint1_samples            = sum(m$Timepoint == "1"),
    n_timepoint2_samples            = sum(m$Timepoint == "2")
  )
}

##############################################################
# Fit one model
##############################################################

fit <- function(d, design, contrast, tag) {
  dds <- DESeqDataSetFromMatrix(d$counts, d$meta, design)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = contrast)

  tab <- data.frame(
    feature        = rownames(res),
    baseMean       = res$baseMean,
    log2FoldChange = res$log2FoldChange,
    lfcSE          = res$lfcSE,
    stat           = res$stat,
    pvalue         = res$pvalue,
    padj           = res$padj,
    row.names      = NULL
  )
  tab <- tab[order(tab$padj), ]
  write.csv(tab, paste0("RESULTS_", tag, ".csv"), row.names = FALSE)

  resid_df <- ncol(dds) - ncol(model.matrix(design(dds), colData(dds)))
  n_sig    <- sum(tab$padj < ALPHA, na.rm = TRUE)
  cat(sprintf("  %-42s df=%-4d padj<%.2f = %d\n", tag, resid_df, ALPHA, n_sig))

  list(tab = tab, resid_df = resid_df, n_sig = n_sig)
}

##############################################################
# Compare the two models for one comparison
##############################################################

compare_models <- function(d, comparison, designs, contrast, tag_stub) {

  cat("\n--", comparison, "--\n")
  un  <- fit(d, designs$unadjusted, contrast, paste0(tag_stub, "_unadjusted"))
  adj <- fit(d, designs$adjusted,   contrast, paste0(tag_stub, "_adjusted"))

  m <- merge(un$tab, adj$tab, by = "feature", suffixes = c("_unadj", "_adj"))
  m$same_direction <- sign(m$log2FoldChange_unadj) == sign(m$log2FoldChange_adj)
  m$sig_unadj <- !is.na(m$padj_unadj) & m$padj_unadj < ALPHA
  m$sig_adj   <- !is.na(m$padj_adj)   & m$padj_adj   < ALPHA
  m <- m[order(m$padj_unadj), ]
  write.csv(m, paste0("COMPARISON_", tag_stub, ".csv"), row.names = FALSE)

  ok  <- complete.cases(m$log2FoldChange_unadj, m$log2FoldChange_adj)
  sig <- ok & m$sig_unadj

  # restrict to features with some signal: rank correlation across
  # all features is dominated by near-zero, noisy estimates
  expressed <- ok & m$baseMean_unadj > 100 & abs(m$log2FoldChange_unadj) > 0.5

  conc <- data.frame(
    comparison                   = comparison,
    n_features_tested            = sum(ok),
    n_sig_unadjusted             = un$n_sig,
    n_sig_adjusted               = adj$n_sig,
    n_sig_both                   = sum(m$sig_unadj & m$sig_adj, na.rm = TRUE),
    residual_df_unadjusted       = un$resid_df,
    residual_df_adjusted         = adj$resid_df,
    pct_same_direction_all       = round(100 * mean(m$same_direction[ok]), 1),
    pct_same_direction_expressed = round(100 * mean(m$same_direction[expressed]), 1),
    pct_same_direction_sig_unadj = round(100 * mean(m$same_direction[sig]), 1),
    spearman_all                 = round(cor(m$log2FoldChange_unadj[ok],
                                             m$log2FoldChange_adj[ok],
                                             method = "spearman"), 3),
    spearman_expressed           = round(cor(m$log2FoldChange_unadj[expressed],
                                             m$log2FoldChange_adj[expressed],
                                             method = "spearman"), 3),
    median_abs_lfc_ratio         = round(median(abs(m$log2FoldChange_adj[sig]) /
                                                abs(m$log2FoldChange_unadj[sig]),
                                                na.rm = TRUE), 3)
  )

  cat(sprintf("  same direction: %.1f%% all features, %.1f%% expressed, %.1f%% sig in unadjusted\n",
              conc$pct_same_direction_all, conc$pct_same_direction_expressed,
              conc$pct_same_direction_sig_unadj))

  # scatter of the two sets of effect sizes
  pdf(paste0("CONCORDANCE_", tag_stub, ".pdf"), width = 5.5, height = 5.5)
  plot(m$log2FoldChange_unadj, m$log2FoldChange_adj, pch = 20, cex = 0.4,
       col = ifelse(m$sig_unadj, rgb(0.80, 0.10, 0.10, 0.6),
                                 rgb(0.60, 0.60, 0.60, 0.3)),
       xlab = "log2 fold change, unadjusted",
       ylab = "log2 fold change, participant-adjusted",
       main = comparison)
  abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey70")
  legend("topleft", bty = "n", pch = 20,
         col = c(rgb(0.8, 0.1, 0.1, 0.8), "grey60"),
         legend = c(paste0("FDR < ", ALPHA, " unadjusted"), "n.s."))
  dev.off()

  conc
}

##############################################################
# Run everything
##############################################################

d3 <- prep(c("III"), "CST III")
d4 <- prep(c("IV-A", "IV-B", "IV-C"), "CST IV")

cat("\n########## cervix vs vagina (positive log2FC = higher in cervix) ##########\n")

cv_designs <- list(unadjusted = ~ Timepoint + Cervix.Vagina,
                   adjusted   = ~ Ext.Participant.ID + Timepoint + Cervix.Vagina)

conc_cv4 <- compare_models(d4, "CST IV: cervix vs vagina", cv_designs,
                           c("Cervix.Vagina", "C", "V"), "cstIV_cervix-vagina")
conc_cv3 <- compare_models(d3, "CST III: cervix vs vagina", cv_designs,
                           c("Cervix.Vagina", "C", "V"), "cstIII_cervix-vagina")

cat("\n########## timepoint 1 vs 2 (positive log2FC = higher at timepoint 1) ##########\n")

tp_designs <- list(unadjusted = ~ Cervix.Vagina + Timepoint,
                   adjusted   = ~ Ext.Participant.ID + Cervix.Vagina + Timepoint)

conc_tp4 <- compare_models(d4, "CST IV: timepoint 1 vs 2", tp_designs,
                           c("Timepoint", "1", "2"), "cstIV_overtime")
conc_tp3 <- compare_models(d3, "CST III: timepoint 1 vs 2", tp_designs,
                           c("Timepoint", "1", "2"), "cstIII_overtime")

##############################################################
# Supplementary tables
##############################################################

pairing_tbl <- rbind(
  pairing_row(d4, "CST IV: cervix vs vagina",  "unadjusted / adjusted"),
  pairing_row(d3, "CST III: cervix vs vagina", "unadjusted / adjusted"),
  pairing_row(d4, "CST IV: timepoint 1 vs 2",  "unadjusted / adjusted"),
  pairing_row(d3, "CST III: timepoint 1 vs 2", "unadjusted / adjusted")
)
write.csv(pairing_tbl, "TableS_pairing.csv", row.names = FALSE)

conc_tbl <- rbind(conc_cv4, conc_cv3, conc_tp4, conc_tp3)
write.csv(conc_tbl, "TableS_concordance.csv", row.names = FALSE)

cat("\n\n================ PAIRING ================\n")
print(t(pairing_tbl))
cat("\n================ CONCORDANCE ================\n")
print(t(conc_tbl))

cat("\nWritten:\n")
cat("  RESULTS_*.csv       per-model results\n")
cat("  COMPARISON_*.csv    per-feature, both models side by side\n")
cat("  CONCORDANCE_*.pdf   effect size scatter per comparison\n")
cat("  TableS_pairing.csv  participants, C/V pairs, timepoint pairs\n")
cat("  TableS_concordance.csv  hit counts and directional agreement\n")
