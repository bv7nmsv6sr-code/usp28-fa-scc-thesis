#Script name: 08_statistical_power_and_mds_qc
#
# =============================================================================
# Combined statistical-robustness / QC check for the mass-spec analysis:
#   (1) MDS/PCA clustering overview, all samples + tumor-only (fills a gap -
#       see "FIXES A DROPPED MIGRATION" below)
#   (2) a compact PC1-vs-tissue-composition confound panel (cross-references
#       PCA_all_samples_diagnosis.md - the muscle/squamous/salivary-gland
#       confound already documented there)
#   (3) power / minimum-detectable-effect-size (MDES) analysis for all 5
#       standard contrasts (FA_T_vs_FA_N, SP_T_vs_SP_N, FA_N_vs_SP_N,
#       FA_T_vs_SP_T, DeltaDelta), at BOTH single-protein level and
#       GSVA-pathway level
#
#
# DEPENDENCIES (must already have been run - this script does NOT rebuild
# them; see pub_scale_core.R's checkpointing comment for why 01-05 share one
# canonical-joint-model checkpoint):
#   - scripts 01-05 (canonical joint-model checkpoint + all 4
#     *_annotated.csv single-protein contrast files + Combined_T_vs_TF/
#     DeltaDelta_annotated.csv)
#   - script 06 Section A (gsva_scores_allsamples.csv)
#   - expr_mat_all.csv / sample_info_all.csv (written by 05's Section 0,
#     read directly here exactly as 06's own Setup block already does)
# If any of these is missing, this script stops with a message naming the
# missing file and which upstream script produces it, rather than
# attempting a partial/approximate rebuild.
#
# OUTPUT:
#   - figures_nature/SuppFig_statistical_power_and_qc.pdf - the ONE compiled,
#     vector (cairo_pdf) multi-panel figure this script exists to produce.
#     Panel-tagged A-G, uniform Nature 7pt theme, sized to double-column
#     width so it drops into a dissertation figure set at a consistent
#     scale with the rest of the Nature-rendered figures from 07.
#   - power_analysis_protein_and_pathway_all_contrasts.csv - every number
#     behind the figure (both levels, all 5 contrasts).
#   - Each panel is ALSO stash_plot()'d individually (ids below) so 07's
#     normal per-id Nature rendering still works for any panel on its own.
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(limma)
library(here)
library(patchwork)
library(scales)
library(janitor)

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).
# NOTE: pub_scale_nature.R (NATURE_* size constants, nature_text_theme(),
# save_nature_figure()) is NOT included in this repo - it is a personal-
# machine helper file, not part of the tracked analysis. This script still
# calls those functions; point this source() at your own copy, or swap them
# for plain theme_bw()/ggsave() as the other figure_3-*.R scripts here do.
# source("pub_scale_nature.R")

theme_nature_local <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.title = element_text(colour = "black"),
      axis.text  = element_text(colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 1),
      legend.title = element_text(face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

base_dir8 <- OUT_DIR
sp_dir8   <- file.path(base_dir8, "single_proteins")
dd_dir8   <- file.path(base_dir8, "deltadelta_allsamples")
out_dir8  <- file.path(base_dir8, "figures_nature")
dir.create(out_dir8, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir8, "figure_cache"))

.require_file <- function(path, produced_by) {
  if (!file.exists(path)) {
    stop("Missing required input: ", path, "\n  -> run ", produced_by, " first.", call. = FALSE)
  }
  path
}

COHORT_COL <- "#800080"   # FA, matches the rest of the pipeline's palette
SPOR_COL   <- "#A0A0A4"   # sporadic
TUMOR_COL  <- "#CB4154"
ADJNT_COL  <- "#DCC9A3"


# =============================================================================
# SECTION 1: MDS/PCA clustering overview (fills the dropped-migration gap -
# see header). Protein-centered PCA (prcomp) on log2 abundances, exactly the
# method already reported in PCA_all_samples_diagnosis.md.
# =============================================================================

expr_path8   <- .require_file(file.path(base_dir8, "expr_mat_all.csv"),   "05 (Section 0) / 06 (Setup)")
sinfo_path8  <- .require_file(file.path(base_dir8, "sample_info_all.csv"), "05 (Section 0)")

expr_mat8  <- as.matrix(read.csv(expr_path8, row.names = 1, check.names = FALSE))
sample_info8 <- read.csv(sinfo_path8, check.names = FALSE) %>% mutate(tissue_type = trimws(tissue_type))
sample_info8 <- sample_info8[match(colnames(expr_mat8), sample_info8$sample_id), ]
sample_info8$group <- with(sample_info8, case_when(
  tumor_classification == "fa"       & tissue_type == "tumor"   ~ "FA SCC",
  tumor_classification == "fa"       & tissue_type == "adj. nt" ~ "FA adj. nt",
  tumor_classification == "sporadic" & tissue_type == "tumor"   ~ "Sporadic SCC",
  TRUE ~ "Sporadic adj. nt"
))
group_colors8 <- c("FA SCC" = TUMOR_COL, "FA adj. nt" = ADJNT_COL,
                   "Sporadic SCC" = SPOR_COL, "Sporadic adj. nt" = "#6E6E72")

run_pca8 <- function(mat) {
  pc <- prcomp(t(mat), center = TRUE, scale. = FALSE)
  var_pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  list(scores = as.data.frame(pc$x), var_pct = var_pct)
}

pca_all8 <- run_pca8(expr_mat8)
pca_all_df8 <- pca_all8$scores %>% rownames_to_column("sample_id") %>%
  left_join(sample_info8 %>% select(sample_id, group), by = "sample_id")

p_mds_all <- ggplot(pca_all_df8, aes(PC1, PC2, color = group, label = sample_id)) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_manual(values = group_colors8, name = NULL) +
  labs(title = "PCA, all samples (n = 21)",
       subtitle = "Dominated by tissue-composition variance, not group identity - see PCA_all_samples_diagnosis.md",
       x = paste0("PC1 (", pca_all8$var_pct[1], "%)"),
       y = paste0("PC2 (", pca_all8$var_pct[2], "%)")) +
  theme_nature_local(11) + theme(legend.position = "bottom")
stash_plot(p_mds_all, "mds_all_samples")

tumor_only_ids8 <- sample_info8$sample_id[sample_info8$tissue_type == "tumor"]
pca_tumor8 <- run_pca8(expr_mat8[, tumor_only_ids8, drop = FALSE])
pca_tumor_df8 <- pca_tumor8$scores %>% rownames_to_column("sample_id") %>%
  left_join(sample_info8 %>% select(sample_id, group), by = "sample_id")

p_mds_tumor <- ggplot(pca_tumor_df8, aes(PC1, PC2, color = group, label = sample_id)) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_manual(values = group_colors8, name = NULL) +
  labs(title = "PCA, tumor samples only (n = 11)",
       subtitle = "FA-SCC vs sporadic SCC, same whole-proteome composition caveat applies",
       x = paste0("PC1 (", pca_tumor8$var_pct[1], "%)"),
       y = paste0("PC2 (", pca_tumor8$var_pct[2], "%)")) +
  theme_nature_local(11) + theme(legend.position = "bottom")
stash_plot(p_mds_tumor, "mds_tumor_only")

# ---- compact composition-confound cross-reference panel -------------------
MUSCLE_PANEL8   <- c("MYH7","TNNT3","TNNC2","TNNI2","MYL1","TCAP","CASQ1","MB","MYOZ1","MYOZ2","CSRP3","LDB3")
ann_path8 <- file.path(RAW_DATA_DIR, "annotation_table.csv")
score_from_panel8 <- function(mat, ann_tbl, genes) {
  ids <- ann_tbl$protein_ids[ann_tbl$genes %in% genes]
  ids <- intersect(ids, rownames(mat))
  if (length(ids) < 2) return(rep(NA_real_, ncol(mat)))
  sub <- mat[ids, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}
if (file.exists(ann_path8)) {
  # clean_names() for consistency with how every other script in this
  # pipeline reads annotation_table.csv (01/02/05/06 all do this before
  # touching $protein_ids/$genes)
  ann8 <- clean_names(read.csv(ann_path8))
  muscle_score8 <- score_from_panel8(expr_mat8, ann8, MUSCLE_PANEL8)
  # muscle_score8 is in colnames(expr_mat8) order, same order pca_all_df8's
  # rows were built in (prcomp on t(expr_mat8)) - safe to use positionally,
  # but match() explicitly on sample_id anyway rather than relying on that.
  muscle_score8 <- setNames(muscle_score8, colnames(expr_mat8))[pca_all_df8$sample_id]
  r_pc1_muscle8 <- suppressWarnings(cor(pca_all_df8$PC1, muscle_score8, use = "complete.obs"))
  p_composition <- ggplot(data.frame(PC1 = pca_all_df8$PC1, muscle_score = muscle_score8,
                                      group = pca_all_df8$group),
                           aes(PC1, muscle_score, color = group)) +
    geom_point(size = 2.4, alpha = 0.9) +
    scale_color_manual(values = group_colors8, name = NULL) +
    labs(title = "PC1 tracks skeletal-muscle contamination, not group",
         subtitle = sprintf("r = %.2f - full diagnosis in PCA_all_samples_diagnosis.md", r_pc1_muscle8),
         x = "PC1", y = "Muscle marker z-score") +
    theme_nature_local(11) + theme(legend.position = "none")
} else {
  message("annotation_table.csv not found at expected MS_V path - skipping composition cross-reference panel.")
  p_composition <- ggplot() + theme_void() + labs(title = "Composition panel skipped (annotation_table.csv not found)")
}
stash_plot(p_composition, "mds_composition_diagnostic")


# =============================================================================
# SECTION 2: shared power/MDES machinery (noncentral-t, base R - exact, no
# approximation needed: R's pt()/qt() take an ncp argument natively).
# =============================================================================

power_at <- function(delta, se, df, alpha) {
  ncp <- delta / se
  tcrit <- qt(1 - alpha / 2, df)
  pt(tcrit, df, ncp = ncp, lower.tail = FALSE) + pt(-tcrit, df, ncp = ncp, lower.tail = TRUE)
}

mdes <- function(se, df, alpha, target_power = 0.8) {
  f <- function(delta) power_at(delta, se, df, alpha) - target_power
  lo <- 1e-5; hi <- se * 10
  tries <- 0
  while (f(hi) < 0 && tries < 12) { hi <- hi * 2; tries <- tries + 1 }
  if (f(hi) < 0) return(NA_real_)  # never reaches target power in a sane range
  uniroot(f, c(lo, hi), tol = 1e-8)$root
}

bh_fdr_alpha_at_rank1 <- function(n_tests) 0.05 * 1 / n_tests  # BH critical value if exactly 1 of n_tests passes

#' Summarize one eBayes-fitted contrast (after contrasts.fit + eBayes) into
#' the power-analysis row this script reports for it.
summarize_contrast <- function(fit_contrast, coef_name, n_features, label, level) {
  tt <- topTable(fit_contrast, coef = coef_name, number = Inf, sort.by = "P")
  df_total <- median(fit_contrast$df.total)
  se <- sqrt(fit_contrast$s2.post) * fit_contrast$stdev.unscaled[, coef_name]
  se_med <- median(se)
  n_sig_fdr <- sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
  alpha_fdr <- if (n_sig_fdr > 0) max(tt$P.Value[tt$adj.P.Val < 0.05]) else bh_fdr_alpha_at_rank1(n_features)
  mdes_nom <- mdes(se_med, df_total, 0.05, 0.8)
  mdes_fdr <- mdes(se_med, df_total, alpha_fdr, 0.8)
  tibble(level = level, contrast = label, coef = coef_name, n_features = n_features,
         df_total = df_total, se_median = se_med, n_sig_FDR05 = n_sig_fdr,
         alpha_fdr_used = alpha_fdr, MDES_nominal_p05 = mdes_nom, MDES_FDR05 = mdes_fdr,
         power_at_2fold_nominal = power_at(log2(2), se_med, df_total, 0.05))
}


# =============================================================================
# SECTION 3: protein-level power analysis - reuses the canonical joint-model
# checkpoint scripts 01-05 already wrote (same id/fingerprint - see
# pub_scale_core.R). Does NOT refit from raw data if that checkpoint is
# missing; stops with a clear message instead (see header: dependency
# handling).
# =============================================================================

.canonical_inputs8 <- c(
  file.path(RAW_DATA_DIR, "report_comprehensive.csv"),
  file.path(PROJECT_DATA_DIR, "FFPE_cohort_R.xlsx"),
  file.path(RAW_DATA_DIR, "annotation_table.csv")
)
options(pub_scale.checkpoint_dir = file.path(base_dir8, "checkpoints"))
.ckpt8 <- load_checkpoint("canonical_joint_model", .canonical_inputs8)
if (is.null(.ckpt8)) {
  stop("No canonical_joint_model checkpoint found - run scripts 01-05 first ",
       "(any one of them writes this checkpoint; 08 only reads it).", call. = FALSE)
}
design8 <- .ckpt8$design
fit8    <- .ckpt8$fit    # already eBayes()'d, pre-contrast

protein_contrasts8 <- list(
  FA_T_vs_FA_N = "tissue_typetumor + tumor_classificationfa.tissue_typetumor",
  SP_T_vs_SP_N = "tissue_typetumor",
  FA_N_vs_SP_N = "tumor_classificationfa",
  FA_T_vs_SP_T = "tumor_classificationfa + tumor_classificationfa.tissue_typetumor",
  DeltaDelta   = "tumor_classificationfa.tissue_typetumor"
)
n_proteins8 <- nrow(fit8$coefficients)

#' Build a single named contrast from a string expression. Deliberately
#' uses makeContrasts()'s `contrasts=` character-vector argument, NOT the
#' `...`/do.call route - makeContrasts() captures `...` via substitute() on
#' the UNEVALUATED call, so a do.call-injected named string argument is
#' captured as a literal character constant, not parsed as a contrast
#' expression, and silently produces a wrong/empty contrast. `contrasts=`
#' is the documented, NSE-free way to pass a contrast as a plain string;
#' the custom name is then applied afterward since `contrasts=` always
#' names the resulting column after the string itself.
build_contrast <- function(expr_str, name, levels) {
  cm <- makeContrasts(contrasts = expr_str, levels = levels)
  colnames(cm) <- name
  cm
}

protein_power_rows <- lapply(names(protein_contrasts8), function(nm) {
  cm <- build_contrast(protein_contrasts8[[nm]], nm, design8)
  f2 <- contrasts.fit(fit8, cm)
  f2 <- eBayes(f2)
  summarize_contrast(f2, nm, n_proteins8, nm, "protein")
})
protein_power <- bind_rows(protein_power_rows)
protein_power$MDES_nominal_p05_foldchange <- 2^protein_power$MDES_nominal_p05
protein_power$MDES_FDR05_foldchange       <- 2^protein_power$MDES_FDR05
# fixed display order (not alphabetical - ggplot defaults a character column
# to alphabetical axis order, which would scramble FA_T_vs_FA_N/SP_T_vs_SP_N/
# FA_N_vs_SP_N/FA_T_vs_SP_T/DeltaDelta out of their natural reading order)
protein_power$contrast <- factor(protein_power$contrast, levels = names(protein_contrasts8))


# =============================================================================
# SECTION 4: pathway-level (GSVA) power analysis - same 5 contrasts, same
# linear-combination formulas (the ~cohort*tissue design is structurally
# identical to the protein-level one; only the feature matrix differs: 50
# Hallmarks instead of ~10,140 proteins, and this fit has NO
# duplicateCorrelation/patient-blocking, matching script 06 Section A
# exactly - see that script's header for why).
# =============================================================================

gsva_path8 <- .require_file(file.path(dd_dir8, "gsva_scores_allsamples.csv"), "06 (Section A)")
gsva_mat8  <- as.matrix(read.csv(gsva_path8, row.names = 1, check.names = FALSE))

sample_info_A8 <- read.csv(sinfo_path8, check.names = FALSE) %>%
  mutate(tissue_type = case_when(
    tissue_type == "tumor" ~ "tumor",
    tissue_type %in% c("adj. nt", "adj_nt", "adj.nt") ~ "adj.nt",
    TRUE ~ as.character(tissue_type)
  )) %>%
  mutate(display_id = make.unique(paste0(coalesce(new_code, sample_id), "_", tissue_type)))
sample_info_A8 <- sample_info_A8[match(colnames(gsva_mat8), sample_info_A8$display_id), ]
stopifnot(all(sample_info_A8$display_id == colnames(gsva_mat8)))

cohort_A8 <- factor(sample_info_A8$tumor_classification, levels = c("sporadic", "fa"))
tissue_A8 <- factor(sample_info_A8$tissue_type,           levels = c("adj.nt", "tumor"))
design_A8 <- model.matrix(~ cohort_A8 * tissue_A8)
colnames(design_A8) <- make.names(c("Intercept", "cohort_Afa", "tissue_Atumor", "cohort_Afa.tissue_Atumor"))

fit_A8 <- lmFit(gsva_mat8, design_A8)
fit_A8 <- eBayes(fit_A8, trend = TRUE)

pathway_contrasts8 <- list(
  FA_T_vs_FA_N = "tissue_Atumor + cohort_Afa.tissue_Atumor",
  SP_T_vs_SP_N = "tissue_Atumor",
  FA_N_vs_SP_N = "cohort_Afa",
  FA_T_vs_SP_T = "cohort_Afa + cohort_Afa.tissue_Atumor",
  DeltaDelta   = "cohort_Afa.tissue_Atumor"
)
n_pathways8 <- nrow(fit_A8$coefficients)

pathway_power_rows <- lapply(names(pathway_contrasts8), function(nm) {
  cm <- build_contrast(pathway_contrasts8[[nm]], nm, design_A8)
  f2 <- contrasts.fit(fit_A8, cm)
  f2 <- eBayes(f2, trend = TRUE)
  summarize_contrast(f2, nm, n_pathways8, nm, "pathway")
})
pathway_power <- bind_rows(pathway_power_rows)
pathway_power$MDES_nominal_p05_foldchange <- NA_real_   # GSVA score units, not log2FC - fold-change undefined
pathway_power$MDES_FDR05_foldchange       <- NA_real_
pathway_power$contrast <- factor(pathway_power$contrast, levels = names(pathway_contrasts8))


# =============================================================================
# SECTION 5: combine, write CSV, build figures
# =============================================================================

power_all8 <- bind_rows(protein_power, pathway_power) %>%
  mutate(contrast = factor(contrast, levels = names(protein_contrasts8)))
write_csv(power_all8, file.path(base_dir8, "power_analysis_protein_and_pathway_all_contrasts.csv"))

contrast_colors8 <- c(FA_T_vs_FA_N = "#2E86AB", SP_T_vs_SP_N = "#5B8C5A",
                       FA_N_vs_SP_N = "#8A8A8A", FA_T_vs_SP_T = "#F0A202", DeltaDelta = "#CB4154")

power_curve_panel <- function(df, level_label, x_max, x_lab) {
  x <- seq(0.01, x_max, length.out = 300)
  curve_df <- df %>% rowwise() %>%
    reframe(contrast = contrast, x = x, power = power_at(x, se_median, df_total, 0.05))
  ggplot(curve_df, aes(x, power, color = contrast)) +
    geom_line(linewidth = 1.1) +
    geom_hline(yintercept = 0.8, linetype = "dotted", color = "grey50") +
    scale_color_manual(values = contrast_colors8, name = NULL) +
    labs(title = paste0("Power vs true effect size - ", level_label),
         x = x_lab, y = "Power (nominal p<0.05)") +
    ylim(0, 1.02) + theme_nature_local(11) + theme(legend.position = "bottom")
}

p_power_protein <- power_curve_panel(protein_power, "protein level", 4.5, "True |log2FC|")
stash_plot(p_power_protein, "power_curves_protein_level")

p_power_pathway <- power_curve_panel(pathway_power, "pathway (GSVA) level", 1.0, "True |\u0394 GSVA score|")
stash_plot(p_power_pathway, "power_curves_pathway_level")

mdes_bar_panel <- function(df, level_label, y_lab, fold_change_axis = FALSE) {
  plot_df <- df %>% select(contrast, MDES_nominal_p05, MDES_FDR05, n_sig_FDR05) %>%
    pivot_longer(c(MDES_nominal_p05, MDES_FDR05), names_to = "threshold", values_to = "mdes") %>%
    mutate(threshold = recode(threshold, MDES_nominal_p05 = "nominal p<0.05", MDES_FDR05 = "FDR<0.05"))
  p <- ggplot(plot_df, aes(contrast, mdes, fill = threshold)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.65) +
    geom_text(data = df, aes(contrast, MDES_FDR05, label = paste0(n_sig_FDR05, " hits")),
              vjust = -0.4, size = 2.6, inherit.aes = FALSE) +
    scale_fill_manual(values = c("nominal p<0.05" = "#AAAAAA", "FDR<0.05" = "#CB4154"), name = NULL) +
    labs(title = paste0("Minimum detectable effect size - ", level_label), x = NULL, y = y_lab) +
    theme_nature_local(11) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 25, hjust = 1))
  if (fold_change_axis) {
    # y is |log2FC|; secondary axis converts to linear fold-change (2^x) -
    # directly answers "how much fold-change is needed for detection"
    p <- p + scale_y_continuous(sec.axis = sec_axis(~2^., name = "fold change (linear)"))
  }
  p
}

p_mdes_protein <- mdes_bar_panel(protein_power, "protein level", "MDES (|log2FC|, 80% power)", fold_change_axis = TRUE)
stash_plot(p_mdes_protein, "power_mdes_protein_level")

p_mdes_pathway <- mdes_bar_panel(pathway_power, "pathway (GSVA) level", "MDES (|\u0394 GSVA score|, 80% power)")
stash_plot(p_mdes_pathway, "power_mdes_pathway_level")


# =============================================================================
# SECTION 6: assemble the ONE compiled, vector PDF this script exists to
# produce - direct save (not through the per-id stash/render pipeline),
# exactly like 05's concordance-zoom-triptych precedent. NO PNG anywhere in
# this script; cairo_pdf throughout.
# =============================================================================

combined_fig8 <-
  (p_mds_all | p_mds_tumor | p_composition) /
  (p_power_protein | p_mdes_protein) /
  (p_power_pathway | p_mdes_pathway) +
  plot_annotation(tag_levels = "A",
                   title = "Statistical robustness of the mass-spectrometry analysis",
                   subtitle = "PCA/composition QC (A-C) and power/MDES analysis at protein (D-E) and pathway level (F-G)") &
  nature_text_theme(NATURE_BASE_PT)

out_path8 <- file.path(out_dir8, "SuppFig_statistical_power_and_qc.pdf")
save_nature_figure(combined_fig8, out_path8,
                    target_width_mm = NATURE_DOUBLE_COL_MM, target_height_mm = 260)

message("DONE - 08_statistical_power_and_mds_qc.R complete.")
message("  Compiled PDF: ", out_path8)
message("  CSV table:    ", file.path(base_dir8, "power_analysis_protein_and_pathway_all_contrasts.csv"))
message("  Individual panels also stashed to figure_cache for 07's normal per-id rendering:")
message("    mds_all_samples, mds_tumor_only, mds_composition_diagnostic,")
message("    power_curves_protein_level, power_curves_pathway_level,")
message("    power_mdes_protein_level, power_mdes_pathway_level")
