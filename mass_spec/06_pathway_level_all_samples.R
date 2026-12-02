#Script name: 06_pathway_level_all_samples
#
# =============================================================================
# Pathway- and programme-level analyses, all samples.
#
# RUN ORDER: depends on 01, 02, 03, 04 (five of the six single_proteins/
# *_annotated.csv) and on 05 (the remaining two - DeltaDelta/Combined_T_vs_TF
# - plus gsva_scores_allsamples.csv, written by 05's Section H) and on 04
# again for FA_vs_SP_tumor/gsea/fgsea_FA_SCC_vs_sporadic_SCC_ALL.csv (Section
# B below). Unlike 01-05, none of this script's own sections re-fit a model
# from raw data - every section here consumes already-written CSVs, so there
# is no "Section 0" raw-data rebuild; there is a short setup block instead
# (loading expr_mat_all.csv/sample_info_all.csv/annotation_table.csv and the
# six contrast tables) that several sections share.
#
# SECTIONS:
#   Setup - shared load (expr_gene, sample_info$group, contrast_tabs,
#           build_stat_table()) for Sections E/F/G below.
#   A - GSVA_analysis_all_samples.R in full: limma model ON GSVA SCORES
#       (shared tumour programme / FA-specific rewiring / all-pathways
#       classification), 8 visualizations, DUB-vs-shared-programme
#       correlation.
#   B - gsea_emt_adhesion_by_tissue_FA_vs_SP.R in full: EMT / adherens-
#       junction / general-cell-adhesion GSEA across the 3 tissue contrasts
#       (style decided at runtime), uncollapsed-pathway plots, the direct
#       FA_T_vs_SP_T original-gene-set-name breakdown (reusing 04's broad
#       screen), and the aldehyde/translational-control/RQC broad screen.
#   C - gsea_proteasomal_degradation_DUB_pathways_FA_vs_SP.R in full: reads
#       Section B's BROAD_ALL.csv outputs, no new fgsea run.
#   D - protein_level_heatmaps_USP28_EGFR.R in full: PER-SAMPLE (not group-
#       mean-collapsed) USP28-substrate / EGFR-pathway protein heatmaps.
#       DELIBERATELY KEPT ALONGSIDE Section E's group-mean USP28/EGFR
#       heatmaps below - two different granularities of the same question,
#       not a duplicate (flagged explicitly; see "TWO USP28/EGFR HEATMAP
#       GRANULARITIES" below).
#   E - ddr_lineage sections 2-6: group_mean_heatmap()/dot_plot_summary()
#       helpers, USP28_SUBSTRATES/EGFR_PANEL/LINEAGE_PANEL/ALDH_PANEL/
#       DDR_PANELS gene panels, their 4-group-mean heatmaps + dot-plots, and
#       the per-DDR-sub-pathway heatmaps/dot-plots/summary table.
#   F - ddr_lineage sections 8/8b: lineage-colored volcano plots (epithelial-
#       only, then epithelial+immune+stromal), each a two-panel full-proteome
#       + zoom figure.
#   G - ddr_lineage sections 9/9a/9b: DDR-specific GSVA - a standalone DDR-
#       only heatmap (9a), its 4-group-mean collapse (9b), and Viola's
#       original top5/7/10/15/20 "shared programme" Hallmark selections with
#       the DDR sub-pathway GSVA scores added on top (9) - depends on
#       Section A's gsva_shared_tumour_programme.csv and on 05's
#       gsva_scores_allsamples.csv.
#   H - NOT a port of an original script (added 2026-10-16, chat request):
#       targeted fgsea of 4 published MSigDB/GO gene sets (desmosome,
#       adherens junction, Hallmark EMT vs leukocyte cell-cell adhesion)
#       across FA_T_vs_SP_T / FA_N_vs_SP_N / DeltaDelta, pathway + protein
#       level - see that section's own header for full rationale (follows up
#       the leukocyte-integrin contamination in data/cell_adhesion.csv and
#       the Ruiz-Torres/Wells Cell Stem Cell 2020 desmosome-EM comparison).
#
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(forcats)
library(here)
library(janitor)
library(readxl)
library(msigdbr)
library(fgsea)
library(GSVA)
library(limma)
library(pheatmap)
library(patchwork)
library(stringr)
library(BiocParallel)

register(SerialParam())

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
options(pub_scale.cache_dir = file.path(OUT_DIR, "figure_cache"))

theme_nature <- function(base_size = 11) {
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

mm <- function(x) x / 25.4   # mm -> inches, for pheatmap's ggsave() calls

base_dir6 <- OUT_DIR
sp_dir6   <- file.path(base_dir6, "single_proteins")
dd_dir6   <- file.path(base_dir6, "deltadelta_allsamples")   # shared with 05 Section H/this script's Section A


# =============================================================================
# SETUP: shared load for Sections E/F/G (ported from ddr_lineage_usp28_
# downstream_analyses.R's own Section 1 "LOAD" - needed here because that
# script's Sections 2-6/8/8b/9/9a/9b depend on it, even though its Section 1
# itself is not otherwise listed as 06 content; Sections 6b/7 that ALSO used
# this load already have their own copy of it in 05's Section J).
# =============================================================================

expr_mat_all6 <- as.matrix(read.csv(file.path(base_dir6, "expr_mat_all.csv"), row.names = 1, check.names = FALSE))
sample_info6  <- read.csv(file.path(base_dir6, "sample_info_all.csv"), check.names = FALSE) %>%
  mutate(tissue_type = trimws(tissue_type))
ann6 <- read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv")) %>% clean_names()

expr_gene_df6 <- expr_mat_all6 %>% as.data.frame() %>% rownames_to_column("protein_ids") %>%
  left_join(ann6 %>% dplyr::select(protein_ids, genes), by = "protein_ids") %>%
  filter(!is.na(genes)) %>%
  group_by(genes) %>% summarise(across(where(is.numeric), mean), .groups = "drop")
expr_gene6 <- as.matrix(expr_gene_df6[, -1]); rownames(expr_gene6) <- expr_gene_df6$genes
storage.mode(expr_gene6) <- "numeric"

sample_info6 <- sample_info6[match(colnames(expr_gene6), sample_info6$sample_id), ]
sample_info6$group <- with(sample_info6, case_when(
  tumor_classification == "fa"       & tissue_type == "tumor"   ~ "FA SCC",
  tumor_classification == "fa"       & tissue_type == "adj. nt" ~ "FA adj. nt",
  tumor_classification == "sporadic" & tissue_type == "tumor"   ~ "Sporadic SCC",
  TRUE ~ "Sporadic adj. nt"
))

CONTRAST_NAMES6 <- c("FA_T_vs_FA_N", "SP_T_vs_SP_N", "DeltaDelta", "FA_T_vs_SP_T", "FA_N_vs_SP_N", "Combined_T_vs_TF")
contrast_tabs6 <- lapply(CONTRAST_NAMES6, function(nm) {
  read_csv(file.path(sp_dir6, paste0(nm, "_annotated.csv")), show_col_types = FALSE) %>%
    distinct(protein, .keep_all = TRUE)
})
names(contrast_tabs6) <- CONTRAST_NAMES6

build_stat_table6 <- function(genes) {
  out <- tibble(protein = genes)
  for (nm in CONTRAST_NAMES6) {
    tt <- contrast_tabs6[[nm]] %>% dplyr::select(protein, logFC, adj.P.Val) %>%
      rename_with(~paste0(., "_", nm), -protein)
    out <- left_join(out, tt, by = "protein")
  }
  out$detected_in_MS <- out$protein %in% rownames(expr_gene6)
  out
}

out_dir_ddr6 <- file.path(base_dir6, "ddr_lineage_usp28_downstream")
dir.create(out_dir_ddr6, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# SECTION A: GSVA_analysis_all_samples.R, ported in full.
# Limma model ON GSVA scores: shared tumour programme, FA-specific rewiring,
# all-pathways classification, 8 visualizations, DUB-vs-shared-programme
# correlation. Writes to deltadelta_allsamples/ (same dir 05 Section H uses).
# =============================================================================

dir.create(dd_dir6, recursive = TRUE, showWarnings = FALSE)

gsva_raw_A <- read.csv(file.path(dd_dir6, "gsva_scores_allsamples.csv"), row.names = 1, check.names = FALSE)
gsva_mat_A <- as.matrix(gsva_raw_A)

sample_info_A <- read.csv(file.path(base_dir6, "sample_info_all.csv"), check.names = FALSE) %>%
  mutate(tissue_type = case_when(
    tissue_type == "tumor" ~ "tumor",
    tissue_type %in% c("adj. nt", "adj_nt", "adj.nt") ~ "adj.nt",
    TRUE ~ as.character(tissue_type)
  ))
sample_info_A <- sample_info_A %>%
  mutate(display_id = make.unique(paste0(coalesce(new_code, sample_id), "_", tissue_type)))
sample_info_A <- sample_info_A[match(colnames(gsva_mat_A), sample_info_A$display_id), ]
stopifnot(all(sample_info_A$display_id == colnames(gsva_mat_A)))

cohort_A <- factor(sample_info_A$tumor_classification, levels = c("sporadic", "fa"))
tissue_A <- factor(sample_info_A$tissue_type,           levels = c("adj.nt", "tumor"))

design_A <- model.matrix(~ cohort_A * tissue_A)
colnames(design_A) <- make.names(colnames(design_A))

fit_A <- lmFit(gsva_mat_A, design_A)
fit_A <- eBayes(fit_A, trend = TRUE)

tumour_main_A <- topTable(fit_A, coef = "tissue_Atumor", number = Inf, sort.by = "none") %>% rownames_to_column("pathway")
cohort_main_A <- topTable(fit_A, coef = "cohort_Afa",    number = Inf, sort.by = "none") %>% rownames_to_column("pathway")
interaction_A <- topTable(fit_A, coef = "cohort_Afa.tissue_Atumor", number = Inf, sort.by = "none") %>% rownames_to_column("pathway")

combined_contrast_A <- makeContrasts(
  Combined_T_vs_TF = tissue_Atumor + 0.5 * cohort_Afa.tissue_Atumor,
  levels = design_A
)
combined_fit_A <- contrasts.fit(fit_A, combined_contrast_A)
combined_fit_A <- eBayes(combined_fit_A, trend = TRUE)

combined_tumour_A <- topTable(combined_fit_A, coef = "Combined_T_vs_TF", number = Inf, sort.by = "none") %>%
  rownames_to_column("pathway") %>%
  rename(logFC_combined = logFC, adjP_combined = adj.P.Val, t_combined = t, P_combined = P.Value)

tumour_main_A <- tumour_main_A %>% rename(logFC_tissue = logFC, adjP_tissue = adj.P.Val, t_tissue = t, P_tissue = P.Value)
cohort_main_A <- cohort_main_A %>% rename(logFC_cohort = logFC, adjP_cohort = adj.P.Val, t_cohort = t, P_cohort = P.Value)
interaction_A <- interaction_A %>% rename(logFC_interaction = logFC, adjP_interaction = adj.P.Val, t_interaction = t, P_interaction = P.Value)

core_shared_A <- combined_tumour_A %>%
  select(pathway, logFC_combined, t_combined, P_combined, adjP_combined, AveExpr) %>%
  left_join(interaction_A %>% select(pathway, logFC_interaction, t_interaction, P_interaction, adjP_interaction), by = "pathway") %>%
  filter(adjP_combined < 0.05, adjP_interaction >= 0.10, abs(logFC_combined) > 0.20) %>%
  mutate(direction = if_else(logFC_combined > 0, "higher in tumor", "lower in tumor")) %>%
  arrange(desc(abs(logFC_combined)))
write_csv(core_shared_A, file.path(dd_dir6, "gsva_shared_tumour_programme.csv"))

fa_rewiring_A <- tumour_main_A %>%
  select(pathway, logFC_tissue, adjP_tissue) %>%
  left_join(interaction_A %>% select(pathway, logFC_interaction, adjP_interaction), by = "pathway") %>%
  filter(adjP_interaction < 0.05) %>%
  mutate(rewiring_direction = case_when(
    logFC_interaction > 0 ~ "stronger in sporadic",
    logFC_interaction < 0 ~ "stronger in FA",
    TRUE ~ "unclear"
  )) %>%
  arrange(desc(abs(logFC_interaction)))
write_csv(fa_rewiring_A, file.path(dd_dir6, "gsva_fa_specific_rewiring.csv"))

all_pathways_A <- combined_tumour_A %>%
  select(pathway, logFC_combined, t_combined, P_combined, adjP_combined) %>%
  left_join(tumour_main_A %>% select(pathway, logFC_tissue, adjP_tissue), by = "pathway") %>%
  left_join(cohort_main_A %>% select(pathway, logFC_cohort, adjP_cohort), by = "pathway") %>%
  left_join(interaction_A %>% select(pathway, logFC_interaction, adjP_interaction), by = "pathway") %>%
  mutate(programme = case_when(
    adjP_combined < 0.05 & adjP_interaction >= 0.10 & abs(logFC_combined) > 0.20 ~ "shared",
    adjP_interaction < 0.05 ~ "FA-rewired",
    adjP_combined < 0.05 ~ "tissue-sig",
    TRUE ~ "ns"
  )) %>%
  arrange(programme, desc(abs(logFC_combined)))
write_csv(all_pathways_A, file.path(dd_dir6, "gsva_all_pathways_classified.csv"))

#-- Vis 1: shared programme Cleveland dot plot -------------------------------
plot_shared_A <- core_shared_A %>%
  slice_head(n = 20) %>%
  mutate(label = gsub("HALLMARK_", "", pathway), label = gsub("_", " ", label),
         label = tools::toTitleCase(tolower(label)), label = fct_reorder(label, logFC_combined))

p_shared_A <- ggplot(plot_shared_A, aes(x = logFC_combined, y = label, color = direction, size = -log10(adjP_combined))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_segment(aes(x = 0, xend = logFC_combined, yend = label), color = "grey80", linewidth = 0.5) +
  geom_point() +
  scale_color_manual(values = c("higher in tumor" = "#CB4154", "lower in tumor" = "#DCC9A3")) +
  scale_size_continuous(name = "-log10(FDR)", range = c(1, 3.2)) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), legend.position = "right", axis.text.y = element_text(size = 10)) +
  labs(title = "Shared tumour programme (FA + Sporadic SCC)",
       subtitle = "Hallmarks with significant COMBINED tumor vs adj.nt GSVA shift, no cohort:tissue interaction",
       x = "GSVA effect size (combined logFC tumor vs adj.nt)", y = NULL, color = NULL)
stash_plot(p_shared_A, "gsva_vis1_shared_programme_dotplot")

#-- Vis 2: volcano, all pathways, combined tissue effect --------------------
volcano_df_A <- all_pathways_A %>%
  mutate(neglogFDR = -log10(adjP_combined + 1e-300),
         highlight = factor(case_when(
           programme == "shared" ~ "shared programme",
           programme == "FA-rewired" ~ "FA-rewired",
           programme == "tissue-sig" ~ "significant (not shared)",
           TRUE ~ "ns"
         ), levels = c("shared programme", "FA-rewired", "significant (not shared)", "ns")),
         label_name = if_else(programme %in% c("shared", "FA-rewired"), gsub("HALLMARK_", "", pathway), NA_character_))

p_volcano_gsva_A <- ggplot(volcano_df_A, aes(x = logFC_combined, y = neglogFDR)) +
  geom_point(aes(color = highlight), alpha = 0.75, size = 3) +
  geom_vline(xintercept = c(-0.20, 0.20), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label_name), size = 3.4, max.overlaps = 30, segment.color = "grey60") +
  scale_color_manual(values = c("shared programme" = "#CB4154", "FA-rewired" = "#800080",
                                "significant (not shared)" = "#999999", "ns" = "#DDDDDD")) +
  theme_minimal(base_size = 14) + theme(plot.title = element_text(face = "bold"), legend.position = "right") +
  labs(title = "GSVA pathway volcano: tumour vs adj.nt (cohort-pooled)",
       subtitle = "logFC = limma Combined_T_vs_TF contrast on GSVA scores; FDR = BH-adjusted",
       x = "Tumor vs adj.nt GSVA logFC (combined)", y = expression(-log[10] ~ "FDR"), color = NULL)
stash_plot(p_volcano_gsva_A, "gsva_vis2_volcano_tissue")

#-- Vis 3: quadrant scatter, combined logFC vs interaction logFC ------------
quad_df_A <- all_pathways_A %>%
  mutate(label_name = if_else(adjP_combined < 0.05 | adjP_interaction < 0.05, gsub("HALLMARK_", "", pathway), NA_character_))

p_quad_A <- ggplot(quad_df_A, aes(x = logFC_combined, y = logFC_interaction)) +
  geom_point(aes(color = programme), alpha = 0.75, size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label_name), size = 3.4, max.overlaps = 25, segment.color = "grey60") +
  scale_color_manual(values = c("shared" = "#CB4154", "FA-rewired" = "#800080", "tissue-sig" = "#AAAAAA", "ns" = "#DDDDDD")) +
  theme_minimal(base_size = 14) + theme(plot.title = element_text(face = "bold"), legend.position = "right") +
  labs(title = "GSVA pathway landscape: pooled tissue effect vs FA-specific rewiring",
       subtitle = paste0("X = pooled/shared tumor shift; Y = how much stronger the shift is in sporadic (positive) or FA (negative)\n",
                         "Bottom-left/top-left = FA-amplified tumor programs; red = shared programme"),
       x = "Tumor vs adj.nt GSVA logFC (combined/shared axis)",
       y = "FA vs Sporadic interaction logFC\n(positive = sporadic stronger)", color = "Programme")
stash_plot(p_quad_A, "gsva_vis3_quadrant_tissue_vs_interaction")

#-- Vis 4: focused heatmap, top driver pathways only (shared programme) -----
render_gsva_shared_programme_heatmap_A <- function(n_top) {
  top_drivers <- core_shared_A %>% slice_head(n = n_top) %>% pull(pathway)
  gsva_sub <- gsva_mat_A[top_drivers, , drop = FALSE]
  gsva_sub_sc <- t(scale(t(gsva_sub)))
  rownames(gsva_sub_sc) <- gsub("HALLMARK_", "", rownames(gsva_sub_sc))

  annotation_col_A <- data.frame(Cohort = factor(sample_info_A$tumor_classification), Tissue = factor(sample_info_A$tissue_type))
  rownames(annotation_col_A) <- sample_info_A$display_id
  ann_colors_A <- list(Tissue = c("adj.nt" = "#DCC9A3", "tumor" = "#CB4154"), Cohort = c("fa" = "#800080", "sporadic" = "#A0A0A4"))

  p_heatmap_focused <- pheatmap(
    gsva_sub_sc, annotation_col = annotation_col_A, annotation_colors = ann_colors_A,
    clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean", clustering_method = "complete",
    show_rownames = TRUE, show_colnames = TRUE, fontsize_row = 10,
    main = paste0("Top ", n_top, " shared tumour programme pathways (GSVA z-scores)")
  )
  fname <- paste0("vis4_heatmap_shared_programme_top", n_top, "_thesis.pdf")
  ggsave(file.path(dd_dir6, fname), plot = p_heatmap_focused, device = grDevices::cairo_pdf, width = 11, height = 8, dpi = 300)
  # Also stash under the pipeline-wide figure_cache so figure_3-18_gsva_
  # hallmark_pathways.R can load the n=20 version (Figure 3-18 panel A - the
  # thesis text's "twenty Hallmarks" is exactly core_shared_A's full set,
  # so n_top=20 here is not a ranked subset, it's all of them) without
  # re-sourcing this whole script.
  stash_plot(p_heatmap_focused, paste0("gsva_vis4_heatmap_shared_top", n_top))
  invisible(p_heatmap_focused)
}
invisible(lapply(c(20, 15, 10, 7, 5), render_gsva_shared_programme_heatmap_A))

#-- Vis 5: FA-specific rewiring lollipop -------------------------------------
if (nrow(fa_rewiring_A) > 0) {
  plot_rew_A <- fa_rewiring_A %>%
    mutate(label = gsub("HALLMARK_", "", pathway), label = gsub("_", " ", label),
           label = tools::toTitleCase(tolower(label)), label = fct_reorder(label, logFC_interaction))

  p_rewiring_A <- ggplot(plot_rew_A, aes(x = logFC_interaction, y = label, color = rewiring_direction)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_segment(aes(x = 0, xend = logFC_interaction, yend = label), color = "grey80", linewidth = 0.5) +
    geom_point(aes(size = -log10(adjP_interaction))) +
    scale_color_manual(values = c("stronger in FA" = "#800080", "stronger in sporadic" = "#A0A0A4")) +
    scale_size_continuous(name = "-log10(FDR)", range = c(1, 3.2)) +
    scale_x_continuous(expand = expansion(mult = 0.18)) +
    theme_minimal(base_size = 13) + theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 10)) +
    labs(title = "FA-specific pathway rewiring",
         subtitle = "Pathways where tumor vs adj.nt GSVA shift differs significantly between FA and sporadic (interaction FDR < 0.05)",
         x = "Interaction logFC\n(negative = stronger tumor shift in FA; positive = stronger in sporadic)", y = NULL, color = NULL)
  stash_plot(p_rewiring_A, "gsva_vis5_fa_rewiring_lollipop")
} else {
  message("No FA-specific rewiring pathways at FDR < 0.05; vis5 skipped.")
}

#-- Vis 6: programme composition bar chart -----------------------------------
prog_counts_A <- all_pathways_A %>%
  count(programme, name = "n_pathways") %>%
  mutate(programme = factor(programme, levels = c("shared", "FA-rewired", "tissue-sig", "ns")))

p_summary_bar_A <- ggplot(prog_counts_A, aes(x = n_pathways, y = programme, fill = programme)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n_pathways), hjust = -0.3, size = 4) +
  scale_fill_manual(values = c("shared" = "#CB4154", "FA-rewired" = "#800080", "tissue-sig" = "#AAAAAA", "ns" = "#DDDDDD")) +
  xlim(0, max(prog_counts_A$n_pathways) * 1.15) +
  theme_minimal(base_size = 13) + theme(plot.title = element_text(face = "bold"), legend.position = "none") +
  labs(title = "Hallmark pathway classification summary", subtitle = "50 Hallmarks classified by GSVA limma model",
       x = "Number of pathways", y = NULL)
stash_plot(p_summary_bar_A, "gsva_vis6_programme_composition_bar")

#-- Vis 7: cohort baseline differences (adj.nt FA vs sporadic) ---------------
baseline_df_A <- cohort_main_A %>%
  mutate(neglogFDR = -log10(adjP_cohort + 1e-300), significant = adjP_cohort < 0.05,
         label = if_else(significant, gsub("HALLMARK_", "", pathway), NA_character_),
         label = if_else(!is.na(label), gsub("_", " ", label), NA_character_),
         direction = if_else(logFC_cohort > 0, "higher in FA adj.nt", "higher in sporadic adj.nt")) %>%
  arrange(desc(neglogFDR))

p_baseline_A <- ggplot(baseline_df_A, aes(x = logFC_cohort, y = neglogFDR)) +
  geom_point(aes(color = significant), alpha = 0.75, size = 2.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3.2, max.overlaps = 20, segment.color = "grey60") +
  scale_color_manual(values = c("TRUE" = "#800080", "FALSE" = "#CCCCCC")) +
  theme_minimal(base_size = 13) + theme(plot.title = element_text(face = "bold"), legend.position = "none") +
  labs(title = "Baseline cohort differences in adj.nt (FA vs sporadic)",
       subtitle = "Pre-existing pathway activity differences before tumour formation",
       x = "adj.nt logFC (FA vs sporadic)", y = expression(-log[10] ~ "FDR"))
stash_plot(p_baseline_A, "gsva_vis7_baseline_cohort_diff")

#-- Vis 8: DUB tumor-response vs shared-programme pathway response ----------
expr_mat_df_A <- read_csv(file.path(base_dir6, "FA_vs_adj_nt", "expr_mat_all.csv"), show_col_types = FALSE)

ann_dub_A <- clean_names(read.csv(
  file.path(RAW_DATA_DIR, "annotation_table.csv"), header = TRUE
))
names(ann_dub_A)[names(ann_dub_A) == "genes"] <- "protein"

dubs_of_interest_A <- c("USP28", "USP22", "USP34", "VCPIP1", "SENP1", "PSMD7")
dub_ids_A <- ann_dub_A %>% filter(protein %in% dubs_of_interest_A) %>% distinct(protein_ids, protein)

dub_expr_long_A <- expr_mat_df_A %>%
  filter(protein_ids %in% dub_ids_A$protein_ids) %>%
  left_join(dub_ids_A, by = "protein_ids") %>%
  pivot_longer(-c(protein_ids, protein), names_to = "sample_id", values_to = "log2_abundance")

sample_info_raw_A <- read.csv(file.path(base_dir6, "sample_info_all.csv"), check.names = FALSE)
dub_expr_long_A <- dub_expr_long_A %>% left_join(sample_info_raw_A, by = "sample_id")

dub_delta_A <- dub_expr_long_A %>%
  select(new_code, tumor_classification, tissue_type, protein, log2_abundance) %>%
  mutate(tissue_type = ifelse(tissue_type %in% c("adj. nt", "adj_nt", "adj.nt"), "adj.nt", tissue_type)) %>%
  pivot_wider(names_from = tissue_type, values_from = log2_abundance) %>%
  filter(!is.na(tumor), !is.na(`adj.nt`)) %>%
  mutate(delta_dub = tumor - `adj.nt`) %>%
  select(new_code, cohort = tumor_classification, protein, delta_dub)

gsva_long_A <- as.data.frame(t(gsva_mat_A)) %>%
  rownames_to_column("display_id") %>%
  pivot_longer(-display_id, names_to = "pathway", values_to = "gsva_score") %>%
  filter(pathway %in% core_shared_A$pathway) %>%
  left_join(sample_info_A %>% select(display_id, new_code, tumor_classification, tissue_type), by = "display_id")

gsva_delta_A <- gsva_long_A %>%
  select(new_code, cohort = tumor_classification, tissue_type, pathway, gsva_score) %>%
  pivot_wider(names_from = tissue_type, values_from = gsva_score) %>%
  filter(!is.na(tumor), !is.na(`adj.nt`)) %>%
  mutate(delta_gsva = tumor - `adj.nt`) %>%
  select(new_code, cohort, pathway, delta_gsva)

merged_delta_A <- dub_delta_A %>% inner_join(gsva_delta_A, by = c("new_code", "cohort"), relationship = "many-to-many")

cor_results_A <- merged_delta_A %>%
  group_by(protein, pathway) %>%
  summarise(n = n(), r = suppressWarnings(cor(delta_dub, delta_gsva, method = "pearson")),
            p = tryCatch(cor.test(delta_dub, delta_gsva)$p.value, error = function(e) NA_real_), .groups = "drop") %>%
  filter(n >= 4) %>%
  mutate(padj = p.adjust(p, method = "BH")) %>%
  arrange(padj)
write_csv(cor_results_A, file.path(dd_dir6, "dub_shared_programme_correlations.csv"))

top_pairs_A <- cor_results_A %>% filter(!is.na(r)) %>% arrange(p) %>% slice_head(n = 20)
merged_delta_top_A <- merged_delta_A %>% semi_join(top_pairs_A, by = c("protein", "pathway"))

p_dub_shared_corr_top_A <- ggplot(merged_delta_top_A, aes(x = delta_dub, y = delta_gsva, color = cohort)) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.6, inherit.aes = FALSE, aes(x = delta_dub, y = delta_gsva)) +
  facet_wrap(~ paste(protein, gsub("HALLMARK_", "", pathway), sep = " \u00d7 "), scales = "free", ncol = 5) +
  scale_color_manual(values = c("fa" = "#800080", "sporadic" = "#A0A0A4")) +
  theme_bw(base_size = 10) +
  labs(x = "\u0394 DUB abundance (tumor \u2212 adj.nt)", y = "\u0394 GSVA score (tumor \u2212 adj.nt)",
       color = "Cohort", title = "Top DUB\u2013pathway correlations (by nominal p-value)")
stash_plot(p_dub_shared_corr_top_A, "gsva_vis8b_dub_shared_programme_correlations_top")

p_dub_shared_corr_A <- ggplot(merged_delta_A, aes(x = delta_dub, y = delta_gsva, color = cohort)) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.6, inherit.aes = FALSE, aes(x = delta_dub, y = delta_gsva)) +
  facet_grid(rows = vars(gsub("HALLMARK_", "", pathway)), cols = vars(protein), scales = "free") +
  scale_color_manual(values = c("fa" = "#800080", "sporadic" = "#A0A0A4")) +
  theme_bw(base_size = 11) + theme(strip.text.y = element_text(size = 8)) +
  labs(x = "\u0394 DUB abundance (tumor \u2212 adj.nt)", y = "\u0394 GSVA score (tumor \u2212 adj.nt)",
       color = "Cohort", title = "DUB tumor-response vs shared-programme pathway response")
stash_plot(p_dub_shared_corr_A, "gsva_vis8_dub_shared_programme_correlations")


# =============================================================================
# SECTION B: gsea_emt_adhesion_by_tissue_FA_vs_SP.R, ported in full.
# =============================================================================

out_dir_B <- file.path(base_dir6, "gsea_emt_adhesion_by_tissue")
dir.create(out_dir_B, showWarnings = FALSE, recursive = TRUE)

col_fa_B <- "#800080"
col_sp_B <- "#a0a0a4"
padj_cutoff_B <- 0.05

tidy_name_B <- function(x) x |> sub("^(HALLMARK|KEGG|REACTOME|GOBP|GOCC)_", "", x = _) |> gsub("_", " ", x = _)

m_all_B   <- msigdbr::msigdbr(species = "Homo sapiens")
cat_col_B <- intersect(c("gs_collection", "gs_cat"), colnames(m_all_B))[1]
sym_col_B <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all_B))[1]

emt_adh_pat_B <- paste0("EPITHELIAL_MESENCHYMAL|CELL_CELL_ADHESION|CELL_JUNCTION|",
                       "ADHERENS_JUNCTION|TIGHT_JUNCTION|DESMOSOME|CADHERIN|",
                       "CATENIN|BASEMENT_MEMBRANE|EXTRACELLULAR_MATRIX|",
                       "CELL_SUBSTRATE_ADHESION|ANCHORING_JUNCTION")

hall_B <- m_all_B[m_all_B[[cat_col_B]] == "H", ]
gobp_emt_adh_B <- m_all_B[m_all_B[[cat_col_B]] == "C5" & grepl("^GOBP|^GOCC", m_all_B$gs_name) & grepl(emt_adh_pat_B, m_all_B$gs_name), ]

sel_B      <- bind_rows(hall_B, gobp_emt_adh_B)
pathways_B <- lapply(split(sel_B[[sym_col_B]], sel_B$gs_name), unique)

assign_programme_emt_B <- function(label) {
  case_when(
    str_detect(label, "EPITHELIAL MESENCHYMAL|EMT") ~ "EMT programme",
    str_detect(label, "ADHERENS JUNCTION|CATENIN|CADHERIN") ~ "Adherens junction / cadherin signalling",
    str_detect(label, "TIGHT JUNCTION") ~ "Tight junction integrity",
    str_detect(label, "DESMOSOME") ~ "Desmosomal adhesion",
    str_detect(label, "CELL SUBSTRATE ADHESION|BASEMENT MEMBRANE|EXTRACELLULAR MATRIX") ~ "ECM / substrate adhesion",
    str_detect(label, "CELL CELL ADHESION|ANCHORING JUNCTION") ~ "General cell-cell adhesion",
    TRUE ~ "Other EMT/adhesion"
  )
}
PROGRAMMES_REQUESTED_B <- c("EMT programme", "Adherens junction / cadherin signalling", "General cell-cell adhesion")

get_ranks_B <- function(csv_file) {
  df <- as.data.frame(read_csv(file.path(sp_dir6, csv_file), show_col_types = FALSE))
  sc <- intersect(c("protein", "genes", "gene", "gene_symbol", "symbol"), names(df))[1]
  if (is.na(sc)) stop("No symbol column in ", csv_file)
  df$protein <- as.character(df[[sc]])
  rk <- df %>%
    filter(!is.na(protein), protein != "", !is.na(logFC), !is.na(P.Value)) %>%
    mutate(protein = sub(";.*", "", trimws(protein)),
           P.Value = ifelse(is.na(P.Value) | P.Value <= 0, .Machine$double.xmin, P.Value),
           metric  = sign(logFC) * -log10(P.Value)) %>%
    group_by(protein) %>% slice_max(abs(metric), n = 1, with_ties = FALSE) %>% ungroup()
  ranks <- sort(setNames(rk$metric, rk$protein), decreasing = TRUE)
  if (any(duplicated(ranks))) {
    eps <- (max(abs(ranks)) + 1) * 1e-9
    ranks <- sort(ranks - seq_along(ranks) * eps, decreasing = TRUE)
  }
  ranks
}

run_gsea_B <- function(csv_file, comparison_label, minSize = 10, maxSize = 500) {
  ranks <- get_ranks_B(csv_file)
  set.seed(42)
  fg <- fgseaMultilevel(pathways = pathways_B, stats = ranks, minSize = minSize, maxSize = maxSize, eps = 0.0, BPPARAM = SerialParam())
  fg$comparison <- comparison_label
  as_tibble(fg)
}

fg_fa_t_vs_fa_n_B <- run_gsea_B("FA_T_vs_FA_N_annotated.csv", "FA_T_vs_FA_N")
fg_sp_t_vs_sp_n_B <- run_gsea_B("SP_T_vs_SP_N_annotated.csv", "SP_T_vs_SP_N")
fg_fa_n_vs_sp_n_B <- run_gsea_B("FA_N_vs_SP_N_annotated.csv", "FA_N_vs_SP_N")

fg_all_B <- bind_rows(fg_fa_t_vs_fa_n_B, fg_sp_t_vs_sp_n_B, fg_fa_n_vs_sp_n_B)
fg_all_out_B <- fg_all_B
fg_all_out_B$leadingEdge <- vapply(fg_all_out_B$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_all_out_B), file.path(out_dir_B, "fgsea_emt_adhesion_by_tissue_ALL.csv"))

direction_labels_B <- list(
  FA_T_vs_FA_N = c(pos = "Higher in FA tumor",      neg = "Higher in FA adj. nt"),
  SP_T_vs_SP_N = c(pos = "Higher in sporadic tumor", neg = "Higher in sporadic adj. nt"),
  FA_N_vs_SP_N = c(pos = "Higher in FA (adj. nt)",   neg = "Higher in sporadic (adj. nt)")
)
comparison_display_B <- c(
  FA_T_vs_FA_N = "FA: Tumor vs adj. nt",
  SP_T_vs_SP_N = "Sporadic: Tumor vs adj. nt",
  FA_N_vs_SP_N = "FA vs Sporadic (adj. nt)"
)
label_for_B <- function(comparison, nes) {
  mapply(function(cmp, n) { d <- direction_labels_B[[cmp]]; unname(if (n > 0) d["pos"] else d["neg"]) }, comparison, nes)
}
display_for_B <- function(comparison) unname(comparison_display_B[comparison])
block_order_B <- c("FA_T_vs_FA_N", "SP_T_vs_SP_N", "FA_N_vs_SP_N")

banded_forest_plot_B <- function(data, value_col, size_col, label_col, title, subtitle, size_name) {
  data <- data %>%
    mutate(comparison = factor(comparison, levels = block_order_B)) %>%
    arrange(comparison, .data[[value_col]]) %>%
    mutate(row_label = paste0(.data[[label_col]], "  \u2014  ", display_for_B(comparison)),
           row_label = factor(row_label, levels = unique(row_label)))

  rle_blocks   <- rle(as.character(data$comparison))
  block_bounds <- cumsum(rle_blocks$lengths)
  n_blocks     <- length(block_bounds)

  band_df <- tibble(ymin = c(0.5, head(block_bounds, -1) + 0.5), ymax = block_bounds + 0.5,
                    shade = rep_len(c(TRUE, FALSE), n_blocks))
  divider_y <- if (n_blocks > 1) head(block_bounds, -1) + 0.5 else numeric(0)

  dir_color_vec <- data %>%
    distinct(direction, .data[[value_col]]) %>%
    mutate(col = ifelse(.data[[value_col]] > 0, col_fa_B, col_sp_B)) %>%
    distinct(direction, col) %>%
    { setNames(.$col, .$direction) }

  band_layer <- if (any(band_df$shade)) {
    geom_rect(data = subset(band_df, shade), aes(ymin = ymin, ymax = ymax), xmin = -Inf, xmax = Inf,
              fill = col_fa_B, alpha = 0.06, inherit.aes = FALSE)
  } else NULL
  divider_layer <- if (length(divider_y) > 0) geom_hline(yintercept = divider_y, linetype = "dotted", color = "grey40") else NULL

  ggplot(data, aes(x = .data[[value_col]], y = row_label)) +
    band_layer + divider_layer +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
    geom_segment(aes(x = 0, xend = .data[[value_col]], yend = row_label), color = "grey82", linewidth = 0.6) +
    geom_point(aes(size = .data[[size_col]], fill = direction), shape = 21, color = "black", stroke = 0.5) +
    scale_fill_manual(values = dir_color_vec, name = "Direction") +
    scale_size_continuous(name = size_name, range = c(1, 3.2)) +
    scale_x_continuous(expand = expansion(mult = 0.18)) +
    labs(title = title, subtitle = subtitle, x = "NES", y = NULL) +
    theme_nature(11) + theme(legend.position = "right")
}

#-- Section 3: restrict to requested programmes ------------------------------
emt_adh_sig_B <- fg_all_B %>%
  filter(grepl(emt_adh_pat_B, pathway), padj < padj_cutoff_B) %>%
  mutate(pw_label = tidy_name_B(pathway), programme = assign_programme_emt_B(pw_label),
         neglog_padj = -log10(pmax(padj, .Machine$double.xmin))) %>%
  filter(programme %in% PROGRAMMES_REQUESTED_B) %>%
  mutate(direction = label_for_B(comparison, NES))
write_csv(as.data.frame(emt_adh_sig_B %>% select(-leadingEdge)), file.path(out_dir_B, "emt_adhesion_programme_membership_by_tissue.csv"))

programme_summary_B <- emt_adh_sig_B %>%
  group_by(comparison, programme) %>%
  summarise(n_pathways = n(), NES_mean = weighted.mean(NES, w = neglog_padj, na.rm = TRUE),
            padj_min = min(padj, na.rm = TRUE), neglog_padj_max = max(neglog_padj, na.rm = TRUE), .groups = "drop") %>%
  mutate(direction = label_for_B(comparison, NES_mean), comparison_display = display_for_B(comparison))
write_csv(programme_summary_B, file.path(out_dir_B, "emt_adhesion_programme_summary_by_tissue.csv"))

#-- Section 4: style decision (runtime, not hard-coded) ----------------------
n_programmes_affected_B <- n_distinct(programme_summary_B$programme)

if (nrow(programme_summary_B) == 0) {
  message("No requested EMT/adhesion programme reached padj < ", padj_cutoff_B, " in ANY of the 3 contrasts - nothing to plot.")
} else if (n_programmes_affected_B <= 1) {
  the_programme_B <- unique(programme_summary_B$programme)[1]
  style1_data_B <- tibble(comparison = block_order_B) %>%
    left_join(programme_summary_B %>% filter(programme == the_programme_B), by = "comparison") %>%
    mutate(programme = the_programme_B,
           NES_mean = ifelse(is.na(NES_mean), 0, NES_mean),
           padj_min = ifelse(is.na(padj_min), 1, padj_min),
           neglog_padj_max = ifelse(is.na(neglog_padj_max), 0, neglog_padj_max),
           sig = padj_min < padj_cutoff_B,
           comparison_label = factor(display_for_B(comparison), levels = rev(display_for_B(block_order_B))))

  p_style1_B <- ggplot(style1_data_B, aes(x = NES_mean, y = comparison_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(data = subset(style1_data_B, sig), aes(size = neglog_padj_max), color = col_fa_B, alpha = 0.9) +
    geom_point(data = subset(style1_data_B, !sig), aes(size = neglog_padj_max), shape = 21, color = col_fa_B, fill = NA, stroke = 1.2) +
    geom_text(aes(label = ifelse(sig | padj_min < 1, sprintf("padj=%.3f", padj_min), "n.s.")), hjust = -0.25, size = 3.8) +
    scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(4, 14)) +
    scale_x_continuous(expand = expansion(mult = c(0.15, 0.45))) +
    labs(x = paste0("NES (", the_programme_B, ")"), y = NULL,
         title = paste0(the_programme_B, ": across tissue/cohort contrasts"),
         subtitle = "Filled = padj < 0.05; hollow = not significant") +
    theme_nature(11) + theme(panel.grid.minor = element_blank())

  stash_plot(p_style1_B, "emt_adhesion_by_tissue_style1_single_programme")
  ggsave(file.path(out_dir_B, "emt_adhesion_by_tissue_style1_single_programme.pdf"), p_style1_B, width = 7.5, height = 3.2)
} else {
  p_style2_B <- banded_forest_plot_B(
    programme_summary_B, value_col = "NES_mean", size_col = "neglog_padj_max", label_col = "programme",
    title = "EMT / adhesion programmes across tissue & cohort contrasts",
    subtitle = paste0("Blocks (top to bottom of each present block): FA tumor vs adj.nt | ",
                      "Sporadic tumor vs adj.nt | FA vs Sporadic (adj.nt); ranked by NES within block"),
    size_name = expression(-log[10]~"(min FDR)")
  ) + labs(x = "Weighted mean NES")

  stash_plot(p_style2_B, "emt_adhesion_by_tissue_style2_multi_programme")
  ggsave(file.path(out_dir_B, "emt_adhesion_by_tissue_style2_multi_programme.pdf"), p_style2_B,
         width = 7.5, height = 1 + nrow(programme_summary_B) * 0.5)
}

#-- Section 5: uncollapsed individual-pathway plots --------------------------
plot_uncollapsed_pathways_B <- function(programme_name, stash_id, plot_title) {
  d <- emt_adh_sig_B %>% filter(programme == programme_name)
  if (nrow(d) == 0) {
    message("Uncollapsed pathway plot for '", programme_name, "': nothing to plot.")
    return(invisible(NULL))
  }
  p <- banded_forest_plot_B(
    d, value_col = "NES", size_col = "neglog_padj", label_col = "pw_label",
    title = plot_title,
    subtitle = "Each row = one individual published pathway in one contrast (not collapsed to a programme average)",
    size_name = expression(-log[10]~"(padj)")
  )
  stash_plot(p, stash_id)
  ggsave(file.path(out_dir_B, paste0(stash_id, ".pdf")), p, width = 8, height = 1 + nrow(d) * 0.5)
  invisible(p)
}
plot_uncollapsed_pathways_B("EMT programme", "emt_adhesion_by_tissue_emt_uncollapsed_pathways",
                            "EMT: individual pathways across tissue & cohort contrasts")
plot_uncollapsed_pathways_B("General cell-cell adhesion", "emt_adhesion_by_tissue_cell_cell_adhesion_uncollapsed_pathways",
                            "Cell-cell adhesion: individual pathways across tissue & cohort contrasts")

#-- Section 6: direct FA_T_vs_SP_T comparison (reuses 04's broad screen) ----
direct_fgsea_path_B <- file.path(OUT_DIR, "FA_vs_SP_tumor", "gsea",
                            "fgsea_FA_SCC_vs_sporadic_SCC_ALL.csv")
direct_fgsea_B <- as.data.frame(read_csv(direct_fgsea_path_B, show_col_types = FALSE))

ADH_LEUKOCYTE_CORE_B <- c("GOBP_LEUKOCYTE_CELL_CELL_ADHESION",
                         "GOBP_NEGATIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION",
                         "GOBP_POSITIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION")
ADH_LEUKOCYTE_VASCULAR_B <- c("GOBP_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL",
                             "GOBP_POSITIVE_REGULATION_OF_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL",
                             "GOBP_REGULATION_OF_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL")
ADH_STRUCTURAL_B <- c(
  "GOBP_ADHERENS_JUNCTION_ASSEMBLY", "GOBP_ADHERENS_JUNCTION_ORGANIZATION",
  "GOBP_BICELLULAR_TIGHT_JUNCTION_ASSEMBLY", "GOBP_CALCIUM_DEPENDENT_CELL_CELL_ADHESION",
  "GOBP_CELL_CELL_ADHESION_MEDIATED_BY_CADHERIN", "GOBP_CELL_CELL_ADHESION_MEDIATED_BY_INTEGRIN",
  "GOBP_CELL_CELL_JUNCTION_ASSEMBLY", "GOBP_CELL_CELL_JUNCTION_MAINTENANCE",
  "GOBP_CELL_CELL_JUNCTION_ORGANIZATION", "GOBP_CELL_JUNCTION_ASSEMBLY",
  "GOBP_CELL_JUNCTION_DISASSEMBLY", "GOBP_CELL_JUNCTION_MAINTENANCE",
  "GOBP_CELL_SUBSTRATE_ADHESION", "GOBP_DESMOSOME_ORGANIZATION",
  "GOBP_EPITHELIAL_CELL_CELL_ADHESION", "GOBP_HETEROPHILIC_CELL_CELL_ADHESION",
  "GOBP_HETEROTYPIC_CELL_CELL_ADHESION", "GOBP_HOMOPHILIC_CELL_CELL_ADHESION",
  "GOBP_HOMOTYPIC_CELL_CELL_ADHESION", "GOBP_NEGATIVE_REGULATION_OF_CELL_JUNCTION_ASSEMBLY",
  "GOBP_NEGATIVE_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_NEGATIVE_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_NEGATIVE_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_POSITIVE_REGULATION_OF_CELL_JUNCTION_ASSEMBLY",
  "GOBP_POSITIVE_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_PROTEIN_LOCALIZATION_TO_CELL_CELL_JUNCTION", "GOBP_PROTEIN_LOCALIZATION_TO_CELL_JUNCTION",
  "GOBP_REGULATION_OF_BICELLULAR_TIGHT_JUNCTION_ASSEMBLY",
  "GOBP_REGULATION_OF_CELL_CELL_ADHESION_MEDIATED_BY_CADHERIN",
  "GOBP_REGULATION_OF_CELL_CELL_ADHESION_MEDIATED_BY_INTEGRIN",
  "GOBP_REGULATION_OF_CELL_JUNCTION_ASSEMBLY", "GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_REGULATION_OF_HETEROTYPIC_CELL_CELL_ADHESION", "GOBP_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING", "GOBP_TIGHT_JUNCTION_ORGANIZATION",
  "GOCC_ADHERENS_JUNCTION", "GOCC_CATENIN_COMPLEX", "GOCC_CELL_CELL_JUNCTION",
  "GOCC_DESMOSOME", "GOCC_TIGHT_JUNCTION", "HALLMARK_APICAL_JUNCTION"
)
direct_emt_pat_B <- "EPITHELIAL_MESENCHYMAL"

direct_emt_all_B <- direct_fgsea_B %>% filter(grepl(direct_emt_pat_B, pathway))
direct_adh_with_immune_B <- direct_fgsea_B %>% filter(pathway %in% c(ADH_STRUCTURAL_B, ADH_LEUKOCYTE_CORE_B, ADH_LEUKOCYTE_VASCULAR_B))
direct_adh_without_immune_B <- direct_fgsea_B %>% filter(pathway %in% ADH_STRUCTURAL_B)

write_csv(direct_emt_all_B, file.path(out_dir_B, "direct_FA_T_vs_SP_T_EMT_all_pathways.csv"))
write_csv(direct_adh_with_immune_B, file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_with_immune_all_pathways.csv"))
write_csv(direct_adh_without_immune_B, file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_without_immune_all_pathways.csv"))

direct_pathway_forest_plot_B <- function(data, title, subtitle) {
  if (nrow(data) == 0) { message("'", title, "': no pathways to plot - skipping."); return(invisible(NULL)) }
  data <- data %>%
    mutate(pw_label = tidy_name_B(pathway),
           direction = ifelse(NES > 0, "Higher in FA-SCC", "Higher in sporadic SCC"),
           sig = padj < padj_cutoff_B, neglog_padj = -log10(pmax(padj, .Machine$double.xmin))) %>%
    arrange(NES) %>%
    mutate(pw_label = factor(pw_label, levels = unique(pw_label)))

  dir_fill <- c("Higher in FA-SCC" = col_fa_B, "Higher in sporadic SCC" = col_sp_B)

  ggplot(data, aes(x = NES, y = pw_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
    geom_segment(aes(x = 0, xend = NES, yend = pw_label), color = "grey82", linewidth = 0.6) +
    geom_point(data = subset(data, sig), aes(size = neglog_padj, fill = direction), shape = 21, color = "black", stroke = 0.5) +
    geom_point(data = subset(data, !sig), aes(size = neglog_padj, color = direction), shape = 21, fill = NA, stroke = 1.2) +
    scale_fill_manual(values = dir_fill, name = "Direction") +
    scale_color_manual(values = dir_fill, name = "Direction", guide = "none") +
    scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(1, 3.5)) +
    scale_x_continuous(expand = expansion(mult = 0.18)) +
    labs(title = title, subtitle = subtitle, x = "NES (direct FA-SCC vs sporadic SCC comparison)", y = NULL) +
    theme_nature(11) + theme(legend.position = "right")
}

p_direct_emt_all_B <- direct_pathway_forest_plot_B(direct_emt_all_B,
  "EMT: original gene set(s), direct FA-SCC vs sporadic SCC comparison",
  "All matching pathways regardless of significance; filled = padj < 0.05")
if (!is.null(p_direct_emt_all_B)) {
  stash_plot(p_direct_emt_all_B, "direct_FA_T_vs_SP_T_EMT_all_pathways")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_EMT_all_pathways.pdf"), p_direct_emt_all_B, width = 8, height = 1 + nrow(direct_emt_all_B) * 0.5)
}

p_direct_emt_sig_B <- direct_pathway_forest_plot_B(direct_emt_all_B %>% filter(padj < padj_cutoff_B),
  "EMT: original gene set(s), direct FA-SCC vs sporadic SCC comparison",
  paste0("Only pathways passing padj < ", padj_cutoff_B))
if (!is.null(p_direct_emt_sig_B)) {
  stash_plot(p_direct_emt_sig_B, "direct_FA_T_vs_SP_T_EMT_sig_only")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_EMT_sig_only.pdf"), p_direct_emt_sig_B,
         width = 8, height = 1 + sum(direct_emt_all_B$padj < padj_cutoff_B) * 0.5)
}

p_direct_adh_immune_all_B <- direct_pathway_forest_plot_B(direct_adh_with_immune_B,
  "Cell adhesion (incl. immune/leukocyte): original gene set names",
  "Direct FA-SCC vs sporadic SCC comparison; all matching pathways regardless of significance; filled = padj < 0.05")
if (!is.null(p_direct_adh_immune_all_B)) {
  stash_plot(p_direct_adh_immune_all_B, "direct_FA_T_vs_SP_T_adhesion_with_immune_all")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_with_immune_all.pdf"), p_direct_adh_immune_all_B,
         width = 9, height = 1 + nrow(direct_adh_with_immune_B) * 0.32)
}

p_direct_adh_immune_sig_B <- direct_pathway_forest_plot_B(direct_adh_with_immune_B %>% filter(padj < padj_cutoff_B),
  "Cell adhesion (incl. immune/leukocyte): original gene set names",
  paste0("Direct FA-SCC vs sporadic SCC comparison; only pathways passing padj < ", padj_cutoff_B))
if (!is.null(p_direct_adh_immune_sig_B)) {
  stash_plot(p_direct_adh_immune_sig_B, "direct_FA_T_vs_SP_T_adhesion_with_immune_sig_only")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_with_immune_sig_only.pdf"), p_direct_adh_immune_sig_B,
         width = 9, height = 1 + sum(direct_adh_with_immune_B$padj < padj_cutoff_B) * 0.4)
}

p_direct_adh_clean_all_B <- direct_pathway_forest_plot_B(direct_adh_without_immune_B,
  "Cell adhesion (structural only, immune/leukocyte excluded): original gene set names",
  "Direct FA-SCC vs sporadic SCC comparison; all matching pathways regardless of significance; filled = padj < 0.05")
if (!is.null(p_direct_adh_clean_all_B)) {
  stash_plot(p_direct_adh_clean_all_B, "direct_FA_T_vs_SP_T_adhesion_without_immune_all")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_without_immune_all.pdf"), p_direct_adh_clean_all_B,
         width = 9, height = 1 + nrow(direct_adh_without_immune_B) * 0.32)
}

# NOTE: as of the real data this was checked against (2026-09-29), ZERO
# structural adhesion pathways reach padj<0.05 in the direct comparison - so
# this plot is EXPECTED to print a "nothing to plot" message and produce
# nothing. Kept in (not hard-coded away) so it auto-populates if a future
# re-run of 04 changes that.
p_direct_adh_clean_sig_B <- direct_pathway_forest_plot_B(direct_adh_without_immune_B %>% filter(padj < padj_cutoff_B),
  "Cell adhesion (structural only, immune/leukocyte excluded): original gene set names",
  paste0("Direct FA-SCC vs sporadic SCC comparison; only pathways passing padj < ", padj_cutoff_B))
if (!is.null(p_direct_adh_clean_sig_B)) {
  stash_plot(p_direct_adh_clean_sig_B, "direct_FA_T_vs_SP_T_adhesion_without_immune_sig_only")
  ggsave(file.path(out_dir_B, "direct_FA_T_vs_SP_T_adhesion_without_immune_sig_only.pdf"), p_direct_adh_clean_sig_B,
         width = 9, height = 1 + sum(direct_adh_without_immune_B$padj < padj_cutoff_B) * 0.4)
}

#-- Section 7: aldehyde / translational-control / RQC broad screen ----------
# Writes fgsea_FA_T_vs_FA_N_BROAD_ALL.csv / fgsea_SP_T_vs_SP_N_BROAD_ALL.csv,
# which Section C below depends on.
sub_col_broad7_B <- intersect(c("gs_subcollection", "gs_subcat"), colnames(m_all_B))[1]
gobp_full_broad7_B <- m_all_B[m_all_B[[cat_col_B]] == "C5" & grepl("^GOBP", m_all_B$gs_name), ]
cp_broad7_B <- m_all_B[m_all_B[[cat_col_B]] == "C2" &
                       grepl("CP:KEGG|CP:REACTOME|CP:WIKIPATHWAYS|^CP$", m_all_B[[sub_col_broad7_B]]), ]
sel_broad7_B <- bind_rows(hall_B, gobp_full_broad7_B, cp_broad7_B)
pathways_broad7_B <- lapply(split(sel_broad7_B[[sym_col_B]], sel_broad7_B$gs_name), unique)

run_gsea_broad7_B <- function(csv_file, comparison_label) {
  ranks <- get_ranks_B(csv_file)
  set.seed(42)
  fg <- fgseaMultilevel(pathways = pathways_broad7_B, stats = ranks, minSize = 10, maxSize = 500, eps = 0.0, BPPARAM = SerialParam())
  fg$comparison <- comparison_label
  as_tibble(fg)
}

fg_broad_fa_t_vs_fa_n_B <- run_gsea_broad7_B("FA_T_vs_FA_N_annotated.csv", "FA_T_vs_FA_N")
fg_broad_sp_t_vs_sp_n_B <- run_gsea_broad7_B("SP_T_vs_SP_N_annotated.csv", "SP_T_vs_SP_N")

fg_broad_fa_t_vs_fa_n_out_B <- fg_broad_fa_t_vs_fa_n_B
fg_broad_fa_t_vs_fa_n_out_B$leadingEdge <- vapply(fg_broad_fa_t_vs_fa_n_out_B$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_broad_fa_t_vs_fa_n_out_B), file.path(out_dir_B, "fgsea_FA_T_vs_FA_N_BROAD_ALL.csv"))

fg_broad_sp_t_vs_sp_n_out_B <- fg_broad_sp_t_vs_sp_n_B
fg_broad_sp_t_vs_sp_n_out_B$leadingEdge <- vapply(fg_broad_sp_t_vs_sp_n_out_B$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_broad_sp_t_vs_sp_n_out_B), file.path(out_dir_B, "fgsea_SP_T_vs_SP_N_BROAD_ALL.csv"))

fg_broad_both7_B <- bind_rows(fg_broad_fa_t_vs_fa_n_B, fg_broad_sp_t_vs_sp_n_B)

build_by_tissue_barplot_B <- function(fg_broad_both, pattern, title, csv_name, stash_id) {
  terms_by_tissue <- fg_broad_both %>%
    filter(str_detect(pathway, regex(pattern, ignore_case = TRUE))) %>%
    mutate(
      pw_label = tidy_name_B(pathway),
      resolved = !is.na(padj),
      neglog_padj = ifelse(resolved, -log10(pmax(padj, .Machine$double.xmin)), NA_real_),
      plot_col_val = ifelse(resolved, neglog_padj, 0),
      direction = case_when(
        !resolved ~ "fgsea did not converge",
        comparison == "FA_T_vs_FA_N" & NES >  0 ~ "Higher in FA tumor",
        comparison == "FA_T_vs_FA_N" & NES <= 0 ~ "Higher in FA adj. nt",
        comparison == "SP_T_vs_SP_N" & NES >  0 ~ "Higher in sporadic tumor",
        comparison == "SP_T_vs_SP_N" & NES <= 0 ~ "Higher in sporadic adj. nt",
        TRUE ~ NA_character_
      ),
      label_text = ifelse(resolved, sprintf("padj=%.3f  NES=%+.2f", padj, NES), "fgsea: did not converge (NA)")
    )

  write_csv(terms_by_tissue, file.path(out_dir_B, csv_name))
  if (nrow(terms_by_tissue) == 0) { message("  '", title, "': no matching pathways - skipping bar graph."); return(invisible(terms_by_tissue)) }

  p <- ggplot(terms_by_tissue, aes(x = plot_col_val, y = reorder(pw_label, plot_col_val))) +
    geom_col(aes(fill = direction), color = "black", linewidth = 0.3, width = 0.65) +
    geom_vline(xintercept = -log10(padj_cutoff_B), linetype = "dashed", color = "grey40") +
    geom_text(aes(label = label_text), hjust = -0.05, size = 3) +
    facet_wrap(~comparison, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c("Higher in FA tumor" = col_fa_B, "Higher in FA adj. nt" = "grey70",
                                 "Higher in sporadic tumor" = col_sp_B, "Higher in sporadic adj. nt" = "grey70",
                                 "fgsea did not converge" = "grey30"), name = "Direction") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
    labs(title = title, subtitle = "Tissue-trajectory contrasts (tumor vs own adjacent-normal), broad/untargeted GSEA screen",
         x = expression(-log[10] ~ "(padj)"), y = NULL) +
    theme_nature(11) + theme(legend.position = "right")

  stash_plot(p, stash_id)
  ggsave(file.path(out_dir_B, paste0(stash_id, ".pdf")), p, width = 9, height = 2 + nrow(terms_by_tissue) * 0.35)
  invisible(terms_by_tissue)
}

aldehyde_terms_by_tissue_B <- build_by_tissue_barplot_B(
  fg_broad_both7_B, "ALDEHYDE", "Aldehyde-metabolism GO Biological Process terms",
  "aldehyde_machinery_by_tissue.csv", "aldehyde_machinery_by_tissue_barplot"
)
translational_control_terms_by_tissue_B <- build_by_tissue_barplot_B(
  fg_broad_both7_B, "REGULATION_OF_TRANSLATION|REGULATION_OF_CYTOPLASMIC_TRANSLATION",
  "Translational control (regulation of translation) GO terms",
  "translational_control_by_tissue.csv", "translational_control_by_tissue_barplot"
)
rqc_terms_by_tissue_B <- build_by_tissue_barplot_B(
  fg_broad_both7_B,
  paste0("RESCUE_OF_STALLED_RIBOSOME|RIBOSOME_ASSOCIATED|RIBOSOME_QUALITY_CONTROL|",
         "RIBOSOME_DISASSEMBLY|QUALITY_CONTROL_FOR_MISFOLDED_OR_INCOMPLETELY_SYNTHESIZED"),
  "Ribosome-associated quality control (RQC) GO/Reactome terms",
  "rqc_by_tissue.csv", "rqc_by_tissue_barplot"
)


# =============================================================================
# SECTION C: gsea_proteasomal_degradation_DUB_pathways_FA_vs_SP.R, ported in
# full. Reads Section B's BROAD_ALL.csv outputs - no new fgsea run.
# =============================================================================

broad_dir_C <- out_dir_B
out_dir_C   <- broad_dir_C

target_pathways_C <- c(
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "KEGG_PROTEASOME",
  "GOBP_PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS",
  "REACTOME_DEUBIQUITINATION",
  "GOBP_PROTEIN_K48_LINKED_DEUBIQUITINATION"
)
pathway_label_C <- function(x) {
  x <- gsub("^(HALLMARK_|KEGG_|GOBP_|REACTOME_)", "", x)
  x <- gsub("_", " ", x)
  tools::toTitleCase(tolower(x))
}

fa_file_C <- file.path(broad_dir_C, "fgsea_FA_T_vs_FA_N_BROAD_ALL.csv")
sp_file_C <- file.path(broad_dir_C, "fgsea_SP_T_vs_SP_N_BROAD_ALL.csv")
if (!file.exists(fa_file_C) || !file.exists(sp_file_C)) {
  stop("Broad fgsea screen not found - Section B above must run first in this same script.")
}

fa_broad_C <- read_csv(fa_file_C, show_col_types = FALSE) %>% mutate(comparison = "FA_T_vs_FA_N")
sp_broad_C <- read_csv(sp_file_C, show_col_types = FALSE) %>% mutate(comparison = "SP_T_vs_SP_N")

missing_fa_C <- setdiff(target_pathways_C, fa_broad_C$pathway)
missing_sp_C <- setdiff(target_pathways_C, sp_broad_C$pathway)
if (length(missing_fa_C) > 0 || length(missing_sp_C) > 0) {
  stop("Target pathway(s) missing from the broad screen - check exact MSigDB names.\n",
       "Missing in FA file: ", paste(missing_fa_C, collapse = ", "), "\n",
       "Missing in SP file: ", paste(missing_sp_C, collapse = ", "))
}

dub_df_C <- bind_rows(fa_broad_C, sp_broad_C) %>%
  filter(pathway %in% target_pathways_C) %>%
  mutate(
    pw_label = factor(pathway_label_C(pathway), levels = pathway_label_C(target_pathways_C)),
    cohort = if_else(comparison == "FA_T_vs_FA_N", "FA", "Sporadic"),
    resolved = !is.na(padj),
    neglog_padj = -log10(pmax(padj, .Machine$double.xmin)),
    plot_col_val = ifelse(resolved, neglog_padj, 0),
    direction = case_when(
      !resolved ~ "fgsea did not converge",
      cohort == "FA"       & NES > 0  ~ "Higher in FA tumor",
      cohort == "FA"       & NES <= 0 ~ "Higher in FA adj. nt",
      cohort == "Sporadic" & NES > 0  ~ "Higher in sporadic tumor",
      cohort == "Sporadic" & NES <= 0 ~ "Higher in sporadic adj. nt"
    ),
    label_text = ifelse(resolved, sprintf("padj=%.3g  NES=%+.2f", padj, NES), "fgsea: did not converge (NA)")
  )

write_csv(dub_df_C %>% select(pathway, pw_label, comparison, cohort, pval, padj, NES, size, resolved, direction, label_text),
          file.path(out_dir_C, "proteasomal_degradation_DUB_pathways_by_tissue.csv"))

col_fa_C <- "#800080"
col_sp_C <- "#A0A0A4"

p_dub_pathway_bar_C <- ggplot(dub_df_C, aes(x = plot_col_val, y = pw_label, fill = cohort)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = label_text), position = position_dodge(width = 0.7), hjust = -0.05, size = 3.2) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("FA" = col_fa_C, "Sporadic" = col_sp_C)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.55))) +
  theme_nature(base_size = 13) + theme(plot.title = element_text(face = "bold")) +
  labs(title = "Proteasomal degradation / deubiquitination pathways: tumor vs adj. nt",
       subtitle = "Dashed line = padj 0.05; bars at 0 mark fgsea non-convergence (NA)",
       x = expression(-log[10] ~ "(padj)"), y = NULL, fill = "Cohort")
stash_plot(p_dub_pathway_bar_C, "dub_pathway_gsea_barplot_proteasomal_deubiquitination")

p_dub_pathway_dot_C <- ggplot(dub_df_C, aes(x = NES, y = pw_label, color = cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(data = subset(dub_df_C, resolved), aes(size = neglog_padj), alpha = 0.9, position = position_dodge(width = 0.5)) +
  geom_point(data = subset(dub_df_C, !resolved), size = 4, shape = 4, color = "grey30", position = position_dodge(width = 0.5)) +
  geom_text(aes(label = label_text), position = position_dodge(width = 0.5), hjust = -0.12, size = 3.0, show.legend = FALSE) +
  scale_color_manual(values = c("FA" = col_fa_C, "Sporadic" = col_sp_C)) +
  scale_size_continuous(name = expression(-log[10] ~ "(padj)"), range = c(2, 8)) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.6))) +
  theme_nature(base_size = 13) + theme(plot.title = element_text(face = "bold")) +
  labs(title = "Proteasomal degradation / deubiquitination pathways: NES, tumor vs adj. nt",
       x = "NES (tumor vs adjacent-normal)", y = NULL, color = "Cohort")
stash_plot(p_dub_pathway_dot_C, "dub_pathway_gsea_dotplot_proteasomal_deubiquitination")


# =============================================================================
# SECTION D: protein_level_heatmaps_USP28_EGFR.R, ported in full.
# PER-SAMPLE (not group-mean-collapsed) heatmaps - see "TWO USP28/EGFR
# HEATMAP GRANULARITIES" in the header.
# =============================================================================

out_dir_D <- file.path(base_dir6, "protein_heatmaps")
dir.create(out_dir_D, recursive = TRUE, showWarnings = FALSE)

expr_mat_all_D <- as.matrix(read.csv(file.path(base_dir6, "expr_mat_all.csv"), row.names = 1, check.names = FALSE))
sample_info_D  <- read.csv(file.path(base_dir6, "sample_info_all.csv"), check.names = FALSE) %>%
  mutate(tissue_type = trimws(tissue_type))
ann_D <- read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv")) %>% clean_names()

expr_gene_df_D <- expr_mat_all_D %>% as.data.frame() %>% rownames_to_column("protein_ids") %>%
  left_join(ann_D %>% dplyr::select(protein_ids, genes), by = "protein_ids") %>%
  filter(!is.na(genes)) %>%
  group_by(genes) %>% summarise(across(where(is.numeric), mean), .groups = "drop")
expr_gene_D <- as.matrix(expr_gene_df_D[, -1]); rownames(expr_gene_D) <- expr_gene_df_D$genes
storage.mode(expr_gene_D) <- "numeric"

sample_info_D <- sample_info_D[match(colnames(expr_gene_D), sample_info_D$sample_id), ]
stopifnot(all(sample_info_D$sample_id == colnames(expr_gene_D)))

annotation_col_D <- data.frame(
  Tissue = factor(sample_info_D$tissue_type, levels = c("adj. nt", "tumor")),
  Cohort = factor(sample_info_D$tumor_classification, levels = c("sporadic", "fa"))
)
rownames(annotation_col_D) <- sample_info_D$sample_id
ann_colors_D <- list(Tissue = c("adj. nt" = "#DCC9A3", "tumor" = "#CB4154"), Cohort = c("fa" = "#800080", "sporadic" = "#A0A0A4"))

col_order_D <- order(
  factor(sample_info_D$tumor_classification, levels = c("fa", "sporadic")),
  factor(sample_info_D$tissue_type, levels = c("adj. nt", "tumor"))
)

make_protein_heatmap_D <- function(genes, main_title, fname, fontsize = 10) {
  genes_present <- intersect(genes, rownames(expr_gene_D))
  missing <- setdiff(genes, rownames(expr_gene_D))
  if (length(missing) > 0) message("[", fname, "] not detected in this mass spec dataset: ", paste(missing, collapse = ", "))

  mat <- expr_gene_D[genes_present, colnames(expr_gene_D)[col_order_D], drop = FALSE]
  mat_z <- t(scale(t(mat)))
  rownames(mat_z) <- genes_present

  p <- pheatmap(
    mat_z, cluster_cols = FALSE, cluster_rows = TRUE,
    clustering_distance_rows = "correlation", clustering_method = "complete",
    annotation_col = annotation_col_D[colnames(expr_gene_D)[col_order_D], , drop = FALSE],
    annotation_colors = ann_colors_D, show_rownames = TRUE, show_colnames = TRUE,
    fontsize = fontsize, color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100), main = main_title
  )
  ggsave(filename = file.path(out_dir_D, paste0(fname, ".pdf")), plot = p, device = grDevices::cairo_pdf,
         width = 9, height = max(4, 0.35 * length(genes_present) + 3), dpi = 300)
  invisible(p)
}

usp28_raw_D <- read_excel(here("data", "USP28substrates.xlsx"))$gene
alias_D <- c(FBW7 = "FBXW7", Claspin = "CLSPN", KDM1a = "KDM1A", `HIF-1a` = "HIF1A", Mast1 = "MASTL", PPAR = "PPARG")
usp28_genes_D <- unname(ifelse(usp28_raw_D %in% names(alias_D), alias_D[usp28_raw_D], usp28_raw_D))

make_protein_heatmap_D(usp28_genes_D,
  "USP28 substrate protein levels\n(FA SCC / FA adj.nt / Sporadic SCC / Sporadic adj.nt)",
  "heatmap_USP28_substrates")

egfr_panel_D <- c("EGFR", "ERBB2", "ERBB3", "ERBB4", "SHC1", "SOS1", "GAB1", "HRAS", "NRAS", "RAF1",
                  "MAP2K1", "MAP2K2", "MAPK3", "MAPK1", "PIK3CA", "PIK3CB", "AKT1", "AKT2",
                  "STAT3", "STAT1", "PLCG1", "PRKCA", "CBL", "SPRY2", "SPRY4")

make_protein_heatmap_D(egfr_panel_D,
  "EGFR/RAS-MAPK/PI3K-AKT pathway - TOTAL protein levels\n(no phospho/PTM data - abundance only, not pathway activity)",
  "heatmap_EGFR_pathway_proteins")


# =============================================================================
# SECTION E: ddr_lineage_usp28_downstream_analyses.R sections 2-6.
# group_mean_heatmap()/dot_plot_summary() helpers, gene panels, USP28/EGFR/
# lineage/ALDH heatmaps+dot-plots, per-DDR-sub-pathway heatmaps+dot-plots.
# Writes to ddr_lineage_usp28_downstream/ (shared with 05's Section J).
# =============================================================================

group_mean_heatmap_E <- function(genes, main_title, fname) {
  genes_present <- intersect(genes, rownames(expr_gene6))
  missing <- setdiff(genes, rownames(expr_gene6))
  if (length(missing)) message("[", fname, "] not detected: ", paste(missing, collapse = ", "))
  if (length(genes_present) < 2) { message("too few genes - skipping ", fname); return(invisible(NULL)) }

  mat <- expr_gene6[genes_present, , drop = FALSE]
  z <- t(scale(t(mat)))
  grp <- sample_info6$group[match(colnames(z), sample_info6$sample_id)]
  z_group <- sapply(split(seq_along(grp), grp), function(idx) rowMeans(z[, idx, drop = FALSE]))
  z_group <- z_group[, c("FA SCC", "FA adj. nt", "Sporadic SCC", "Sporadic adj. nt")]

  p <- pheatmap(
    z_group, cluster_rows = TRUE, cluster_cols = TRUE,
    clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean", clustering_method = "complete",
    color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100),
    fontsize = NATURE_BASE_PT, main = main_title, silent = TRUE
  )
  ggsave(file.path(out_dir_ddr6, paste0(fname, "_nature.pdf")), plot = p, device = grDevices::cairo_pdf,
         width = mm(NATURE_SINGLE_COL_MM), height = mm(max(60, 6 * length(genes_present) + 40)), dpi = 600)
  invisible(p)
}

comp_labels_E <- c(FA_T_vs_FA_N = "FA SCC vs FA adj.nt", SP_T_vs_SP_N = "Sporadic SCC vs Sp. adj.nt",
                   DeltaDelta = "Interaction (FA vs Sp.)", FA_T_vs_SP_T = "FA SCC vs Sp. SCC (direct)")

dot_plot_summary_E <- function(stat_tab, comparisons, main_title, fname) {
  df <- stat_tab %>%
    dplyr::select(protein, matches(paste0("_(", paste(comparisons, collapse = "|"), ")$"))) %>%
    pivot_longer(-protein, names_to = c(".value", "comparison"), names_pattern = "(logFC|adj.P.Val)_(.*)") %>%
    mutate(comparison = factor(comp_labels_E[comparison], levels = unname(comp_labels_E[comparisons])),
           protein = factor(protein, levels = rev(unique(protein))),
           neglog10adjP = -log10(pmax(adj.P.Val, 1e-30)), sig = adj.P.Val < 0.05)

  p <- ggplot(df, aes(x = comparison, y = protein, size = neglog10adjP, fill = logFC, color = sig)) +
    geom_point(shape = 21, stroke = 0.4) +
    scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0) +
    scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "grey80"), guide = "none") +
    scale_size_continuous(range = c(0.6, 4), name = "-log10(adj.P)") +
    labs(title = main_title, x = NULL, y = NULL) +
    theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_nature_figure(p, file.path(out_dir_ddr6, paste0(fname, "_nature.pdf")),
                      target_width_mm = NATURE_DOUBLE_COL_MM * 0.55,
                      target_height_mm = min(NATURE_MAX_HEIGHT_MM, 25 + 4.5 * nlevels(df$protein)))
  invisible(p)
}

usp28_raw_E <- readxl::read_excel(here("data", "USP28substrates.xlsx"))$gene
usp28_alias_E <- c(FBW7 = "FBXW7", Claspin = "CLSPN", KDM1a = "KDM1A", `HIF-1a` = "HIF1A", Mast1 = "MASTL", PPAR = "PPARG")
USP28_SUBSTRATES_E <- unname(ifelse(usp28_raw_E %in% names(usp28_alias_E), usp28_alias_E[usp28_raw_E], usp28_raw_E))

EGFR_PANEL_E <- c("EGFR","ERBB2","ERBB3","ERBB4","SHC1","SOS1","GAB1","HRAS","NRAS","RAF1",
                 "MAP2K1","MAP2K2","MAPK3","MAPK1","PIK3CA","PIK3CB","AKT1","AKT2",
                 "STAT3","STAT1","PLCG1","PRKCA","CBL","SPRY2","SPRY4")

LINEAGE_CATEGORIES_E <- list(
  `Basal/progenitor`           = c("KRT5","KRT14","KRT15","TP63","ITGA6","ITGB4","COL17A1"),
  `Spinous (early diff.)`      = c("KRT1","KRT10","KRT4","KRT13"),
  `Cornified (terminal diff.)` = c("IVL","FLG","LOR","SPRR1A","SPRR1B","SPRR3","TGM1","TGM3","CDSN","DSC1")
)
LINEAGE_PANEL_E <- unlist(LINEAGE_CATEGORIES_E, use.names = FALSE)
LINEAGE_CAT_COLORS_E <- c(`Basal/progenitor` = "#D55E00", `Spinous (early diff.)` = "#009E73", `Cornified (terminal diff.)` = "#0072B2")

IMMUNE_MARKERS_E <- c("PTPRC","LCP1","CORO1A","CD3D","CD3E","CD2","CD8A","CD4",
                     "CD19","MS4A1","CD68","CD163","ITGAM","CD14","NCAM1","HLA-DRA","HLA-DRB1")
STROMAL_MARKERS_E <- c("COL1A1","COL1A2","COL3A1","COL6A1","DCN","LUM","POSTN","FAP",
                      "PDGFRB","TAGLN","MYH11","PECAM1","VWF","CDH5","CD34","VIM","S100A4","THY1","FN1")

LINEAGE_CATEGORIES_EXTENDED_E <- list(
  `Basal/progenitor (epithelial)` = LINEAGE_CATEGORIES_E[["Basal/progenitor"]],
  `Spinous (epithelial)`          = LINEAGE_CATEGORIES_E[["Spinous (early diff.)"]],
  `Cornified (epithelial)`        = LINEAGE_CATEGORIES_E[["Cornified (terminal diff.)"]],
  Immune  = IMMUNE_MARKERS_E,
  Stromal = STROMAL_MARKERS_E
)
LINEAGE_CAT_COLORS_EXTENDED_E <- c(
  `Basal/progenitor (epithelial)` = "#252525", `Spinous (epithelial)` = "#737373",
  `Cornified (epithelial)` = "#bdbdbd", Immune = "#D55E00", Stromal = "#0072B2"
)

ALDH_PANEL_E <- c(
  "ALDH1A1","ALDH1A2","ALDH1A3","ALDH1B1","ALDH1L1","ALDH1L2",
  "ALDH2","ALDH3A1","ALDH3A2","ALDH3B1","ALDH3B2","ALDH4A1",
  "ALDH5A1","ALDH6A1","ALDH7A1","ALDH8A1","ALDH9A1","ALDH16A1","ALDH18A1"
)

DDR_PANELS_E <- list(
  FA_ICL_repair = c("FANCA","FANCB","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCI","FANCL",
                     "FANCM","FAAP24","FAAP100","UBE2T","BRCA2","BRCA1","PALB2","RAD51C","XRCC2",
                     "SLX4","ERCC4","REV1","RMI1","RMI2","BLM","TOP3A","FAN1"),
  Homologous_recombination = c("BRCA1","BRCA2","PALB2","RAD51","RAD51B","RAD51C","RAD51D","RAD52",
                                 "RAD54L","XRCC2","XRCC3","MRE11","RAD50","NBN","BRIP1","ATM","ATR",
                                 "TOPBP1","RPA1","RPA2","RPA3","BARD1"),
  NHEJ = c("XRCC5","XRCC6","PRKDC","LIG4","XRCC4","NHEJ1","POLL","POLM","DCLRE1C"),
  Nucleotide_excision_repair = c("XPA","XPC","ERCC1","ERCC2","ERCC3","ERCC4","ERCC5","RPA1","RPA2",
                                   "DDB1","DDB2","RAD23A","RAD23B","CETN2","POLE","LIG1","CCNH","GTF2H1"),
  Base_excision_repair = c("OGG1","XRCC1","POLB","LIG3","APEX1","PARP1","PARP2","MUTYH","NEIL1",
                             "NEIL2","FEN1","PCNA","NTHL1"),
  Mismatch_repair = c("MLH1","MSH2","MSH3","MSH6","PMS2","PMS1","MLH3","EXO1","RFC1","RPA1"),
  Translesion_synthesis = c("POLH","POLI","POLK","REV1","REV3L","POLD3","UBE2N","RAD18","PCNA","MAD2L2"),
  Checkpoint_damage_response = c("ATM","ATR","CHEK1","CHEK2","TP53","MDC1","TP53BP1","H2AFX","CLSPN","RPA1")
)

# Section G's GSVA heatmap (Figure 3-17 panel D) uses these 6 official KEGG
# DDR pathways instead of DDR_PANELS_E above, so it matches the same gene
# panels as Figure 3-17 panels A-C (script 12) - DDR_PANELS_E itself is kept
# only for Section 6's separate protein-level per-sub-pathway heatmaps.
KEGG_BER_G <- c(
  "PARP2","PARP3","HMGB1P1","POLD3","PARP1","PARP4","FEN1","SMUG1","NEIL2","APEX2",
  "POLL","HMGB1","APEX1","LIG1","LIG3","MPG","MUTYH","NTHL1","OGG1","PCNA",
  "POLE3","POLB","POLD1","POLD2","POLE","POLE2","NEIL3","POLE4","POLD4","HMGB1P40",
  "TDG","UNG","XRCC1","NEIL1","MBD4"
)
KEGG_NER_G <- c(
  "CDK7","CETN2","POLD3","ERCC8","DDB1","DDB2","ERCC1","ERCC2","ERCC3","ERCC4",
  "ERCC5","ERCC6","GTF2H1","GTF2H2","GTF2H3","GTF2H4","RPA4","LIG1","GTF2H5","MNAT1",
  "PCNA","POLE3","POLD1","POLD2","POLE","POLE2","POLE4","POLD4","RAD23A","RAD23B",
  "RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","XPA","XPC",
  "CUL4B","CUL4A","CCNH","RBX1"
)
KEGG_MMR_G <- c(
  "POLD3","MLH3","MSH6","RPA4","LIG1","MLH1","MSH2","MSH3","PCNA","PMS2",
  "POLD1","POLD2","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2",
  "RPA3","SSBP1","EXO1"
)
KEGG_HR_G <- c(
  "RAD50","POLD3","EME1","RAD54B","RPA4","MRE11","NBN","POLD1","POLD2","POLD4",
  "RAD51","RAD51C","RAD51B","RAD51D","RAD52","RPA1","RPA2","RPA3","BLM","SSBP1",
  "BRCA2","TOP3A","XRCC2","XRCC3","SEM1","MUS81","RAD54L","TOP3B"
)
KEGG_NHEJ_G <- c(
  "RAD50","DNTT","FEN1","XRCC6","POLL","POLM","LIG4","MRE11","PRKDC","DCLRE1C",
  "XRCC4","XRCC5","NHEJ1"
)
KEGG_FA_G <- c(
  "CENPS-CORT","POLI","RMI2","EME1","EME2","CENPX","ERCC1","ERCC4","FANCA","FANCC",
  "FANCD2","FANCE","FANCB","FANCF","FANCG","FAN1","UBE2T","RPA4","HES1","POLN",
  "CENPS","MLH1","POLK","REV1","PMS2","POLH","ATR","SLX1A","FANCL","FANCI",
  "WDR48","FANCM","RAD51","RAD51C","REV3L","RPA1","RPA2","RPA3","BLM","BRCA1",
  "BRCA2","TOP3A","USP1","SLX1B","PALB2","RMI1","MUS81","FAAP100","BRIP1","ATRIP",
  "SLX4","TOP3B","FAAP24","TELO2"
)
KEGG_DDR_PANELS_G <- list(
  `Base excision repair (KEGG)`       = KEGG_BER_G,
  `Nucleotide excision repair (KEGG)` = KEGG_NER_G,
  `Mismatch repair (KEGG)`            = KEGG_MMR_G,
  `Homologous recombination (KEGG)`   = KEGG_HR_G,
  `Non-homologous end joining (KEGG)` = KEGG_NHEJ_G,
  `Fanconi anemia pathway (KEGG)`     = KEGG_FA_G
)

#-- Section 5: USP28 substrates + EGFR + lineage -----------------------------
group_mean_heatmap_E(USP28_SUBSTRATES_E, "USP28 substrates - group means", "heatmap_USP28_substrates")
group_mean_heatmap_E(EGFR_PANEL_E, "EGFR pathway (total protein) - group means", "heatmap_EGFR_pathway")
group_mean_heatmap_E(LINEAGE_PANEL_E, "Squamous lineage markers (independently curated)", "heatmap_lineage_markers")

stat_usp28_E <- build_stat_table6(USP28_SUBSTRATES_E)
write_csv(stat_usp28_E, file.path(out_dir_ddr6, "USP28_substrates_stat_table.csv"))
dot_plot_summary_E(stat_usp28_E, c("FA_T_vs_FA_N","SP_T_vs_SP_N","DeltaDelta","FA_T_vs_SP_T"), "USP28 substrates", "dotplot_USP28_substrates")

stat_lineage_E <- build_stat_table6(LINEAGE_PANEL_E)
write_csv(stat_lineage_E, file.path(out_dir_ddr6, "lineage_markers_stat_table.csv"))
dot_plot_summary_E(stat_lineage_E, c("FA_T_vs_FA_N","SP_T_vs_SP_N","DeltaDelta","FA_T_vs_SP_T"), "Lineage markers", "dotplot_lineage_markers")

#-- Section 5b: ALDH family ---------------------------------------------------
group_mean_heatmap_E(ALDH_PANEL_E, "Aldehyde dehydrogenase (ALDH) family - group means", "heatmap_ALDH_family")

stat_aldh_E <- build_stat_table6(ALDH_PANEL_E)
write_csv(stat_aldh_E, file.path(out_dir_ddr6, "ALDH_family_stat_table.csv"))
dot_plot_summary_E(stat_aldh_E, c("FA_T_vs_FA_N","SP_T_vs_SP_N","DeltaDelta","FA_T_vs_SP_T"),
                   "ALDH family (aldehyde dehydrogenases)", "dotplot_ALDH_family")

#-- Section 6: per-DDR-sub-pathway heatmaps + dot-plots + summary -----------
ddr_summary_E <- list()
for (nm in names(DDR_PANELS_E)) {
  genes <- DDR_PANELS_E[[nm]]
  stat <- build_stat_table6(genes)
  write_csv(stat, file.path(out_dir_ddr6, paste0("DDR_", nm, "_stat_table.csv")))
  detected <- genes[genes %in% rownames(expr_gene6)]
  if (length(detected) >= 2) {
    group_mean_heatmap_E(detected, paste0(gsub("_", " ", nm), " - protein levels"), paste0("heatmap_DDR_", nm))
    dot_plot_summary_E(stat, c("FA_T_vs_FA_N","SP_T_vs_SP_N","DeltaDelta","FA_T_vs_SP_T"), gsub("_", " ", nm), paste0("dotplot_DDR_", nm))
  }
  ddr_summary_E[[nm]] <- data.frame(
    panel = nm, n_detected = length(detected),
    mean_logFC_FA_T_vs_FA_N = mean(stat$logFC_FA_T_vs_FA_N[stat$protein %in% detected], na.rm = TRUE),
    mean_logFC_SP_T_vs_SP_N = mean(stat$logFC_SP_T_vs_SP_N[stat$protein %in% detected], na.rm = TRUE),
    mean_logFC_DeltaDelta   = mean(stat$logFC_DeltaDelta[stat$protein %in% detected], na.rm = TRUE),
    mean_logFC_FA_T_vs_SP_T = mean(stat$logFC_FA_T_vs_SP_T[stat$protein %in% detected], na.rm = TRUE)
  )
}
ddr_summary_df_E <- bind_rows(ddr_summary_E)
write_csv(ddr_summary_df_E, file.path(out_dir_ddr6, "DDR_panel_level_summary.csv"))


# =============================================================================
# SECTION F: ddr_lineage sections 8/8b - lineage-colored volcano plots.
# =============================================================================

lineage_volcano_F <- function(contrast_name, title, fname, categories = LINEAGE_CATEGORIES_E,
                              cat_colors = LINEAGE_CAT_COLORS_E, legend_name = "Lineage marker",
                              pval_cutoff = 0.05, logfc_cutoff = 1) {
  df <- contrast_tabs6[[contrast_name]] %>%
    filter(!is.na(logFC), !is.na(adj.P.Val)) %>%
    mutate(neglog10adjP = -log10(pmax(adj.P.Val, 1e-30)))

  gene2cat <- stack(categories) %>% rename(protein = values, category = ind)
  df <- df %>% left_join(gene2cat, by = "protein") %>% mutate(category = as.character(category))
  bg <- df %>% filter(is.na(category))
  fg <- df %>% filter(!is.na(category))

  x_lo <- min(fg$logFC, -logfc_cutoff); x_hi <- max(fg$logFC, logfc_cutoff)
  x_span <- max(x_hi - x_lo, 1)
  zxlim <- c(x_lo - 0.25 * x_span, x_hi + 0.25 * x_span)
  y_hi <- max(fg$neglog10adjP, -log10(pval_cutoff))
  zylim <- c(-0.05 * y_hi, y_hi * 1.35)

  base_layers <- function(show_labels) {
    list(
      geom_point(data = bg, aes(logFC, neglog10adjP), color = "grey85", size = 0.4, alpha = 0.6),
      geom_point(data = fg, aes(logFC, neglog10adjP, fill = category), shape = 21, size = 2, color = "black", stroke = 0.25),
      if (show_labels) geom_text_repel(data = fg, aes(logFC, neglog10adjP, label = protein),
                       size = NATURE_LABEL_MM * 1.05, max.overlaps = Inf, box.padding = 0.5,
                       point.padding = 0.25, min.segment.length = 0, force = 4, force_pull = 0.5,
                       max.iter = 20000, max.time = 2, segment.size = 0.2, segment.alpha = 0.6, seed = 42),
      geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey50"),
      geom_hline(yintercept = -log10(pval_cutoff), linetype = "dashed", color = "grey50"),
      scale_fill_manual(values = cat_colors, na.translate = FALSE, name = legend_name)
    )
  }

  p_main <- ggplot() + base_layers(show_labels = FALSE) +
    annotate("rect", xmin = zxlim[1], xmax = zxlim[2], ymin = zylim[1], ymax = zylim[2],
             fill = NA, color = "grey40", linetype = "dashed", linewidth = 0.3) +
    labs(title = "Full proteome", x = "logFC (tumor vs adj.nt)", y = "-log10(adj. P value)") +
    theme_bw() + theme(legend.position = "none")

  p_zoom <- ggplot() + base_layers(show_labels = TRUE) +
    coord_cartesian(xlim = zxlim, ylim = zylim) +
    labs(title = "Zoom: lineage markers", x = "logFC (tumor vs adj.nt)", y = NULL) +
    theme_bw() + theme(legend.position = "bottom")

  p <- (p_main | p_zoom) + plot_annotation(title = title, theme = theme(plot.title = element_text(hjust = 0.5)))
  save_nature_figure(p, file.path(out_dir_ddr6, paste0(fname, "_nature.pdf")),
                      target_width_mm = NATURE_DOUBLE_COL_MM, target_height_mm = 110)
  invisible(p)
}

lineage_volcano_F("FA_T_vs_FA_N", "FA SCC vs FA adj.nt \u2013 lineage markers", "volcano_lineage_FA_SCC_vs_FA_adjnt")
lineage_volcano_F("SP_T_vs_SP_N", "Sporadic SCC vs Sporadic adj.nt \u2013 lineage markers", "volcano_lineage_Sporadic_SCC_vs_Sporadic_adjnt")

lineage_volcano_F("FA_T_vs_FA_N", "FA SCC vs FA adj.nt \u2013 epithelial / immune / stromal markers",
                 "volcano_lineage_epithelial_immune_stromal_FA_SCC_vs_FA_adjnt",
                 categories = LINEAGE_CATEGORIES_EXTENDED_E, cat_colors = LINEAGE_CAT_COLORS_EXTENDED_E,
                 legend_name = "Lineage / compartment")
lineage_volcano_F("SP_T_vs_SP_N", "Sporadic SCC vs Sporadic adj.nt \u2013 epithelial / immune / stromal markers",
                 "volcano_lineage_epithelial_immune_stromal_Sporadic_SCC_vs_Sporadic_adjnt",
                 categories = LINEAGE_CATEGORIES_EXTENDED_E, cat_colors = LINEAGE_CAT_COLORS_EXTENDED_E,
                 legend_name = "Lineage / compartment")

stat_immune_stromal_F <- build_stat_table6(c(IMMUNE_MARKERS_E, STROMAL_MARKERS_E))
write_csv(stat_immune_stromal_F, file.path(out_dir_ddr6, "immune_stromal_markers_stat_table.csv"))


# =============================================================================
# SECTION G: ddr_lineage sections 9/9a/9b - DDR-specific GSVA options.
# Depends on Section A's gsva_shared_tumour_programme.csv and on 05's
# gsva_scores_allsamples.csv (both in dd_dir6).
# =============================================================================

core_shared_G <- read_csv(file.path(dd_dir6, "gsva_shared_tumour_programme.csv"), show_col_types = FALSE) %>%
  arrange(desc(abs(logFC_combined)))
gsva_mat_G <- as.matrix(read.csv(file.path(dd_dir6, "gsva_scores_allsamples.csv"), row.names = 1, check.names = FALSE))

# BUGFIX (not a verbatim-port deviation by choice - see header "BUGFIX IN
# SECTION G"): gsva_scores_allsamples.csv's columns are "display_id" strings
# ("FA-1_adj.nt" = coalesce(new_code, sample_id) + "_" + tissue_type, the
# same formula Section A uses to build its own display_id), not raw
# sample_id values. The original ddr_lineage_usp28_downstream_analyses.R's
# own section 9 (otherwise ported verbatim here) assumed colnames(gsva_mat)
# WAS sample_id and indexed expr_gene / matched sample_info by it directly -
# that's what crashes at expr_gene6[, colnames(gsva_mat_G)] ("Indizierung
# ausserhalb der Grenzen") and would otherwise silently return all-NA
# annotation/group lookups further down. Fixed by building the same
# display_id <-> sample_id mapping Section A already uses, so expr_gene6
# can be indexed by the real sample_id and the result renamed back to
# display_id - keeping ddr_gsva_mat_G's columns consistent with gsva_mat_G
# for the rbind() in the top5/7/10/15/20 heatmaps further down.
sample_info_G_map <- read.csv(file.path(base_dir6, "sample_info_all.csv"), check.names = FALSE) %>%
  mutate(tissue_type = case_when(
    tissue_type == "tumor" ~ "tumor",
    tissue_type %in% c("adj. nt", "adj_nt", "adj.nt") ~ "adj.nt",
    TRUE ~ as.character(tissue_type)
  )) %>%
  mutate(display_id = make.unique(paste0(coalesce(new_code, sample_id), "_", tissue_type)),
         group = case_when(
           tumor_classification == "fa"       & tissue_type == "tumor"  ~ "FA SCC",
           tumor_classification == "fa"       & tissue_type == "adj.nt" ~ "FA adj. nt",
           tumor_classification == "sporadic" & tissue_type == "tumor"  ~ "Sporadic SCC",
           TRUE ~ "Sporadic adj. nt"
         ))
sample_info_G_map <- sample_info_G_map[match(colnames(gsva_mat_G), sample_info_G_map$display_id), ]
stopifnot(all(sample_info_G_map$display_id == colnames(gsva_mat_G)))

ddr_gene_sets_G <- lapply(KEGG_DDR_PANELS_G, function(g) intersect(g, rownames(expr_gene6)))
ddr_gene_sets_G <- ddr_gene_sets_G[lengths(ddr_gene_sets_G) >= 3]
expr_gene6_for_ddr_G <- expr_gene6[, sample_info_G_map$sample_id, drop = FALSE]
colnames(expr_gene6_for_ddr_G) <- sample_info_G_map$display_id
ddr_gsva_mat_G <- gsva(gsvaParam(expr_gene6_for_ddr_G, ddr_gene_sets_G, kcdf = "Gaussian"))

gsva_sample_info_G <- sample_info_G_map
annotation_col_G <- data.frame(Cohort = factor(gsva_sample_info_G$tumor_classification), Tissue = factor(gsva_sample_info_G$tissue_type))
rownames(annotation_col_G) <- colnames(gsva_mat_G)
ann_colors_G <- list(Tissue = c("adj.nt" = "#DCC9A3", "tumor" = "#CB4154"), Cohort = c("fa" = "#800080", "sporadic" = "#A0A0A4"))

#-- 9a: standalone DDR-only GSVA heatmap, fully unsupervised -----------------
ddr_sc_G <- t(scale(t(ddr_gsva_mat_G)))
p_ddr_alone_G <- pheatmap(
  ddr_sc_G, annotation_col = annotation_col_G, annotation_colors = ann_colors_G,
  cluster_rows = TRUE, cluster_cols = TRUE,
  clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean", clustering_method = "complete",
  show_rownames = TRUE, show_colnames = TRUE, fontsize = NATURE_BASE_PT, silent = TRUE,
  main = "GSVA - DNA-repair pathways (6 official KEGG sets)"
)
ggsave(file.path(out_dir_ddr6, "gsva_DDR_pathways_alone_nature.pdf"),
       plot = p_ddr_alone_G, device = grDevices::cairo_pdf, width = mm(NATURE_SINGLE_COL_MM * 1.5), height = mm(70), dpi = 600)
write_csv(as.data.frame(ddr_gsva_mat_G) %>% rownames_to_column("pathway"), file.path(out_dir_ddr6, "gsva_DDR_pathways_alone_scores.csv"))
# Also stash under the pipeline-wide figure_cache (same cache_dir as every
# other script's stash_plot() calls) so figure_3-17_ddr.R can load this
# panel (Figure 3-17 panel D) without re-sourcing this whole script.
stash_plot(p_ddr_alone_G, "ddr_gsva_pathways_alone")

#-- 9b: same DDR-only GSVA scores, collapsed to 4 group-mean columns --------
z_ddr_G <- t(scale(t(ddr_gsva_mat_G)))
grp_ddr_G <- sample_info_G_map$group[match(colnames(z_ddr_G), sample_info_G_map$display_id)]  # BUGFIX: see note above sample_info_G_map (colnames here are display_id, not sample_id)
z_ddr_group_G <- sapply(split(seq_along(grp_ddr_G), grp_ddr_G), function(idx) rowMeans(z_ddr_G[, idx, drop = FALSE]))
z_ddr_group_G <- z_ddr_group_G[, c("FA SCC", "FA adj. nt", "Sporadic SCC", "Sporadic adj. nt")]

p_ddr_4groups_G <- pheatmap(
  z_ddr_group_G, cluster_rows = TRUE, cluster_cols = TRUE,
  clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean", clustering_method = "complete",
  color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100),
  fontsize = NATURE_BASE_PT, main = "GSVA - DNA-repair pathways (6 official KEGG sets), group means", silent = TRUE
)
ggsave(file.path(out_dir_ddr6, "gsva_DDR_pathways_alone_4groups_nature.pdf"),
       plot = p_ddr_4groups_G, device = grDevices::cairo_pdf,
       width = mm(NATURE_SINGLE_COL_MM), height = mm(max(60, 6 * nrow(z_ddr_group_G) + 40)), dpi = 600)
write.csv(z_ddr_group_G, file.path(out_dir_ddr6, "gsva_DDR_pathways_alone_4group_means.csv"))

#-- 9: original top5/7/10/15/20 shared-programme Hallmark selections, DDR
#   sub-pathways added on top as extra rows, both axes unsupervised ---------
render_gsva_option2_heatmap_G <- function(n_top) {
  top_hallmarks <- core_shared_G %>% slice_head(n = n_top) %>% pull(pathway)
  sel_mat <- rbind(gsva_mat_G[top_hallmarks, , drop = FALSE], ddr_gsva_mat_G)
  sel_sc <- t(scale(t(sel_mat)))
  rownames(sel_sc) <- gsub("HALLMARK_", "", rownames(sel_sc))

  p <- pheatmap(
    sel_sc, annotation_col = annotation_col_G, annotation_colors = ann_colors_G,
    cluster_rows = TRUE, cluster_cols = TRUE,
    clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean", clustering_method = "complete",
    show_rownames = TRUE, show_colnames = TRUE, fontsize = NATURE_BASE_PT, silent = TRUE,
    main = paste0("Top ", n_top, " shared programme + DNA-repair pathways (KEGG)")
  )
  ggsave(file.path(out_dir_ddr6, paste0("gsva_option2_top", n_top, "_nature.pdf")),
         plot = p, device = grDevices::cairo_pdf, width = mm(NATURE_DOUBLE_COL_MM), height = mm(80 + 4 * nrow(sel_sc)), dpi = 600)
  invisible(p)
}
invisible(lapply(c(20, 15, 10, 7, 5), render_gsva_option2_heatmap_G))


# =============================================================================
# SECTION H: targeted desmosome/junction vs leukocyte-adhesion GSEA - NOT a
# port of an original script. Added at Viola's request (chat, 2026-10-16) to
# follow up two things raised in that conversation:
#  (1) her self-curated data/cell_adhesion.csv (used by script 05 Section E's
#      protein-level "cell adhesion protein" counts) includes the leukocyte
#      integrins ITGAL/ITGAM/ITGAX/ITGAD/ITGB2 (LFA-1/Mac-1/p150,95) alongside
#      genuine desmosomal/cadherin/claudin proteins, unfiltered - so that
#      count can be partly driven by immune infiltration rather than purely
#      epithelial junction biology;
#  (2) Ruiz-Torres et al. (Wells lab), "Inherited DNA Repair Defects Disrupt
#      the Structure and Function of Human Skin", Cell Stem Cell 2020;
#      28(3):424-435 found FEWER desmosomes per keratinocyte by electron
#      microscopy in FA patient skin vs controls (n=9 vs 4, P<0.0001),
#      reproduced in FA-iPSC-derived skin rafts and FANCD2-knockdown
#      keratinocyte rafts, plus reduced hemidesmosomes at the basement
#      membrane - using EM/DSP-immunofluorescence, not proteomics.
#
# This section tests 4 PUBLISHED MSigDB/GO gene sets - not a self-curated
# list - split into genuine epithelial junction/EMT-adhesion biology
# (GOCC_DESMOSOME, GOBP_ADHERENS_JUNCTION_ORGANIZATION, HALLMARK_EPITHELIAL_
# MESENCHYMAL_TRANSITION) vs the explicit leukocyte-adhesion comparator
# (GOBP_LEUKOCYTE_CELL_CELL_ADHESION), across all 3 of FA_T_vs_SP_T,
# FA_N_vs_SP_N and the DeltaDelta interaction term, at both pathway
# (fgseaMultilevel, same ranking convention as Section B's get_ranks_B: rank
# = sign(logFC) * -log10(P.Value)) and protein level.
#
# NOTE: GOCC_DESMOSOME is already one of the ~40 pathways inside Section B's
# own ADH_STRUCTURAL_B list (used for the direct FA_T_vs_SP_T "with/without
# immune" breakdown) and the GOBP/GOCC regex (emt_adh_pat_B) that feeds
# fg_all_B for the 3 tissue contrasts - so its fgsea NES/padj may already be
# sitting in fgsea_emt_adhesion_by_tissue_ALL.csv / the direct broad screen.
# BUT "Desmosomal adhesion" is its own programme bucket in Section B's
# assign_programme_emt_B() and is NOT one of the 3 buckets Section B actually
# reports on (PROGRAMMES_REQUESTED_B = EMT / Adherens junction-cadherin /
# General cell-cell adhesion) - so a real desmosome-specific signal there
# would currently be silently dropped from every Section B plot and from
# the Fig. 2g "no EMT/adhesion signal" manuscript statement for FA_N_vs_SP_N.
# This section exists specifically to surface that signal on its own rather
# than leave it folded into (or excluded from) a broader composite category.
#
# A preliminary, from-scratch (no fgsea/msigdbr - no package-registry network
# access in that session) Python reimplementation in chat found, on the same
# 3 contrasts: GOCC_DESMOSOME NES +1.63 (padj 0.025, up) and HALLMARK_EMT NES
# +1.57 (padj 0.006, up) in FA_T_vs_SP_T, vs GOBP_LEUKOCYTE_CELL_CELL_ADHESION
# NES -1.44 (padj 0.008, down) in the same contrast; GOCC_DESMOSOME NES -1.69
# (padj 0.012, down) in FA_N_vs_SP_N; GOCC_DESMOSOME NES +1.78 (padj 0.005,
# up) in the interaction term. The Python EMT NES (+1.57) landed close to
# this manuscript's own already-reported EMT NES (+1.50) for FA_T_vs_SP_T -
# a reassuring sanity check - but those are approximate, homebrew-GSEA
# numbers on a plain-logFC ranking, not this section's real fgseaMultilevel
# output on the sign(logFC)*-log10(P.Value) ranking the rest of the pipeline
# uses - expect them to be in the same ballpark, not identical.
# =============================================================================

library(dplyr); library(readr); library(tidyr); library(tibble)
library(ggplot2); library(stringr); library(here)
library(msigdbr); library(fgsea); library(BiocParallel)

base_dir_H <- OUT_DIR
sp_dir_H   <- file.path(base_dir_H, "single_proteins")
out_dir_H  <- file.path(base_dir_H, "desmosome_junction_vs_leukocyte_adhesion")
dir.create(out_dir_H, recursive = TRUE, showWarnings = FALSE)

CONTRASTS_H <- c("FA_T_vs_SP_T", "FA_N_vs_SP_N", "DeltaDelta")
CONTRAST_LABEL_H <- c(
  FA_T_vs_SP_T = "FA-SCC vs sporadic-SCC",
  FA_N_vs_SP_N = "FA-epithelium vs sporadic-epithelium",
  DeltaDelta   = "Interaction (FA vs SP, T-vs-N effect)"
)
contrast_tabs_H <- lapply(CONTRASTS_H, function(nm) {
  read_csv(file.path(sp_dir_H, paste0(nm, "_annotated.csv")), show_col_types = FALSE)
})
names(contrast_tabs_H) <- CONTRASTS_H

# --- the 4 targeted MSigDB/GO gene sets (exact names, not a keyword regex) --
GENE_SET_NAMES_H <- c("GOCC_DESMOSOME", "GOBP_ADHERENS_JUNCTION_ORGANIZATION",
                      "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                      "GOBP_LEUKOCYTE_CELL_CELL_ADHESION")
GENE_SET_LABEL_H <- c(
  GOCC_DESMOSOME = "Desmosome (GO:CC)",
  GOBP_ADHERENS_JUNCTION_ORGANIZATION = "Adherens junction org. (GO:BP)",
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT (Hallmark)",
  GOBP_LEUKOCYTE_CELL_CELL_ADHESION = "Leukocyte cell-cell adhesion (GO:BP)"
)
JUNCTION_SETS_H  <- c("GOCC_DESMOSOME", "GOBP_ADHERENS_JUNCTION_ORGANIZATION",
                      "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
LEUKOCYTE_SETS_H <- c("GOBP_LEUKOCYTE_CELL_CELL_ADHESION")

m_all_H   <- msigdbr::msigdbr(species = "Homo sapiens")
cat_col_H <- intersect(c("gs_collection", "gs_cat"), colnames(m_all_H))[1]
sym_col_H <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all_H))[1]
sel_H     <- m_all_H[m_all_H$gs_name %in% GENE_SET_NAMES_H, ]
pathways_H <- lapply(split(sel_H[[sym_col_H]], sel_H$gs_name), unique)
missing_sets_H <- setdiff(GENE_SET_NAMES_H, names(pathways_H))
if (length(missing_sets_H) > 0) {
  warning("Gene set(s) not found in this msigdbr version/install: ", paste(missing_sets_H, collapse = ", "))
}
message("Gene set sizes (msigdbr, this install): ",
        paste(sprintf("%s=%d", names(pathways_H), lengths(pathways_H)), collapse = ", "))

# --- ranking: identical convention to Section B's get_ranks_B --------------
get_ranks_H <- function(df) {
  rk <- df %>%
    filter(!is.na(protein), protein != "", !is.na(logFC), !is.na(P.Value)) %>%
    mutate(protein = sub(";.*", "", trimws(protein)),
           P.Value = ifelse(is.na(P.Value) | P.Value <= 0, .Machine$double.xmin, P.Value),
           metric  = sign(logFC) * -log10(P.Value)) %>%
    group_by(protein) %>% slice_max(abs(metric), n = 1, with_ties = FALSE) %>% ungroup()
  ranks <- sort(setNames(rk$metric, rk$protein), decreasing = TRUE)
  if (any(duplicated(ranks))) {
    eps <- (max(abs(ranks)) + 1) * 1e-9
    ranks <- sort(ranks - seq_along(ranks) * eps, decreasing = TRUE)
  }
  ranks
}

run_gsea_H <- function(df, comparison_label, minSize = 5, maxSize = 500) {
  ranks <- get_ranks_H(df)
  set.seed(42)
  fg <- fgseaMultilevel(pathways = pathways_H, stats = ranks, minSize = minSize, maxSize = maxSize,
                         eps = 0.0, BPPARAM = SerialParam())
  fg$comparison <- comparison_label
  as_tibble(fg)
}

fg_all_H <- bind_rows(lapply(CONTRASTS_H, function(nm) run_gsea_H(contrast_tabs_H[[nm]], nm)))
fg_all_out_H <- fg_all_H
fg_all_out_H$leadingEdge <- vapply(fg_all_out_H$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_all_out_H), file.path(out_dir_H, "desmosome_junction_vs_leukocyte_gsea_results.csv"))
print(fg_all_out_H %>% select(comparison, pathway, size, ES, NES, pval, padj) %>% arrange(pathway, comparison))

sig_marker_H <- function(padj) {
  case_when(is.na(padj) ~ "", padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "")
}

# --- bar graph ---------------------------------------------------------------
bar_df_H <- fg_all_H %>%
  mutate(comparison = factor(comparison, levels = CONTRASTS_H),
         pathway = factor(pathway, levels = GENE_SET_NAMES_H),
         pw_label = GENE_SET_LABEL_H[as.character(pathway)],
         sig = sig_marker_H(padj))
col_H <- c(FA_T_vs_SP_T = "#800080", FA_N_vs_SP_N = "#2E8B57", DeltaDelta = "#1f78b4")

p_bar_H <- ggplot(bar_df_H, aes(x = pw_label, y = NES, fill = comparison)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65, color = "black", linewidth = 0.3) +
  geom_text(aes(label = paste0(sprintf("%.2f", NES), sig), group = comparison),
            position = position_dodge(width = 0.7), vjust = ifelse(bar_df_H$NES >= 0, -0.4, 1.3),
            size = 2.6, angle = 90) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = col_H, labels = CONTRAST_LABEL_H[levels(bar_df_H$comparison)], name = "Contrast") +
  labs(x = NULL, y = "Normalized Enrichment Score (NES)",
       title = "Cell-cell junction vs leukocyte adhesion GSEA (MSigDB/GO only)",
       subtitle = "fgseaMultilevel, preranked by sign(logFC)*-log10(P.Value)") +
  theme_nature(11) + theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  scale_y_continuous(expand = expansion(mult = 0.25))
stash_plot(p_bar_H, "desmosome_junction_vs_leukocyte_gsea_barplot")
ggsave(file.path(out_dir_H, "desmosome_junction_vs_leukocyte_gsea_barplot.pdf"), p_bar_H, width = 9, height = 6.5)

# --- dot plot ------------------------------------------------------------
dot_df_H <- bar_df_H %>% mutate(neglog_padj = -log10(pmax(padj, 1e-6)))
p_dot_H <- ggplot(dot_df_H, aes(x = comparison, y = pw_label)) +
  geom_point(aes(size = neglog_padj, fill = NES), shape = 21, color = "black", stroke = 0.4) +
  geom_text(aes(label = sprintf("NES=%.2f\npadj=%.3f", NES, padj)), vjust = -1.1, size = 2.2) +
  scale_fill_gradient2(low = "#1f78b4", mid = "white", high = "#b2182b", midpoint = 0, name = "NES") +
  scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(2, 10)) +
  scale_x_discrete(labels = CONTRAST_LABEL_H) +
  labs(x = NULL, y = NULL, title = "Junction vs leukocyte-adhesion GSEA dot plot") +
  theme_nature(11) + theme(axis.text.x = element_text(angle = 15, hjust = 1))
stash_plot(p_dot_H, "desmosome_junction_vs_leukocyte_gsea_dotplot")
ggsave(file.path(out_dir_H, "desmosome_junction_vs_leukocyte_gsea_dotplot.pdf"), p_dot_H, width = 7.5, height = 6)

# --- heatmap ---------------------------------------------------------------
p_heat_H <- ggplot(bar_df_H, aes(x = comparison, y = pw_label, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = paste0(sprintf("%.2f", NES), sig)), size = 3.2,
            color = ifelse(abs(bar_df_H$NES) > 1.2, "white", "black")) +
  scale_fill_gradient2(low = "#1f78b4", mid = "white", high = "#b2182b", midpoint = 0, name = "NES") +
  scale_x_discrete(labels = CONTRAST_LABEL_H) +
  labs(x = NULL, y = NULL, title = "Junction vs leukocyte-adhesion GSEA heatmap (NES)",
       subtitle = "*padj<0.05  **padj<0.01  ***padj<0.001") +
  theme_nature(11) + theme(axis.text.x = element_text(angle = 15, hjust = 1), panel.grid = element_blank())
stash_plot(p_heat_H, "desmosome_junction_vs_leukocyte_gsea_heatmap")
ggsave(file.path(out_dir_H, "desmosome_junction_vs_leukocyte_gsea_heatmap.pdf"), p_heat_H, width = 7.5, height = 6)

# --- protein level: junction-union vs leukocyte genes, all 3 contrasts -----
junction_union_H  <- unique(unlist(pathways_H[intersect(JUNCTION_SETS_H, names(pathways_H))]))
leukocyte_union_H <- unique(unlist(pathways_H[intersect(LEUKOCYTE_SETS_H, names(pathways_H))]))
overlap_H <- intersect(junction_union_H, leukocyte_union_H)
message("junction union: ", length(junction_union_H), " genes; leukocyte union: ",
        length(leukocyte_union_H), " genes; overlap: ", length(overlap_H))

protein_level_H <- bind_rows(lapply(CONTRASTS_H, function(nm) {
  df <- contrast_tabs_H[[nm]] %>% filter(!is.na(logFC), !is.na(protein)) %>%
    arrange(P.Value) %>% distinct(protein, .keep_all = TRUE)
  bind_rows(
    df %>% filter(protein %in% junction_union_H) %>%
      transmute(contrast = nm, category = "Epithelial junction / EMT-adhesion", protein, logFC, P.Value, adj.P.Val),
    df %>% filter(protein %in% leukocyte_union_H) %>%
      transmute(contrast = nm, category = "Leukocyte cell-cell adhesion", protein, logFC, P.Value, adj.P.Val)
  )
}))
write_csv(protein_level_H, file.path(out_dir_H, "desmosome_junction_vs_leukocyte_protein_level.csv"))

protein_heatmap_H <- function(category_name, stash_id, title, n_top = 25) {
  sub <- protein_level_H %>% filter(category == category_name)
  wide <- sub %>% select(contrast, protein, logFC) %>%
    pivot_wider(names_from = contrast, values_from = logFC)
  rank_metric <- apply(as.matrix(wide[, CONTRASTS_H]), 1, function(x) max(abs(x), na.rm = TRUE))
  wide <- wide[order(-rank_metric), ][seq_len(min(n_top, nrow(wide))), ]
  long <- wide %>% pivot_longer(cols = all_of(CONTRASTS_H), names_to = "contrast", values_to = "logFC") %>%
    left_join(sub %>% select(contrast, protein, adj.P.Val), by = c("contrast", "protein")) %>%
    mutate(contrast = factor(contrast, levels = CONTRASTS_H),
           protein = factor(protein, levels = rev(wide$protein)),
           sig = sig_marker_H(adj.P.Val))
  vmax <- max(abs(long$logFC), na.rm = TRUE)
  p <- ggplot(long, aes(x = contrast, y = protein, fill = logFC)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = paste0(sprintf("%.2f", logFC), sig)), size = 2.4,
              color = ifelse(abs(long$logFC) > vmax * 0.55, "white", "black")) +
    scale_fill_gradient2(low = "#1f78b4", mid = "white", high = "#b2182b", midpoint = 0,
                         limits = c(-vmax, vmax), name = "log2FC") +
    scale_x_discrete(labels = CONTRAST_LABEL_H) +
    labs(x = NULL, y = NULL, title = title,
         subtitle = paste0("top ", nrow(wide), " by max |log2FC| across contrasts; *padj<0.05 **padj<0.01 ***padj<0.001")) +
    theme_nature(9) + theme(axis.text.x = element_text(angle = 15, hjust = 1), panel.grid = element_blank())
  stash_plot(p, stash_id)
  ggsave(file.path(out_dir_H, paste0(stash_id, ".pdf")), p, width = 6.5, height = 1.2 + 0.26 * nrow(wide))
  invisible(p)
}
protein_heatmap_H("Epithelial junction / EMT-adhesion", "junction_proteins_heatmap_H",
                   "Epithelial junction / EMT-adhesion proteins\n(desmosome + adherens junction + Hallmark EMT, MSigDB/GO)")
protein_heatmap_H("Leukocyte cell-cell adhesion", "leukocyte_adhesion_proteins_heatmap_H",
                   "Leukocyte cell-cell adhesion proteins (GO:BP)")

message("Section H complete: ", file.path(out_dir_H))

message("06_pathway_level_all_samples.R complete.")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir6, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  file.path(.session_info_dir, "sessionInfo_06_pathway_level_all_samples.txt")
)
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_06_pathway_level_all_samples.txt"))
