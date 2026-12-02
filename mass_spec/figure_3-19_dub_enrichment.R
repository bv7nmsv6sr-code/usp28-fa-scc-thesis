#R script name: figure_3-19_dub_enrichment
# =============================================================================
# FIGURE-ASSEMBLY SCRIPT for Thesis_v102.docx Figure 3-19 ("Deubiquitinases
# are recurrently enriched across both sporadic and FA-SCC"). Five panels,
# all loaded from existing stashes - nothing recomputed or reconstructed in
# this script:
#   (A) GSEA of 5 named gene sets (Hallmark UNFOLDED_PROTEIN_RESPONSE, KEGG
#       PROTEASOME, GOBP PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_
#       CATABOLIC_PROCESS, REACTOME DEUBIQUITINATION, GOBP PROTEIN_K48_
#       LINKED_DEUBIQUITINATION), tumor vs adj.nt, FA and sporadic side by
#       side, with exact padj/NES printed on each bar - matches the thesis
#       body text's own cited numbers (UPR padj 7.11e-7 FA / 5.72e-4
#       sporadic, etc.)
#   (B) DUB volcano (official MSigDB GOMF_DEUBIQUITINASE_ACTIVITY set),
#       FA and sporadic cohorts side by side - USP22/USP39 pass significance
#       in each
#   (C) % of detected DUBs upregulated per cohort (51% of 65 in FA vs 43%
#       of 65 in sporadic)
#   (D) DUB log2FC correlation between cohorts (Spearman rho=0.371,
#       N=65 detected DUBs, same official GOMF set)
#   (E) DUB log2FC dot plot: USP7/USP22/USP28/USP39 (highlighted band, the
#       4 selected for follow-up) + top 10 other upregulated DUBs
#       (OTULIN/VCPIP1 among them)
#
# SOURCES:
#   - Panel A: 06_pathway_level_all_samples.R, Section C (reads Section B's
#     broad fgsea screen) -> stash id dub_pathway_gsea_barplot_
#     proteasomal_deubiquitination
#   - Panels B, D: 12_shared_tumor_response_categorized_volcanoes.R's "dub"
#     panel (same official GOMF_DEUBIQUITINASE_ACTIVITY set cited in the
#     thesis text for panel D) -> volcano_dub_FA_T_vs_FA_N,
#     volcano_dub_SP_T_vs_SP_N, concordance_zoom_dub
#   - Panels C, E: 05_interaction_rewiring_and_cross_cohort_panels.R,
#     Section C (DUB cross-cohort panels, also built on dub_list_official =
#     the same official GOMF set) -> dub_upregulation_proportion_official,
#     dot_plot_selected_DUB_upregulated_only_priority4_plus_top10
#
# DEPENDENCIES (must already have been run):
#   - 06_pathway_level_all_samples.R, through Section C (needs its own
#     Section B broad fgsea screen first - 06 itself stops with a clear
#     message if that hasn't run)
#   - 12_shared_tumor_response_categorized_volcanoes.R
#   - 05_interaction_rewiring_and_cross_cohort_panels.R, through Section C
# =============================================================================

suppressPackageStartupMessages({
  library(patchwork)
  library(here)
})

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).

base_dir19 <- OUT_DIR
out_dir19  <- file.path(base_dir19, "figures_nature")
dir.create(out_dir19, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir19, "figure_cache"))

.require_stash19 <- function(id, produced_by) {
  path <- file.path(getOption("pub_scale.cache_dir"), paste0(id, ".rds"))
  if (!file.exists(path)) {
    stop("Missing stashed plot '", id, "' -> run ", produced_by, " first.", call. = FALSE)
  }
  load_stashed_plot(id)
}

p_A_gsea_bar      <- .require_stash19("dub_pathway_gsea_barplot_proteasomal_deubiquitination", "06_pathway_level_all_samples.R (Section C)")
p_B1_dub_volc_fa  <- .require_stash19("volcano_dub_FA_T_vs_FA_N",  "12_shared_tumor_response_categorized_volcanoes.R")
p_B2_dub_volc_sp  <- .require_stash19("volcano_dub_SP_T_vs_SP_N",  "12_shared_tumor_response_categorized_volcanoes.R")
p_C_dub_prop      <- .require_stash19("dub_upregulation_proportion_official", "05_interaction_rewiring_and_cross_cohort_panels.R (Section C)")
p_D_dub_concord   <- .require_stash19("concordance_zoom_dub", "12_shared_tumor_response_categorized_volcanoes.R")
p_E_dub_dot_top   <- .require_stash19("dot_plot_selected_DUB_upregulated_only_priority4_plus_top10", "05_interaction_rewiring_and_cross_cohort_panels.R (Section C)")

# Panel B is both cohorts' DUB volcano stacked into one labeled panel.
p_B_combined <- (p_B1_dub_volc_fa / p_B2_dub_volc_sp) + plot_layout(guides = "collect")

combined_fig19 <-
  (p_A_gsea_bar) /
  (p_B_combined) /
  (p_C_dub_prop | p_D_dub_concord) /
  (p_E_dub_dot_top) +
  plot_annotation(
    tag_levels = "A",
    title = "Deubiquitinases are recurrently enriched across both sporadic and FA-SCC",
    subtitle = "A: proteasome/DUB pathway GSEA. B: DUB volcanoes (FA, sporadic). C: % DUBs upregulated. D: DUB logFC concordance. E: selected DUB log2FC (USP7/22/28/39 + top 10 others)"
  )

out_path19 <- file.path(out_dir19, "Figure_3-19_dub_enrichment.pdf")
ggsave(out_path19, combined_fig19, device = grDevices::cairo_pdf, width = 180, height = 320, units = "mm", dpi = 600)

message("DONE - figure_3-19_dub_enrichment.R complete. Compiled PDF: ", out_path19)

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir19, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(.session_info_dir, "sessionInfo_figure_3-19_dub_enrichment.txt"))
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_3-19_dub_enrichment.txt"))
