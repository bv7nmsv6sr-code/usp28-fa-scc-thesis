#R script name: figure_3-18_gsva_hallmark_pathways
# =============================================================================
# FIGURE-ASSEMBLY SCRIPT for Thesis_v102.docx Figure 3-18 ("Regulation of
# pathways is dependent on tumor effect and mostly independent on cohort
# effect"):
#   (A) Clustered heatmap of GSVA z-scores for the 20 Hallmark pathways with
#       a significant pooled tumor-vs-adj.nt shift and NO cohort:tissue
#       interaction ("shared tumour programme"); both axes clustered,
#       dendrograms; samples colored by cohort (FA violet / sporadic gray)
#       and tissue (tumor red / adj.nt beige).
#   (B) Volcano of the same limma-on-GSVA-scores model, ALL Hallmark
#       pathways, combined/pooled tumor-vs-adj.nt effect on the x-axis vs
#       FDR - shows where the 20 "shared programme" pathways (highlighted)
#       sit relative to every other tested Hallmark.
#   (C) Cleveland dot plot of exactly those 20 shared-programme Hallmarks,
#       effect size + direction (higher/lower in tumor) + significance -
#       the panel that directly shows the 6 upregulated Hallmarks the text
#       names (UNFOLDED_PROTEIN_RESPONSE, MYC_TARGETS_V2, E2F_TARGETS,
#       G2M_CHECKPOINT, PROTEIN_SECRETION, WNT_BETA_CATENIN_SIGNALING) and
#       KRAS_SIGNALING_DN among the downregulated ones.
#
#
# PANEL A comes from 06's render_gsva_shared_programme_heatmap_A(20) (the
# "Vis 4" focused heatmap, n_top=20) - note core_shared_A already has
# exactly 20 rows passing the significance/no-interaction/effect-size
# filter, so n_top=20 here is not a ranked subset, it IS "the twenty
# Hallmarks" the thesis text names. This function previously only wrote a
# PDF directly; it now also stash_plot()'s under id
# "gsva_vis4_heatmap_shared_top20" (added this session, same pattern as the
# Figure 3-17 panel D fix) so this script can load it without re-sourcing
# 06's ~3000-line script.
#
# DEPENDENCIES (must already have been run):
#   - 06_pathway_level_all_samples.R, through at least Section A (stashes
#     gsva_vis1_shared_programme_dotplot, gsva_vis2_volcano_tissue, and
#     gsva_vis4_heatmap_shared_top20)
# =============================================================================

suppressPackageStartupMessages({
  library(patchwork)
  library(here)
})

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).

base_dir18 <- OUT_DIR
out_dir18  <- file.path(base_dir18, "figures_nature")
dir.create(out_dir18, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir18, "figure_cache"))

.require_stash18 <- function(id, produced_by) {
  path <- file.path(getOption("pub_scale.cache_dir"), paste0(id, ".rds"))
  if (!file.exists(path)) {
    stop("Missing stashed plot '", id, "' -> run ", produced_by, " first.", call. = FALSE)
  }
  load_stashed_plot(id)
}

p_A_gsva_heatmap     <- .require_stash18("gsva_vis4_heatmap_shared_top20",     "06_pathway_level_all_samples.R (Section A)")
p_B_gsva_volcano     <- .require_stash18("gsva_vis2_volcano_tissue",           "06_pathway_level_all_samples.R (Section A)")
p_C_gsva_dotplot     <- .require_stash18("gsva_vis1_shared_programme_dotplot", "06_pathway_level_all_samples.R (Section A)")

# p_A_gsva_heatmap is a pheatmap object (grid grobs, not a ggplot) - wrap it
# via patchwork::wrap_elements() the same way figure_3-17_ddr.R wraps its
# pheatmap panel D.
p_A_wrapped <- patchwork::wrap_elements(full = p_A_gsva_heatmap$gtable)

combined_fig18 <-
  (p_A_wrapped) /
  (p_B_gsva_volcano | p_C_gsva_dotplot) +
  plot_annotation(
    tag_levels = "A",
    title = "Regulation of pathways is dependent on tumor effect and mostly independent on cohort effect",
    subtitle = "A: GSVA z-score heatmap, 20 shared-tumour-programme Hallmarks. B: full Hallmark volcano (pooled tumor effect). C: shared-programme Hallmarks, effect size + direction"
  )

out_path18 <- file.path(out_dir18, "Figure_3-18_gsva_hallmark_pathways.pdf")
ggsave(out_path18, combined_fig18, device = grDevices::cairo_pdf, width = 180, height = 260, units = "mm", dpi = 600)

message("DONE - figure_3-18_gsva_hallmark_pathways.R complete. Compiled PDF: ", out_path18)
message("Panels B/C are not individually captioned in the thesis - see script header for how they were chosen.")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir18, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(.session_info_dir, "sessionInfo_figure_3-18_gsva_hallmark_pathways.txt"))
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_3-18_gsva_hallmark_pathways.txt"))
