#R script name: figure_3-17_ddr
# =============================================================================
# FIGURE-ASSEMBLY SCRIPT for Thesis_v102.docx Figure 3-17 ("FA-SCC and
# sporadic SCC show a concordant upregulation of DNA damage response
# proteins relative to adjacent non-tumor tissue"):
#   (A) FA-SCC volcano, DDR (6 official KEGG sub-pathways: BER/NER/MMR/HR/
#       NHEJ/Fanconi anemia) highlighted, full proteome + zoom
#   (B) Sporadic-SCC volcano, same highlighting
#   (C) Concordance of tumor-vs-adj.nt log2FC between cohorts, DDR proteins
#       highlighted against the full detected proteome
#   (D) Heatmap of mean per-sample GSVA z-scores for the same 6 KEGG DDR
#       pathways across all 21 samples (unsupervised, both axes clustered)
#
# PANELS A-C come straight out of 12_shared_tumor_response_categorized_
# volcanoes.R, which already builds and stash_plot()'s exactly these panels
# under ids volcano_ddr_FA_T_vs_FA_N, volcano_ddr_SP_T_vs_SP_N, and
# concordance_zoom_ddr - loaded here from the shared figure_cache rather
# than recomputed.
#
# PANEL D comes from 06_pathway_level_all_samples.R's Section G (the "9a:
# standalone DDR-only GSVA heatmap, fully unsupervised" panel, p_ddr_alone_G)
# - the SAME 6-KEGG-pathway GSVA computation already fixed this session to
# match panels A-C's gene panels exactly (see 06's own header note next to
# KEGG_DDR_PANELS_G). 06 now also stash_plot()'s this panel under id
# "ddr_gsva_pathways_alone" (added alongside its existing direct ggsave(),
# which still writes gsva_DDR_pathways_alone_nature.pdf as before) - loaded
# here from the stash rather than re-sourcing 06's ~3000-line script.
#
# DEPENDENCIES (must already have been run):
#   - 12_shared_tumor_response_categorized_volcanoes.R (stashes panels A-C)
#   - 06_pathway_level_all_samples.R, through at least Section G (stashes
#     panel D under "ddr_gsva_pathways_alone")
# =============================================================================

suppressPackageStartupMessages({
  library(patchwork)
  library(here)
})

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).

base_dir17 <- OUT_DIR
out_dir17  <- file.path(base_dir17, "figures_nature")
dir.create(out_dir17, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir17, "figure_cache"))

.require_stash17 <- function(id, produced_by) {
  path <- file.path(getOption("pub_scale.cache_dir"), paste0(id, ".rds"))
  if (!file.exists(path)) {
    stop("Missing stashed plot '", id, "' -> run ", produced_by, " first.", call. = FALSE)
  }
  load_stashed_plot(id)
}

p_A_ddr_fa <- .require_stash17("volcano_ddr_FA_T_vs_FA_N", "12_shared_tumor_response_categorized_volcanoes.R")
p_B_ddr_sp <- .require_stash17("volcano_ddr_SP_T_vs_SP_N", "12_shared_tumor_response_categorized_volcanoes.R")
p_C_concordance_ddr <- .require_stash17("concordance_zoom_ddr", "12_shared_tumor_response_categorized_volcanoes.R")
p_D_ddr_gsva <- .require_stash17("ddr_gsva_pathways_alone", "06_pathway_level_all_samples.R (Section G)")

# p_D_ddr_gsva is a pheatmap object (grid grobs, not a ggplot) - wrap it as
# a patchwork-compatible grob via patchwork::wrap_elements() so it can sit
# in the same plot_annotation()-tagged layout as the ggplot panels A-C.
p_D_wrapped <- patchwork::wrap_elements(full = p_D_ddr_gsva$gtable)

combined_fig17 <-
  (p_A_ddr_fa) /
  (p_B_ddr_sp) /
  (p_C_concordance_ddr | p_D_wrapped) +
  plot_annotation(
    tag_levels = "A",
    title = "FA-SCC and sporadic SCC show a concordant upregulation of DNA damage response proteins relative to adjacent non-tumor tissue",
    subtitle = "A/B: DDR-highlighted volcanoes (6 KEGG sub-pathways, FA/sporadic). C: concordance of tumor effect. D: per-sample GSVA z-scores, same 6 KEGG pathways"
  )

out_path17 <- file.path(out_dir17, "Figure_3-17_ddr.pdf")
ggsave(out_path17, combined_fig17, device = grDevices::cairo_pdf, width = 180, height = 260, units = "mm", dpi = 600)

message("DONE - figure_3-17_ddr.R complete. Compiled PDF: ", out_path17)

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir17, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(.session_info_dir, "sessionInfo_figure_3-17_ddr.txt"))
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_3-17_ddr.txt"))
