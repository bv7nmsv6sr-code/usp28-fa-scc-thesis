#R script name: figure_3-16_proliferation
# =============================================================================
# FIGURE-ASSEMBLY SCRIPT for Thesis_v102.docx Figure 3-16 ("Proliferation and
# loss of epithelial differentiation are shared tumor features of FA-SCC and
# sporadic SCC"):
#   (A) FA-SCC volcano, proliferation (Hallmark E2F_TARGETS + G2M_CHECKPOINT)
#       highlighted, full proteome + zoom
#   (B) Sporadic-SCC volcano, same highlighting
#   (C) Concordance of tumor-vs-adj.nt log2FC between cohorts, proliferation
#       proteins highlighted against the full detected proteome
#   (D) Heatmap of log2FC (tumor vs adj.nt, same contrasts as A-C) for basal
#       (KRT5, KRT14, KRT6A, KRT17, TP63, SOX2) and differentiation (KRT13,
#       KRT4) squamous lineage markers, with adj. p < 0.05 asterisks
#
# PANELS A-C come straight out of 12_shared_tumor_response_categorized_
# volcanoes.R, which already builds and stash_plot()'s exactly these panels
# under ids volcano_proliferation_FA_T_vs_FA_N, volcano_proliferation_
# SP_T_vs_SP_N, and concordance_zoom_proliferation - loaded here from the
# shared figure_cache rather than recomputed, so this script stays a thin
# assembly step, not a second copy of 12's analysis.
#
#
# DEPENDENCIES (must already have been run):
#   - 01_FA_T_vs_FA_N.R / 02_SP_T_vs_SP_N.R (FA_T_vs_FA_N_annotated.csv /
#     SP_T_vs_SP_N_annotated.csv, read directly for panel D)
#   - 12_shared_tumor_response_categorized_volcanoes.R (stashes panels A-C)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(here)
})

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).

base_dir16 <- OUT_DIR
sp_dir16   <- file.path(base_dir16, "single_proteins")
out_dir16  <- file.path(base_dir16, "figures_nature")
dir.create(out_dir16, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir16, "figure_cache"))

theme_nature_local16 <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
      axis.title = element_text(colour = "black"), axis.text = element_text(colour = "black"),
      strip.background = element_blank(), strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 1),
      legend.title = element_text(face = "bold"), legend.background = element_blank(),
      legend.key = element_blank()
    )
}

.require_stash16 <- function(id, produced_by) {
  path <- file.path(getOption("pub_scale.cache_dir"), paste0(id, ".rds"))
  if (!file.exists(path)) {
    stop("Missing stashed plot '", id, "' -> run ", produced_by, " first.", call. = FALSE)
  }
  load_stashed_plot(id)
}

# =============================================================================
# Panels A-C: loaded from 12's stash (full proteome+zoom volcano x2, plus the
# proliferation concordance-zoom scatter) - not recomputed here.
# =============================================================================

p_A_prolif_fa <- .require_stash16("volcano_proliferation_FA_T_vs_FA_N", "12_shared_tumor_response_categorized_volcanoes.R")
p_B_prolif_sp <- .require_stash16("volcano_proliferation_SP_T_vs_SP_N", "12_shared_tumor_response_categorized_volcanoes.R")
p_C_concordance_prolif <- .require_stash16("concordance_zoom_proliferation", "12_shared_tumor_response_categorized_volcanoes.R")

# =============================================================================
# Panel D: basal/differentiation keratin log2FC heatmap - RECONSTRUCTED, see
# header. Reads the same two annotated-contrast CSVs panels A-C are built on.
# =============================================================================

fa_path16 <- file.path(sp_dir16, "FA_T_vs_FA_N_annotated.csv")
sp_path16 <- file.path(sp_dir16, "SP_T_vs_SP_N_annotated.csv")
if (!file.exists(fa_path16)) stop("Missing ", fa_path16, " -> run 01_FA_T_vs_FA_N.R first.", call. = FALSE)
if (!file.exists(sp_path16)) stop("Missing ", sp_path16, " -> run 02_SP_T_vs_SP_N.R first.", call. = FALSE)

fa_tab16 <- read_csv(fa_path16, show_col_types = FALSE)
sp_tab16 <- read_csv(sp_path16, show_col_types = FALSE)

BASAL_GENES_16 <- c("KRT5", "KRT14", "KRT6A", "KRT17", "TP63", "SOX2")
DIFF_GENES_16  <- c("KRT13", "KRT4")
LINEAGE_GENES_16 <- c(BASAL_GENES_16, DIFF_GENES_16)

lineage_df_16 <- bind_rows(
  fa_tab16 %>% filter(protein %in% LINEAGE_GENES_16) %>% transmute(protein, cohort = "FA-SCC", logFC, adj.P.Val),
  sp_tab16 %>% filter(protein %in% LINEAGE_GENES_16) %>% transmute(protein, cohort = "Sporadic SCC", logFC, adj.P.Val)
) %>%
  mutate(
    protein = factor(protein, levels = rev(LINEAGE_GENES_16)),
    cohort = factor(cohort, levels = c("FA-SCC", "Sporadic SCC")),
    sig_label = if_else(adj.P.Val < 0.05, "*", "")
  )

write_csv(lineage_df_16, file.path(out_dir16, "fig3_16D_lineage_keratin_logFC_table.csv"))

p_D_lineage_heatmap <- ggplot(lineage_df_16, aes(x = cohort, y = protein, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sig_label), color = "black", size = 5, vjust = 0.75) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
                        name = "log2FC\n(tumor vs adj.nt)") +
  labs(title = "Basal and differentiation squamous lineage markers",
       subtitle = "Asterisks mark adj. p < 0.05", x = NULL, y = NULL) +
  theme_nature_local16(11) + theme(axis.text.y = element_text(face = "italic"))
stash_plot(p_D_lineage_heatmap, "fig3_16D_lineage_keratin_heatmap")

# =============================================================================
# Assemble ONE compiled PDF, all 4 panels, A-D tagged.
# =============================================================================

combined_fig16 <-
  (p_A_prolif_fa) /
  (p_B_prolif_sp) /
  (p_C_concordance_prolif | p_D_lineage_heatmap) +
  plot_annotation(
    tag_levels = "A",
    title = "Proliferation and loss of epithelial differentiation are shared tumor features of FA-SCC and sporadic SCC",
    subtitle = "A/B: proliferation-highlighted volcanoes (FA, sporadic). C: concordance of tumor effect. D: basal/differentiation keratin log2FC"
  )

out_path16 <- file.path(out_dir16, "Figure_3-16_proliferation_and_loss_of_differentiation.pdf")
ggsave(out_path16, combined_fig16, device = grDevices::cairo_pdf, width = 180, height = 260, units = "mm", dpi = 600)

message("DONE - figure_3-16_proliferation.R complete. Compiled PDF: ", out_path16)
message("Panel D is a RECONSTRUCTION (not found verbatim in the live pipeline) - see script header.")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir16, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(.session_info_dir, "sessionInfo_figure_3-16_proliferation.txt"))
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_3-16_proliferation.txt"))
