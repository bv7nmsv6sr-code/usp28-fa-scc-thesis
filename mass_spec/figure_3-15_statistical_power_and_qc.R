#R script name: figure_3-15_statistical_power_and_qc
# =============================================================================
# FIGURE-ASSEMBLY SCRIPT for Thesis_v102.docx Figure 3-15 ("Statistical
# power of FFPE mass spectrometry proteomics"): PCA/composition QC (A-C) and
# power/MDES analysis at protein (D-E) and pathway level (F-G).
#
# This figure's full analysis AND its combined-PDF assembly are already
# implemented end-to-end in 08_statistical_power_and_mds_qc.R (its Section 6
# builds exactly the 7-panel figure this thesis figure is - same panels, same
# layout, same tagging). There is nothing to add on top of that: this script
# simply runs 08 and saves its already-combined output under the thesis
# figure's v102 label, instead of duplicating ~450 lines of PCA/power-
# analysis code that would then have to be kept in sync with 08 by hand.
#
# Run this script directly - it sources 08 itself (which in turn expects
# scripts 01-05 and 06 Section A to have already been run, per 08's own
# header: it reads their checkpoint/CSV outputs and stops with a clear
# message naming the missing file if any are absent).
# =============================================================================

source("08_statistical_power_and_mds_qc.R")  # same folder as this script

# 08 already wrote the combined 7-panel figure to out_path8
# (figures_nature/SuppFig_statistical_power_and_qc.pdf). Save it again under
# the v102 thesis-figure label so the two tiers (analysis vs. figure) are
# each discoverable by their own name, without re-rendering anything.
figure_3_15_path <- file.path(out_dir8, "Figure_3-15_statistical_power_and_qc.pdf")
file.copy(out_path8, figure_3_15_path, overwrite = TRUE)

message("DONE - figure_3-15_statistical_power_and_qc.R complete.")
message("  Figure 3-15 PDF (all panels A-G): ", figure_3_15_path)
message("  (produced by 08_statistical_power_and_mds_qc.R - see that script for the analysis itself)")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(base_dir8, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  file.path(.session_info_dir, "sessionInfo_figure_3-15_statistical_power_and_qc.txt")
)
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_3-15_statistical_power_and_qc.txt"))
