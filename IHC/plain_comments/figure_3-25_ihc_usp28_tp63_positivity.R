# Figure 3-25: USP28- and DeltaNp63-positive nuclei, adjacent non-tumor tissue (adj. nt) vs tumor
#   A  USP28   B  DeltaNp63 (p40), paired by patient, FA-SCC (n = 10) and sporadic SCC (n = 10)
# statistics: mixed model marker ~ cohort * tissue_type + (1 | patient_id) (lme4, lmerTest, Type III, Satterthwaite);
# interaction p-values are saved as ihc_lmm_anova_<marker>.csv; brackets = paired t-tests within each cohort
# (two-sided, not adjusted); mean +/- SD is saved as ihc_summary_mean_sd.csv
# input: IHC_quantification_R.xlsx (patient_id, cohort, tissue_type, USP28, p63 as fraction 0-1), contains patient data
# run with the working directory set to the folder with the file

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(rstatix)
})

# ---- package versions (printed here, saved at the end) -------------------------
PKGS <- c("lme4", "lmerTest", "readxl", "dplyr", "tidyr", "ggplot2", "ggpubr", "rstatix")
PKG_VERSIONS <- data.frame(package = c("R", PKGS),
                           version = c(as.character(getRversion()),
                                       vapply(PKGS, function(p) as.character(packageVersion(p)), character(1))),
                           row.names = NULL)
print(PKG_VERSIONS)

# files: run with the working directory set to the folder with IHC_quantification_R.xlsx;
# results go to the subfolder thesis_fig_3-25
IHC_DIR     <- "."
IHC_OUT_DIR <- "thesis_fig_3-25"
dir.create(IHC_OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# data
df <- read_excel(file.path(IHC_DIR, "IHC_quantification_R.xlsx")) %>%
  mutate(
    cohort = factor(cohort, levels = c("sporadic", "FA")),            # reference level for the model
    tissue_type = factor(tissue_type, levels = c("squamous", "SCC")),
    tissue_label = factor(
      case_when(tissue_type == "SCC" ~ "tumor", tissue_type == "squamous" ~ "adj. nt", TRUE ~ NA_character_),
      levels = c("adj. nt", "tumor"))
  ) %>%
  arrange(cohort, tissue_label, patient_id)     # identical patient order in both tissues (paired t-test)

stopifnot("each patient needs exactly one adj. nt and one tumor row" = all(table(df$patient_id) == 2))

# mixed models (interaction p-values for the text)
fit_lmm <- function(marker) {
  m <- lmer(as.formula(paste(marker, "~ cohort * tissue_type + (1 | patient_id)")), data = df)
  cat("\n=====", marker, "=====\nSingular fit (patient variance = 0):", isSingular(m), "\n")
  print(anova(m))                                # Type III, Satterthwaite (lmerTest)
  write.csv(as.data.frame(anova(m)) %>% tibble::rownames_to_column("term"),
            file.path(IHC_OUT_DIR, paste0("ihc_lmm_anova_", marker, ".csv")), row.names = FALSE)
  m
}
model_usp28 <- fit_lmm("USP28")
model_p63   <- fit_lmm("p63")

# mean +/- SD per cohort and tissue
summ <- df %>%
  pivot_longer(c(USP28, p63), names_to = "marker", values_to = "fraction_positive") %>%
  group_by(marker, cohort, tissue_label) %>%
  summarise(n = n(), mean_pct = 100 * mean(fraction_positive), sd_pct = 100 * sd(fraction_positive),
            .groups = "drop")
write.csv(summ, file.path(IHC_OUT_DIR, "ihc_summary_mean_sd.csv"), row.names = FALSE)
print(summ)

# paired t-tests for the brackets
paired_tests <- function(marker) {
  df %>%
    group_by(cohort) %>%
    t_test(as.formula(paste(marker, "~ tissue_label")), paired = TRUE) %>%
    ungroup() %>%
    add_xy_position(x = "tissue_label") %>%
    mutate(y.position = 1.05)
}
pw_usp28 <- paired_tests("USP28")
pw_p63   <- paired_tests("p63")
write.csv(pw_usp28, file.path(IHC_OUT_DIR, "ihc_paired_ttest_USP28.csv"), row.names = FALSE)
write.csv(pw_p63,   file.path(IHC_OUT_DIR, "ihc_paired_ttest_p63.csv"),   row.names = FALSE)

# bracket label: "P < 9.4 x 10^-6" (exact p to two digits, superscript exponent)
sup_digits <- function(x) chartr("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079", x)
fmt_p <- function(p) {
  s <- sprintf("%.1e", p)
  paste0("P < ", sub("e.*", "", s), " \u00d7 10", sup_digits(as.character(as.integer(sub(".*e", "", s)))))
}

# plots, FA-SCC first (display order only)
cohort_names <- c(FA = "FA-SCC", sporadic = "sporadic SCC")
cohort_cols  <- c(sporadic = "#A0A0A4", FA = "#800080")
disp_levels  <- c("FA", "sporadic")

dot_plot <- function(marker, pw, ylab) {
  d  <- df %>% mutate(cohort = factor(cohort, levels = disp_levels))
  pw <- pw %>% mutate(cohort = factor(cohort, levels = disp_levels), p_label = fmt_p(p))
  ggplot(d, aes(x = tissue_label, y = .data[[marker]], group = patient_id)) +
    geom_line(aes(color = cohort), alpha = 0.6, linewidth = 0.5) +
    geom_point(aes(fill = cohort), shape = 21, size = 2, stroke = 0.5, color = "black") +
    facet_wrap(~cohort, labeller = labeller(cohort = cohort_names)) +
    scale_fill_manual(values = cohort_cols) +
    scale_color_manual(values = cohort_cols) +
    scale_y_continuous(limits = c(0, 1.1), breaks = c(0, 0.25, 0.5, 0.75, 1.0),
                       labels = function(x) paste0(x * 100, "%")) +
    stat_pvalue_manual(pw, label = "p_label", xmin = "group1", xmax = "group2",
                       y.position = "y.position", tip.length = 0.01, bracket.size = 0.4, size = 2.8) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none", strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4),
          plot.background = element_rect(fill = "white", colour = NA))
}
p_A <- dot_plot("USP28", pw_usp28, "USP28-positive cells (%)")
p_B <- dot_plot("p63",   pw_p63,   "\u0394Np63-positive cells (%)")
ggsave(file.path(IHC_OUT_DIR, "fig3-25A_ihc_dot_USP28.pdf"), p_A, width = 85, height = 70, units = "mm")
ggsave(file.path(IHC_OUT_DIR, "fig3-25B_ihc_dot_p63.pdf"),   p_B, width = 85, height = 70, units = "mm")

# ---- reproducibility: package versions and full session information -----------
write.csv(PKG_VERSIONS, file.path(IHC_OUT_DIR, "package_versions_fig3-25.csv"), row.names = FALSE)
writeLines(c(paste("Date:", Sys.time()), "", capture.output(sessionInfo())),
           file.path(IHC_OUT_DIR, "sessionInfo_fig3-25.txt"))
print(sessionInfo())
cat("\nDone. Tables and panels are in the folder", IHC_OUT_DIR, "\n")
