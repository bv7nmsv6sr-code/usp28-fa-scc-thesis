# =============================================================================
# figure_3-5C_yh2ax_basal_mfi.R
# -----------------------------------------------------------------------------
# Thesis Figure 3-5C: "FA-SCC isogenic cell line sets display basal DNA
# damage" - quantification of nuclear gamma-H2AX mean fluorescence intensity
# (MFI) per nucleus, Operetta CLS high-content imaging (Harmony software), in
#   UM-SCC-01 (wt / ko / ko+tg), JHU-SCC-FaDu (wt / ko),
#   CCH-SCC-FA1 (FA / +tg), OHSU-SCC-974 (FA / +tg).
# Panels A and B of the figure are microscopy images and are not made in R.
#
#
# STATISTICS (as in the thesis legend)
#   * unit of analysis = replicate (well) mean MFI, NOT single nuclei
#   * one-way linear model  MFI ~ genotype  within each cell line
#   * pairwise genotype contrasts with emmeans, nominal (unadjusted) p-values
#   * effect size  Delta = 100 * (mean_1 - mean_2) / mean_2  from the model
#     means (group 1 = first-named genotype in the contrast, group 2 = reference)
#
# DATA / PATHS
# -----------------------------------------------------------------------------
# Input: VL014_analysis_R_yH2AX.xlsx, one row per nucleus, columns CellLine,
# Genotype, Antibody, Replicate, MFI (the Harmony export, not included here).
# Set the working directory to the folder that holds it; outputs go to the subfolder thesis_fig_3-5C.
#
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(emmeans)
  library(ggpubr)
  library(gridExtra)
})

# ---- package versions (printed here, saved at the end) -------------------------
PKGS <- c("tidyverse", "readxl", "emmeans", "ggpubr", "gridExtra")
PKG_VERSIONS <- data.frame(package = c("R", PKGS),
                           version = c(as.character(getRversion()),
                                       vapply(PKGS, function(p) as.character(packageVersion(p)), character(1))),
                           row.names = NULL)
print(PKG_VERSIONS)

# ---- FILES: run with the working directory set to the folder with the input file ----
IF_DIR     <- "."
IF_OUT_DIR <- "thesis_fig_3-5C"
dir.create(IF_OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# The figure carries the note "top 1 % per group removed". This removal is
# applied to the DISPLAYED violins only (per cell line x genotype); the
# statistics below always use all measured nuclei. It is NOT part of the
# original script that was supplied - set to 0 to plot all nuclei.
DISPLAY_TRIM_TOP <- 0.01

# ---- data --------------------------------------------------------------------
data <- read_excel(file.path(IF_DIR, "VL014_analysis_R_yH2AX.xlsx"))
names(data) <- trimws(names(data))
if ("Genoype" %in% names(data)) data <- data %>% rename(Genotype = Genoype)

data <- data %>%
  mutate(
    CellLine  = str_trim(as.character(CellLine)),
    Genotype  = toupper(str_trim(as.character(Genotype))),
    Antibody  = str_trim(as.character(Antibody)),
    Replicate = as.factor(Replicate)
  )
data$Antibody <- case_when(
  str_to_lower(data$Antibody) %in% c("yh2ax", "γh2ax", "gammah2ax", "y-h2ax") ~ "yH2AX",
  TRUE ~ data$Antibody
)

# ---- cell lines, genotypes, colours -------------------------------------------
cell_levels <- c("UM-SCC-01", "JHU-SCC-FaDu", "CCH-SCC-FA1", "OHSU-SCC-974")
geno_levels <- list(
  "UM-SCC-01"    = c("WT", "KO", "TG"),
  "JHU-SCC-FaDu" = c("WT", "KO"),
  "CCH-SCC-FA1"  = c("WT", "TG"),      # WT = FANCA-deficient parental line ("FA")
  "OHSU-SCC-974" = c("WT", "TG")
)
geno_labels <- list(                    # x-axis labels as in the figure
  "UM-SCC-01"    = c("wt", "ko", "ko + tg"),
  "JHU-SCC-FaDu" = c("wt", "ko"),
  "CCH-SCC-FA1"  = c("FA", "+ tg"),
  "OHSU-SCC-974" = c("FA", "+ tg")
)
geno_cols <- list(
  "JHU-SCC-FaDu" = c(WT = "#ADADAD", KO = "#CC82B1"),
  "CCH-SCC-FA1"  = c(WT = "#7A2577", TG = "#444444"),
  "OHSU-SCC-974" = c(WT = "#7A2577", TG = "#444444"),
  "UM-SCC-01"    = c(WT = "#ADADAD", KO = "#CC82B1", TG = "#8B7A8B")
)

# contrasts per cell line (vectors follow the genotype order in geno_levels)
get_contrasts <- function(cellline, genotypes) {
  if (cellline == "JHU-SCC-FaDu") return(list("KO - WT" = c(-1, 1)))
  if (cellline == "CCH-SCC-FA1")  return(list("TG - WT" = c(-1, 1)))
  if (cellline == "OHSU-SCC-974") return(list("TG - WT" = c(-1, 1)))
  if (cellline == "UM-SCC-01") {
    out <- list()
    if (all(c("WT", "KO") %in% genotypes)) out[["KO - WT"]] <- c(-1, 1, 0)
    if (all(c("WT", "TG") %in% genotypes)) out[["TG - WT"]] <- c(-1, 0, 1)
    if (all(c("KO", "TG") %in% genotypes)) out[["TG - KO"]] <- c(0, -1, 1)
    return(out)
  }
  stop("Unknown cell line")
}

cell_df <- data %>%
  filter(Antibody == "yH2AX", CellLine %in% cell_levels, !is.na(MFI)) %>%
  mutate(CellLine = factor(CellLine, levels = cell_levels))

# one mean per cell line x genotype x replicate (= well); these are the data points of the model
rep_df <- cell_df %>%
  group_by(CellLine, Genotype, Replicate) %>%
  summarise(MFI = mean(MFI, na.rm = TRUE), n_nuclei = n(), .groups = "drop")

# nuclei per well, quoted in the results text ("geometric mean of almost 2400
# cells, range 226 to 9600") - compare with this table
write.csv(rep_df, file.path(IF_OUT_DIR, "yH2AX_nuclei_per_well.csv"), row.names = FALSE)
message("Nuclei per well: geometric mean ", round(exp(mean(log(rep_df$n_nuclei)))),
        ", range ", min(rep_df$n_nuclei), " to ", max(rep_df$n_nuclei))

# ---- statistics ---------------------------------------------------------------
run_model_rep <- function(df) {
  df <- df %>% mutate(Genotype = factor(Genotype, levels = unique(Genotype)))
  if (n_distinct(df$Replicate) < 2) return(NULL)
  lm(MFI ~ Genotype, data = df)
}

get_stats_rep <- function(model, df_rep, cellline) {
  emm <- emmeans::emmeans(model, ~ Genotype)
  cm  <- get_contrasts(cellline, levels(df_rep$Genotype))
  if (length(cm) == 0) return(NULL)
  contr <- tryCatch(emmeans::contrast(emm, method = cm, adjust = "none"), error = function(e) NULL)  # nominal p, no multiplicity correction
  if (is.null(contr)) return(NULL)

  contr_df <- as.data.frame(contr)
  ci_df    <- as.data.frame(summary(contr, infer = c(TRUE, TRUE), adjust = "none"))
  lower_col <- grep("lower", names(ci_df), ignore.case = TRUE, value = TRUE)[1]
  upper_col <- grep("upper", names(ci_df), ignore.case = TRUE, value = TRUE)[1]
  emm_df <- as.data.frame(emm)

  contr_df %>%
    left_join(ci_df %>% select(contrast, lower_CI = all_of(lower_col), upper_CI = all_of(upper_col)),
              by = "contrast") %>%
    mutate(CellLine = cellline, estimate_MFI = estimate,
           group1 = sub(" -.*", "", contrast), group2 = sub(".*- ", "", contrast)) %>%
    rowwise() %>%
    mutate(mean_g1 = emm_df %>% filter(Genotype == group1) %>% pull(emmean),
           mean_g2 = emm_df %>% filter(Genotype == group2) %>% pull(emmean),
           percent_diff = 100 * (mean_g1 - mean_g2) / mean_g2) %>%
    ungroup() %>%
    mutate(label_p = ifelse(p.value < 0.001, "P < 0.001", paste0("P = ", signif(p.value, 3)))) %>%
    select(CellLine, contrast, estimate_MFI, percent_diff, lower_CI, upper_CI, p.value,
           label_p, group1, group2)
}

stats_list <- list()
for (cl in cell_levels) {
  keep_genos <- geno_levels[[cl]]
  df_rep <- rep_df %>% filter(CellLine == cl, Genotype %in% keep_genos) %>%
    mutate(Genotype = factor(Genotype, levels = keep_genos))
  if (nrow(df_rep) == 0) next
  model <- run_model_rep(df_rep)
  if (is.null(model)) next
  st <- get_stats_rep(model, df_rep, cl)
  if (is.null(st)) next
  stats_list[[cl]] <- st
}
all_stats <- bind_rows(stats_list)
# the CSV reports the nominal (unadjusted) p-value; no multiplicity correction was applied
write.csv(all_stats %>% rename(p_nominal = p.value) %>% mutate(p_adjustment = "none"),
          file.path(IF_OUT_DIR, "yH2AX_all_statistics.csv"), row.names = FALSE)
print(all_stats %>% select(CellLine, contrast, percent_diff, p.value))

# ---- plot: one violin panel per cell line ---------------------------------------
trim_top <- function(df, frac) {
  if (frac <= 0) return(df)
  df %>% group_by(CellLine, Genotype) %>% filter(MFI <= quantile(MFI, 1 - frac)) %>% ungroup()
}
plot_df_all <- cell_df %>% trim_top(DISPLAY_TRIM_TOP) %>% mutate(MFI_k = MFI / 1000)  # axis in x10^3
ymax_k <- max(plot_df_all$MFI_k, na.rm = TRUE)

iqr_fun <- function(x) data.frame(y = median(x), ymin = quantile(x, 0.25), ymax = quantile(x, 0.75))

make_panel <- function(cl) {
  keep_genos <- geno_levels[[cl]]
  d  <- plot_df_all %>% filter(CellLine == cl, Genotype %in% keep_genos) %>%
    mutate(Genotype = factor(Genotype, levels = keep_genos))
  st <- all_stats %>% filter(CellLine == cl) %>%
    mutate(y.position = ymax_k * (1.05 + 0.10 * (row_number() - 1)))
  ggplot(d, aes(Genotype, MFI_k, fill = Genotype)) +
    geom_violin(trim = FALSE, alpha = 0.3, linewidth = 0.3, aes(colour = Genotype)) +
    stat_summary(fun.data = iqr_fun, geom = "linerange", linewidth = 0.9, colour = "black") +   # IQR bar
    stat_summary(fun = median, geom = "point", shape = 23, size = 2.2, fill = "white", colour = "black") +  # median
    scale_x_discrete(limits = keep_genos, labels = geno_labels[[cl]]) +
    scale_y_continuous(limits = c(0, ymax_k * 1.45), expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = geno_cols[[cl]]) +
    scale_colour_manual(values = geno_cols[[cl]]) +
    ggpubr::stat_pvalue_manual(st, label = "label_p", xmin = "group1", xmax = "group2",
                               y.position = "y.position", tip.length = 0.01, size = 2.6,
                               inherit.aes = FALSE) +
    labs(title = cl, x = NULL, y = expression(gamma*"H2AX MFI ("*"×10"^3*")")) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
}
panels <- lapply(setNames(cell_levels, cell_levels), make_panel)
for (cl in cell_levels) {
  ggsave(file.path(IF_OUT_DIR, paste0("yH2AX_", cl, ".pdf")), panels[[cl]], width = 55, height = 70, units = "mm")
}
g <- gridExtra::arrangeGrob(grobs = panels, nrow = 1, widths = c(3, 2, 2, 2))
ggsave(file.path(IF_OUT_DIR, "fig3-5C_yH2AX_basal_MFI.pdf"), g, width = 170, height = 75, units = "mm")

# ---- reproducibility: package versions and full session information -----------
write.csv(PKG_VERSIONS, file.path(IF_OUT_DIR, "package_versions_fig3-5C.csv"), row.names = FALSE)
writeLines(c(paste("Date:", Sys.time()), "", capture.output(sessionInfo())),
           file.path(IF_OUT_DIR, "sessionInfo_fig3-5C.txt"))
print(sessionInfo())
cat("\nDone. Tables and panels are in the folder", IF_OUT_DIR, "\n")
