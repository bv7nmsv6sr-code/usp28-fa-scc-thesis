#R script name: 02_SP_T_vs_SP_N
# =============================================================================
# SP_T_vs_SP_N contrast (sporadic SCC tumor vs sporadic
# adjacent-normal epithelium).  Merges, for this one contrast only:
#
#   SECTION 0 - raw data load/prep, IDENTICAL to 01_FA_T_vs_FA_N.R's Section 0
#     (from mass_spec_paired_FASCC_vs_nt_adj.R). This is the canonical,
#     new_code-based, ALL-SAMPLES raw data (dat3.csv / dat4.csv /
#     expr_mat_all.csv / sample_info_all.csv) that the CANONICAL joint model
#     in Section C below is actually fit on (mass_spec_single_DUBs_
#     nontransformed_diff.R reads dat4.csv from the FA_vs_adj_nt/ subfolder
#     for ALL SIX contrasts, SP_T_vs_SP_N included - it is not sporadic-
#     specific data). Duplicated here (not just referenced from 01) so this
#     script is fully standalone, same approach as 01.
#   SECTION C - the CANONICAL PAIRED/duplicateCorrelation interaction model
#     (all samples, SP_T_vs_SP_N contrast extracted), from mass_spec_
#     single_DUBs_nontransformed_diff.R. This is what SP_T_vs_SP_N_
#     annotated.csv actually is, and what every GSEA/GSVA/volcano analysis
#     from this project reads for the sporadic cohort. Logic unchanged.
#   SECTION D - the SP UFM1-pathway volcano (mass_spec_single_DUBs_
#     nontransformed_diff.R). Logic unchanged, uses Section C's result.
#     NOTE: unlike 01, there is no sporadic equivalent of the proteins-of-
#     interest volcano in the original pipeline - only FA got that panel
#     (confirmed: mass_spec_single_DUBs_nontransformed_diff.R only ever
#     builds "fa_volcano_p005_filtered_proteins_of_interest", never a
#     sporadic version). Not invented here.
#
# =============================================================================

library(readr)
library(dplyr)
library(janitor)
library(reshape2)
library(limma)
library(here)
library(readxl)
library(ggplot2)
library(ggrepel)
library(tibble)

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).
options(pub_scale.cache_dir = file.path(OUT_DIR, "figure_cache"))

# ---- CHECKPOINT (see pub_scale_core.R): Section C's canonical joint-model
# fit below (duplicateCorrelation + lmFit + eBayes, the slow step - NOT
# Section 0's data load, which still runs every time so its files stay
# freshly written) is byte-identical to every other 01-05 script's own copy.
# If a checkpoint already exists for the SAME raw inputs (saved by this
# script or by 01/03/04/05), skip refitting and load the cached fit instead.
# ----
options(pub_scale.checkpoint_dir = file.path(OUT_DIR, "checkpoints"))
.canonical_inputs <- c(
  file.path(RAW_DATA_DIR, "report_comprehensive.csv"),
  file.path(PROJECT_DATA_DIR, "FFPE_cohort_R.xlsx"),
  file.path(RAW_DATA_DIR, "annotation_table.csv")
)

# =============================================================================
# SECTION 0: RAW DATA LOAD + PREP - canonical, new_code-based, ALL SAMPLES.
# Identical to 01_FA_T_vs_FA_N.R's Section 0 (from mass_spec_paired_FASCC_
# vs_nt_adj.R). This is what the canonical joint model in Section C actually
# depends on for every contrast, SP_T_vs_SP_N included.
# =============================================================================

dat <- read_csv(file.path(RAW_DATA_DIR, "report_comprehensive.csv"))
dat <- clean_names(dat)

dat$tissue_type <- tolower(trimws(dat$tissue_type))
dat$tumor_classification <- tolower(trimws(dat$tumor_classification))

dat$tissue_type <- case_when(
  dat$tissue_type %in% c("tumour", "tumor") ~ "tumor",
  dat$tissue_type %in% c("tumour_free_tissue", "tumour free tissue") ~ "adj. nt",
  TRUE ~ dat$tissue_type
)

dat$tumor_classification <- case_when(
  dat$tumor_classification %in% c("fa") ~ "fa",
  dat$tumor_classification %in% c("sporadisch", "sporadic") ~ "sporadic",
  TRUE ~ dat$tumor_classification
)

dat2 <- dat %>%
  filter(tissue_type %in% c("tumor", "adj. nt"))

mapping <- read_excel(file.path(PROJECT_DATA_DIR, "FFPE_cohort_R.xlsx"))
dat3 <- dat2 %>% left_join(mapping, by = c("sample_name")) %>%
  mutate(sample = coalesce(new_code, sample_name))

write_csv(dat3, file.path(OUT_DIR, "FA_vs_adj_nt", "dat3.csv"))

dat4 <- dat3 %>%
  mutate(
    sample_id = paste(new_code,
                      ifelse(tissue_type == "tumor", "T", "N"),
                      sep = "_")
  )
write_csv(dat4, file.path(OUT_DIR, "FA_vs_adj_nt", "dat4.csv"))

sample_info <- dat4 %>%
  group_by(sample_id) %>%
  summarise(
    sample_name = first(sample_name),
    tumor_classification = first(tumor_classification),
    tissue_type = first(tissue_type),
    new_code = first(new_code),
    .groups = "drop"
  )
write_csv(sample_info, file.path(OUT_DIR, "sample_info_all.csv"))

expr_mat <- dcast(
  dat4,
  protein_ids ~ sample_id,
  value.var = "pg_log2_imputed",
  fun.aggregate = mean
)
rownames(expr_mat) <- expr_mat$protein_ids
expr_mat <- expr_mat[, -1]
expr_mat <- as.matrix(expr_mat)
storage.mode(expr_mat) <- "numeric"

expr_mat_df <- data.frame(protein_ids = rownames(expr_mat), expr_mat, check.names = FALSE)
write_csv(expr_mat_df, file.path(OUT_DIR, "expr_mat_all.csv"))

idx <- match(colnames(expr_mat), sample_info$sample_id)
if (any(is.na(idx))) stop("Mismatch between expression matrix and sample_info!")
sample_info <- sample_info[idx, ]

print(table(sample_info$tissue_type))
print(table(sample_info$tumor_classification))

sample_info$tumor_classification <- factor(sample_info$tumor_classification, levels = c("sporadic", "fa"))
sample_info$tissue_type <- factor(sample_info$tissue_type, levels = c("adj. nt", "tumor"))

ann <- clean_names(read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv"), header = TRUE))
names(ann)[names(ann) == "genes"] <- "protein"

add_protein_names <- function(tt, ann) {
  tt %>% tibble::rownames_to_column("protein_ids") %>% left_join(ann, by = "protein_ids")
}

# SECTION A (old unpaired sporadic-subset model + 12 filtered volcano plots)
# was removed 2026-12-02 - same reasoning as 01_FA_T_vs_FA_N.R: a different
# statistical design from Section C's canonical joint model, and none of its
# 12 plots fed any thesis figure or downstream script. If you need the old
# subset-model code, it's preserved in version history / the pre-2026-12-02
# copy of this file.

# =============================================================================
# SECTION C: CANONICAL PAIRED MODEL (full interaction, all samples) ->
# SP_T_vs_SP_N contrast (from mass_spec_single_DUBs_nontransformed_diff.R -
# logic UNCHANGED). Re-derives SP_T_vs_SP_N_annotated.csv, the file every
# GSEA/GSVA/volcano analysis in the project reads for the sporadic cohort.
# Reuses Section 0's expr_mat/sample_info (canonical, new_code-based, ALL
# samples) - NOT Section A's sporadic-only subset.
# =============================================================================

expr_mat_df2 <- data.frame(protein_ids = rownames(expr_mat), expr_mat, check.names = FALSE)
write_csv(expr_mat_df2, file.path(OUT_DIR, "FA_vs_adj_nt", "expr_mat_all.csv"))

.ckpt <- load_checkpoint("canonical_joint_model", .canonical_inputs)

if (!is.null(.ckpt)) {

  design <- .ckpt$design; corfit <- .ckpt$corfit; fit <- .ckpt$fit

} else {

design <- model.matrix(~ tumor_classification * tissue_type, data = sample_info)
colnames(design) <- make.names(colnames(design))
# Coefficients:
#   (Intercept)                              = sporadic adj.nt mean
#   tumor_classificationfa                   = fa vs sporadic in adj.nt
#   tissue_typetumor                         = tumor vs adj.nt in SPORADIC
#   tumor_classificationfa.tissue_typetumor  = FA-vs-sporadic interaction

corfit <- duplicateCorrelation(
  expr_mat,
  design,
  block = sample_info$new_code
)

fit <- lmFit(
  expr_mat,
  design,
  block = sample_info$new_code,
  correlation = corfit$consensus
)
fit <- eBayes(fit)

save_checkpoint("canonical_joint_model", list(design = design, corfit = corfit, fit = fit),
                .canonical_inputs)

} # end if/else on checkpoint - canonical joint model fit

contrast_matrix <- makeContrasts(
  SP_T_vs_SP_N = tissue_typetumor,
  levels = design
)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

res_SP_T_vs_SP_N <- topTable(fit2, coef = "SP_T_vs_SP_N", number = Inf, sort.by = "P")
res_SP_T_vs_SP_N <- add_protein_names(res_SP_T_vs_SP_N, ann)

write_csv(
  res_SP_T_vs_SP_N,
  file.path(OUT_DIR, "single_proteins", "SP_T_vs_SP_N_annotated.csv")
)

# alias matching the object name Section D (and the rest of the old
# mass_spec_single_DUBs_nontransformed_diff.R) used
res_SP <- res_SP_T_vs_SP_N

# =============================================================================
# SECTION D: SP UFM1-pathway volcano (from mass_spec_single_DUBs_
# nontransformed_diff.R - logic UNCHANGED, uses Section C's result). No
# sporadic equivalent of the proteins-of-interest volcano exists in the
# original pipeline - only FA got that panel (see header note).
# =============================================================================

pval_cutoff_poi  <- 0.05
logfc_cutoff_poi <- 1

ufm1_pathway_genes <- c("UFM1", "UBA5", "UFC1", "DDRGK1", "CDK5RAP3", "SND1", "YBX3", "RNF14")

build_gene_highlight_volcano <- function(res_df, title) {
  volcano_df <- res_df %>%
    mutate(
      significant = case_when(
        logFC >  logfc_cutoff_poi & adj.P.Val < pval_cutoff_poi ~ "Up",
        logFC < -logfc_cutoff_poi & adj.P.Val < pval_cutoff_poi ~ "Down",
        TRUE ~ "NS"
      )
    )
  label_df <- volcano_df %>% filter(protein %in% ufm1_pathway_genes)

  ggplot(volcano_df, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = significant), alpha = 0.5, size = 1.8) +
    scale_color_manual(
      values = c("Up" = "#D55E00", "Down" = "#0072B2", "NS" = "gray70"),
      name = "Significance"
    ) +
    geom_vline(xintercept = c(-logfc_cutoff_poi, logfc_cutoff_poi), linetype = "dashed") +
    geom_hline(yintercept = -log10(pval_cutoff_poi), linetype = "dashed") +
    geom_point(data = label_df, shape = 21, color = "black", fill = NA, stroke = 0.8, size = 3) +
    ggrepel::geom_text_repel(
      data = label_df, aes(label = protein), size = 3.2, fontface = "bold",
      max.overlaps = Inf, box.padding = 0.4, point.padding = 0.3,
      segment.color = "gray50", min.segment.length = 0
    ) +
    labs(
      title = title,
      subtitle = "UFM1 pathway (UBA5/UFC1/UFM1/DDRGK1/CDK5RAP3) + SND1/YBX3/RNF14 highlighted",
      x = expression(log[2] ~ "Fold Change (tumor vs adj. normal)"),
      y = expression(-log[10] ~ "Adjusted p-value")
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      axis.line = element_line(linewidth = 0.6),
      legend.position = "right"
    )
}

p_sp_ufm1 <- build_gene_highlight_volcano(res_SP, "Sporadic SCC tumor vs sporadic adjacent-normal")
stash_plot(p_sp_ufm1, "sp_t_vs_sp_n_volcano_ufm1_pathway")

message("DONE - 02_SP_T_vs_SP_N.R complete. Wrote SP_T_vs_SP_N_annotated.csv ",
        "(canonical joint model); stashed 1 plot: ",
        "sp_t_vs_sp_n_volcano_ufm1_pathway.")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(OUT_DIR, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(.session_info_dir, "sessionInfo_02_SP_T_vs_SP_N.txt"))
message("Session info (R + package versions) written to ", file.path(.session_info_dir, "sessionInfo_02_SP_T_vs_SP_N.txt"))
