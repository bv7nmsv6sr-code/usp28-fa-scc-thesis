#R script name: 01_FA_T_vs_FA_N
# =============================================================================
# FA_T_vs_FA_N contrast (FA-SCC tumor vs FA adjacent-
# normal epithelium). 
#
#   SECTION 0 - raw data load/prep, from mass_spec_paired_FASCC_vs_nt_adj.R.
#     This is the CANONICAL source of dat3.csv / dat4.csv / expr_mat_all.csv
#     / sample_info_all.csv that every other script in the old pipeline
#     depended on (several scripts, e.g. mass_spec_single_DUBs_
#     nontransformed_diff.R, previously just read dat4.csv assuming this
#     script had already been run first - an unstated run-order dependency).
#     Kept here in full, unchanged, so this script is fully standalone and
#     that hidden dependency no longer exists.
#   SECTION C - the CANONICAL PAIRED/duplicateCorrelation interaction model
#     (all samples, FA_T_vs_FA_N contrast extracted), from mass_spec_
#     single_DUBs_nontransformed_diff.R. This is what FA_T_vs_FA_N_
#     annotated.csv actually is, and what every GSEA/GSVA/volcano analysis
#     from this project (this whole chat session included) is built on.
#     Logic unchanged.
#   SECTION D - the FA proteins-of-interest volcano + FA UFM1-pathway
#     volcano, from mass_spec_single_DUBs_nontransformed_diff.R. Logic
#     unchanged, uses Section C's result.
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

# =============================================================================
# SECTION 0: RAW DATA LOAD + PREP (from mass_spec_paired_FASCC_vs_nt_adj.R)
# Canonical source of dat3.csv / dat4.csv / expr_mat_all.csv /
# sample_info_all.csv. If you edit the label-cleaning logic here, you change
# every downstream analysis in script_publication/ - keep it byte-identical
# to the original unless that's genuinely what you intend.
# =============================================================================

# ---- CHECKPOINT (see pub_scale_core.R): Section C's canonical joint-model
# fit below (duplicateCorrelation + lmFit + eBayes, the slow step - NOT
# Section 0's data load, which still runs every time so its files stay
# freshly written) is byte-identical to every other 01-05 script's own copy.
# If a checkpoint already exists for the SAME raw inputs (saved by this
# script or by 02/03/04/05), skip refitting and load the cached fit instead.
# Staleness is by input-file size/mtime, checked again right before Section C
# uses it. ----
options(pub_scale.checkpoint_dir = file.path(OUT_DIR, "checkpoints"))
.canonical_inputs <- c(
  file.path(RAW_DATA_DIR, "report_comprehensive.csv"),
  file.path(PROJECT_DATA_DIR, "FFPE_cohort_R.xlsx"),
  file.path(RAW_DATA_DIR, "annotation_table.csv")
)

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
# mass_spec_single_DUBs_nontransformed_diff.R additionally wrote a second
# copy to FA_vs_adj_nt/expr_mat_all.csv (different subfolder) - reproduced
# below right before Section C, rather than assumed interchangeable with
# the path above.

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

# SECTION A (old unpaired FA-subset model + 12 filtered volcano plots) was
# removed 2026-12-02 - see header note above.

# =============================================================================
# SECTION C: CANONICAL PAIRED MODEL (full interaction, all samples) ->
# FA_T_vs_FA_N contrast (from mass_spec_single_DUBs_nontransformed_diff.R -
# logic UNCHANGED). This re-derives FA_T_vs_FA_N_annotated.csv, the file
# every GSEA/GSVA/volcano analysis in the project (this whole chat session
# included) reads.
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
  FA_T_vs_FA_N = tissue_typetumor + tumor_classificationfa.tissue_typetumor,
  levels = design
)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

res_FA_T_vs_FA_N <- topTable(fit2, coef = "FA_T_vs_FA_N", number = Inf, sort.by = "P")
res_FA_T_vs_FA_N <- add_protein_names(res_FA_T_vs_FA_N, ann)

write_csv(
  res_FA_T_vs_FA_N,
  file.path(OUT_DIR, "single_proteins", "FA_T_vs_FA_N_annotated.csv")
)

# alias matching the object name Section D (and the rest of the old
# mass_spec_single_DUBs_nontransformed_diff.R) used
res_FA <- res_FA_T_vs_FA_N

# =============================================================================
# SECTION D: FA proteins-of-interest volcano + FA UFM1-pathway volcano
# (from mass_spec_single_DUBs_nontransformed_diff.R - logic UNCHANGED)
# =============================================================================

protein_file <- here("data", "proteins_of_interest.csv")
proteins_to_plot <- read_csv(protein_file, show_col_types = FALSE) %>%
  pull(genes) %>% unique()

pval_cutoff_poi  <- 0.05
logfc_cutoff_poi <- 1

fa_poi_volcano_df <- res_FA %>%
  mutate(
    significant = case_when(
      logFC >  logfc_cutoff_poi & adj.P.Val < pval_cutoff_poi ~ "Up",
      logFC < -logfc_cutoff_poi & adj.P.Val < pval_cutoff_poi ~ "Down",
      TRUE ~ "NS"
    )
  )

label_proteins_poi <- fa_poi_volcano_df %>%
  filter(protein %in% proteins_to_plot)

p_fa_poi <- ggplot(fa_poi_volcano_df, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = significant), alpha = 0.5, size = 1.8) +
  scale_color_manual(
    values = c("Up" = "#D55E00", "Down" = "#0072B2", "NS" = "gray70"),
    name = "Significance"
  ) +
  geom_vline(xintercept = c(-logfc_cutoff_poi, logfc_cutoff_poi), linetype = "dashed") +
  geom_hline(yintercept = -log10(pval_cutoff_poi), linetype = "dashed") +
  geom_point(
    data = label_proteins_poi,
    shape = 21, color = "black", fill = NA, stroke = 0.6, size = 2.2
  ) +
  geom_text_repel(
    data = label_proteins_poi,
    aes(label = protein),
    size = 2.8,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "gray50",
    min.segment.length = 0
  ) +
  labs(
    title = "FA-SCC tumor vs FA adjacent-normal",
    subtitle = paste0(length(unique(label_proteins_poi$protein)), " curated proteins of interest highlighted"),
    x = expression(log[2] ~ "Fold Change"),
    y = expression(-log[10] ~ "Adjusted p-value"),
    caption = paste0("Cutoffs: |log2FC| >= ", logfc_cutoff_poi, ", adj. p < ", pval_cutoff_poi,
                      " (paired limma design, res_FA)")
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
stash_plot(p_fa_poi, "fa_volcano_p005_filtered_proteins_of_interest")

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

p_fa_ufm1 <- build_gene_highlight_volcano(res_FA, "FA-SCC tumor vs FA adjacent-normal")
stash_plot(p_fa_ufm1, "fa_t_vs_fa_n_volcano_ufm1_pathway")

message("DONE - 01_FA_T_vs_FA_N.R complete. Wrote FA_T_vs_FA_N_annotated.csv ",
        "(canonical joint model); stashed 2 plots: ",
        "fa_volcano_p005_filtered_proteins_of_interest, ",
        "fa_t_vs_fa_n_volcano_ufm1_pathway.")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(OUT_DIR, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  file.path(.session_info_dir, "sessionInfo_01_FA_T_vs_FA_N.txt")
)
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_01_FA_T_vs_FA_N.txt"))
