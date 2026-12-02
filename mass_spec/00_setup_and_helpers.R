# =============================================================================
# 00_setup_and_helpers.R
# -----------------------------------------------------------------------------
# Shared setup for the figure scripts in this folder. Source this once at the
# top of any figure_3-*.R script before running it.
#
# What this does:
#   1. Defines stash_plot()/save_checkpoint()/load_checkpoint() - lightweight
#      helpers used throughout (verbatim from pub_scale_core.R; see that
#      file's own header for the full rationale - decouples plot creation
#      from export so a figure can be re-styled without re-running the
#      analysis, and lets scripts that refit the same model skip the
#      expensive duplicateCorrelation step on a second run).
#   2. Loads the FFPE mass-spec data and builds the CANONICAL joint limma
#      model used by every figure in this folder:
#           ~ tumor_classification * tissue_type
#      fit on all 21 samples, patient-blocked via duplicateCorrelation
#      (block = new_code), exactly as in the original pipeline's scripts
#      01-05 (each of those re-derives the same model; this file does it
#      once).
#   3. Extracts and writes the six named contrasts every downstream figure
#      script reads from disk as *_annotated.csv, matching the originals'
#      own file layout (single_proteins/<contrast>_annotated.csv) so the
#      figure scripts below can be dropped into the existing analysis
#      folder structure unchanged.
#
# DATA / PATHS
# -----------------------------------------------------------------------------
# The raw FFPE mass-spec inputs (report_comprehensive.csv, FFPE_cohort_R.xlsx,
# annotation_table.csv, proteins_of_interest.csv, USP28substrates.xlsx, ...)
# contain patient-level data and are therefore NOT included in this repo.
# Point RAW_DATA_DIR / PROJECT_DATA_DIR below at wherever they are kept
# locally - the sub-paths below mirror the original analysis folder layout
# exactly.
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

# ---- SET THESE FOR YOUR OWN MACHINE (or export the env vars before
# launching R) - no personal path is hardcoded here. The raw mass-spec
# input files (report_comprehensive.csv, annotation_table.csv, ...) are not
# part of this repo; either set USP28_RAW_DATA_DIR to wherever you keep
# them, or drop/symlink them into a "data_raw/" folder at the project root. -
RAW_DATA_DIR     <- Sys.getenv("USP28_RAW_DATA_DIR",
                                unset = here("data_raw"))
PROJECT_DATA_DIR <- Sys.getenv("USP28_PROJECT_DATA_DIR",
                                unset = here("data"))
OUT_DIR          <- Sys.getenv("USP28_OUT_DIR",
                                unset = here("analysis_output"))
# -----------------------------------------------------------------------------

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "single_proteins"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "figure_cache"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "checkpoints"), recursive = TRUE, showWarnings = FALSE)

options(pub_scale.cache_dir      = file.path(OUT_DIR, "figure_cache"))
options(pub_scale.checkpoint_dir = file.path(OUT_DIR, "checkpoints"))

# =============================================================================
# pub_scale_core.R helpers (verbatim)
# =============================================================================

#' Save a raw ggplot object for later re-rendering, instead of ggsave().
stash_plot <- function(plot, id,
                        cache_dir = getOption("pub_scale.cache_dir", "figure_cache")) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(plot, file.path(cache_dir, paste0(id, ".rds")))
  message("Stashed: ", id, " -> ", file.path(cache_dir, paste0(id, ".rds")))
  invisible(plot)
}

load_stashed_plot <- function(id,
                               cache_dir = getOption("pub_scale.cache_dir", "figure_cache")) {
  readRDS(file.path(cache_dir, paste0(id, ".rds")))
}

#' Fingerprint a set of files by size + mtime (not content), to detect when
#' a checkpoint is stale without re-reading potentially large inputs.
.checkpoint_fingerprint <- function(input_files) {
  missing <- !file.exists(input_files)
  if (any(missing)) {
    stop("Checkpoint input file(s) not found: ", paste(input_files[missing], collapse = ", "))
  }
  info <- file.info(input_files)
  paste(normalizePath(input_files), info$size, format(info$mtime, "%Y-%m-%d %H:%M:%OS3"),
        sep = "|", collapse = ";;")
}

save_checkpoint <- function(id, objects, input_files,
                             checkpoint_dir = getOption("pub_scale.checkpoint_dir", "checkpoints")) {
  dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
  ck <- list(fingerprint = .checkpoint_fingerprint(input_files), objects = objects, saved_at = Sys.time())
  saveRDS(ck, file.path(checkpoint_dir, paste0(id, ".rds")))
  message("Checkpoint saved: ", id, " (", paste(names(objects), collapse = ", "), ") -> ",
          file.path(checkpoint_dir, paste0(id, ".rds")))
  invisible(objects)
}

load_checkpoint <- function(id, input_files,
                             checkpoint_dir = getOption("pub_scale.checkpoint_dir", "checkpoints")) {
  path <- file.path(checkpoint_dir, paste0(id, ".rds"))
  if (!file.exists(path)) {
    message("No checkpoint yet for ", id, " - will compute from scratch.")
    return(NULL)
  }
  ck <- readRDS(path)
  if (!identical(ck$fingerprint, .checkpoint_fingerprint(input_files))) {
    message("Checkpoint for ", id, " is stale (an input file changed since it was saved) - recomputing.")
    return(NULL)
  }
  message("Checkpoint loaded: ", id, " (saved ", format(ck$saved_at), ") - skipping recomputation.")
  ck$objects
}

# =============================================================================
# SECTION 0: raw data load + prep
# Verbatim from scripts 01/02's own Section 0 (identical in both originals).
# Builds the canonical, new_code-based, all-samples expression matrix and
# sample metadata that the joint model below is fit on.
# =============================================================================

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

dat4 <- dat3 %>%
  mutate(
    sample_id = paste(new_code,
                      ifelse(tissue_type == "tumor", "T", "N"),
                      sep = "_")
  )

sample_info_all <- dat4 %>%
  group_by(sample_id) %>%
  summarise(
    sample_name = first(sample_name),
    tumor_classification = first(tumor_classification),
    tissue_type = first(tissue_type),
    new_code = first(new_code),
    .groups = "drop"
  )
write_csv(sample_info_all, file.path(OUT_DIR, "sample_info_all.csv"))

expr_mat_all <- dcast(
  dat4,
  protein_ids ~ sample_id,
  value.var = "pg_log2_imputed",
  fun.aggregate = mean
)
rownames(expr_mat_all) <- expr_mat_all$protein_ids
expr_mat_all <- expr_mat_all[, -1]
expr_mat_all <- as.matrix(expr_mat_all)
storage.mode(expr_mat_all) <- "numeric"

write_csv(data.frame(protein_ids = rownames(expr_mat_all), expr_mat_all, check.names = FALSE),
          file.path(OUT_DIR, "expr_mat_all.csv"))

idx <- match(colnames(expr_mat_all), sample_info_all$sample_id)
if (any(is.na(idx))) stop("Mismatch between expression matrix and sample_info!")
sample_info_all <- sample_info_all[idx, ]

sample_info_all$tumor_classification <- factor(sample_info_all$tumor_classification, levels = c("sporadic", "fa"))
sample_info_all$tissue_type <- factor(sample_info_all$tissue_type, levels = c("adj. nt", "tumor"))

ann <- clean_names(read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv"), header = TRUE))
names(ann)[names(ann) == "genes"] <- "protein"

add_protein_names <- function(tt, ann) {
  tt %>% rownames_to_column("protein_ids") %>% left_join(ann, by = "protein_ids")
}

# gene-symbol-collapsed expression matrix (mean across protein_ids sharing a
# gene symbol) - used by every GSVA/heatmap figure script (3-17D, 3-18).
expr_gene_df_all <- as.data.frame(expr_mat_all) %>%
  rownames_to_column("protein_ids") %>%
  left_join(ann %>% dplyr::select(protein_ids, protein), by = "protein_ids") %>%
  filter(!is.na(protein), protein != "") %>%
  group_by(protein) %>%
  summarise(across(where(is.numeric), mean), .groups = "drop")
expr_gene_all <- as.matrix(expr_gene_df_all[, -1])
rownames(expr_gene_all) <- expr_gene_df_all$protein
storage.mode(expr_gene_all) <- "numeric"

# =============================================================================
# SECTION C: canonical joint model (duplicateCorrelation-blocked limma,
# ~ tumor_classification * tissue_type, all 21 samples) + the six named
# contrasts used across the figure scripts in this folder.
#
# Coefficients of `design` (reference levels: sporadic, adj. nt):
#   (Intercept)                              = sporadic adj.nt mean
#   tumor_classificationfa                   = FA vs sporadic, in adj.nt
#   tissue_typetumor                         = tumor vs adj.nt, in sporadic
#   tumor_classificationfa.tissue_typetumor  = FA-vs-sporadic interaction
#     ("DeltaDelta": how much MORE (or less) the tumor-vs-adj.nt effect is
#     in FA than in sporadic)
#
# From these four coefficients, by standard 2x2-factorial contrast algebra:
#   FA_T_vs_FA_N     = tissue_typetumor + interaction        (tumor effect, in FA)
#   SP_T_vs_SP_N     = tissue_typetumor                       (tumor effect, in sporadic)
#   FA_N_vs_SP_N     = tumor_classificationfa                 (cohort effect, in adj.nt)
#   FA_T_vs_SP_T     = tumor_classificationfa + interaction   (cohort effect, in tumor)
#   DeltaDelta       = interaction
#   Combined_T_vs_TF = tissue_typetumor + 0.5*interaction     (pooled/average tumor effect)
#
# FA_T_vs_FA_N, SP_T_vs_SP_N and DeltaDelta/Combined_T_vs_TF contrasts are
# verbatim from the original scripts 01, 02 and 05 (Section A) respectively.
# FA_N_vs_SP_N and FA_T_vs_SP_T are the two remaining contrasts needed by
# figure_3-15 (script 08's 5-contrast power analysis uses all five
# tumor_classification x tissue_type contrasts); they were not re-read from
# scripts 03/04 in this trimming pass, but follow directly and unambiguously
# from the design-matrix algebra above (standard limma factorial-design
# contrast construction) - flagged here for transparency rather than claimed
# as a verbatim copy of 03/04's own code.
# =============================================================================

.ckpt <- load_checkpoint("canonical_joint_model", .canonical_inputs)

if (!is.null(.ckpt)) {

  design <- .ckpt$design; corfit <- .ckpt$corfit; fit <- .ckpt$fit

} else {

  design <- model.matrix(~ tumor_classification * tissue_type, data = sample_info_all)
  colnames(design) <- make.names(colnames(design))

  corfit <- duplicateCorrelation(expr_mat_all, design, block = sample_info_all$new_code)
  fit <- lmFit(expr_mat_all, design, block = sample_info_all$new_code, correlation = corfit$consensus)
  fit <- eBayes(fit)

  save_checkpoint("canonical_joint_model", list(design = design, corfit = corfit, fit = fit),
                   .canonical_inputs)
}

contrast_matrix <- makeContrasts(
  FA_T_vs_FA_N     = tissue_typetumor + tumor_classificationfa.tissue_typetumor,
  SP_T_vs_SP_N     = tissue_typetumor,
  FA_N_vs_SP_N     = tumor_classificationfa,
  FA_T_vs_SP_T     = tumor_classificationfa + tumor_classificationfa.tissue_typetumor,
  DeltaDelta       = tumor_classificationfa.tissue_typetumor,
  Combined_T_vs_TF = tissue_typetumor + 0.5 * tumor_classificationfa.tissue_typetumor,
  levels = design
)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

CONTRAST_NAMES <- c("FA_T_vs_FA_N", "SP_T_vs_SP_N", "FA_N_vs_SP_N",
                     "FA_T_vs_SP_T", "DeltaDelta", "Combined_T_vs_TF")

for (nm in CONTRAST_NAMES) {
  res <- topTable(fit2, coef = nm, number = Inf, sort.by = "P")
  res <- add_protein_names(res, ann)
  write_csv(res, file.path(OUT_DIR, "single_proteins", paste0(nm, "_annotated.csv")))
}

message("00_setup_and_helpers.R complete. Canonical joint model fit; wrote ",
        length(CONTRAST_NAMES), " annotated contrast tables to ",
        file.path(OUT_DIR, "single_proteins"), ".")

# convenience re-reads, named the way the original figure scripts expect
res_FA <- read_csv(file.path(OUT_DIR, "single_proteins", "FA_T_vs_FA_N_annotated.csv"), show_col_types = FALSE)
res_SP <- read_csv(file.path(OUT_DIR, "single_proteins", "SP_T_vs_SP_N_annotated.csv"), show_col_types = FALSE)

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(OUT_DIR, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  file.path(.session_info_dir, "sessionInfo_00_setup_and_helpers.txt")
)
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_00_setup_and_helpers.txt"))
