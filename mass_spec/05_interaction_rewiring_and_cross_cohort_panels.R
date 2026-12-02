#Script name: 05_interaction_rewiring_and_cross_cohort_panels
#
# =============================================================================
# This script owns every analysis that (a) looks at the FA-vs-sporadic
# INTERACTION/DeltaDelta effect itself, or (b) places a FA-cohort result and
# a sporadic-cohort result side by side ("cross-cohort") rather than testing
# one single contrast - which is what scripts 01-04 each do. Concretely:
#
#   Section 0  - canonical raw-data prep (identical to 01/02/03/04's own
#                Section 0; needed because Section A below re-fits the
#                canonical joint model).
#   Section A  - canonical joint model, interaction contrasts ONLY
#                (DeltaDelta, Combined_T_vs_TF). See "WHY SECTION A EXISTS"
#                below - this is new scaffolding, not a verbatim port.
#   Section B  - paired_limma_plot_<protein> family (per-protein FA+SP
#                paired dumbbell plots with limma p-values).
#   Section C  - DUB cross-cohort panels (count / top-significant dot /
#                top-upregulated dot / effect-size dot). Two never-saved
#                exploratory plots from the source script are dropped - see
#                "DROPPED CONTENT" below.
#   Section D  - EMT-marker cross-cohort panel (count + dot, tumor-only).
#   Section E  - Cell-adhesion-protein cross-cohort panel (count + dot,
#                tumor-only).
#   Section F  - Exploratory Hallmark/KEGG + curated-gene-list GSEA dot
#                plots ("Option 1/2/3"), now properly stash_plot()'d.
#   Section G  - Inflammatory-signalling programme comparison (adj.nt vs
#                tumor) + the TNFA/NFKB single-pathway check.
#   Section H  - deltadelta_analysis_allsamples.R in full: the Welch-test
#                "interaction_delta" DeltaDelta (a THIRD, statistically
#                distinct DeltaDelta definition - see flag below), its
#                volcano/concordance/concordance-zoom-triptych, GSEA on
#                interaction_delta, the all-samples GSVA heatmap, and the
#                Section-8 FA-vs-SP "pathway rewiring" re-analysis.
#   Section I  - dub_per_sample_recurrence.R in full (per-PATIENT, not
#                per-cohort-mean, DUB recurrence: histogram/UpSet/heatmap/
#                scatter), architecture preserved as-is (direct PDF export
#                to CLAUDE_R/, bypassing stash_plot() - see note below).
#   Section J  - from ddr_lineage_usp28_downstream_analyses.R: ONLY the DDR
#                concordance plot (6b) and the USP28-vs-substrate correlation
#                (7), which are the two pieces of that script that are
#                cross-cohort comparisons rather than all-samples pathway/
#                heatmap summaries (those stay in 06). Architecture preserved
#                as-is (save_nature_figure()/direct ggsave(), not
#                stash_plot() - see note below).
#
# RUN ORDER: this script is NOT standalone end-to-end. It depends on 01, 02,
# 03 and 04 having already been run at least once (it reads their
# FA_T_vs_FA_N_annotated.csv / SP_T_vs_SP_N_annotated.csv / FA_N_vs_SP_N_
# annotated.csv / immune_programme_summary.csv, plus the OLD UNPAIRED Section-
# A outputs fa_TvsTF_unpaired_annotated.csv / sp_TvsTF_annotated_unpaired.csv
# that 01/02 also write). Section 0 and Section A of THIS script are
# standalone (only need the raw MS report), but nothing past Section A is.
# 
#
# THREE DIFFERENT "DeltaDelta" QUANTITIES IN THIS SCRIPT - DO NOT CONFLATE:
#   1) Section A's `DeltaDelta` = the canonical joint-model interaction
#      CONTRAST (tumor_classificationfa.tissue_typetumor), fit jointly with
#      every other contrast in 01-04, moderated by limma's eBayes across all
#      samples at once. This is THE statistically correct interaction term
#      and is what ddr_lineage_usp28_downstream_analyses.R's contrast_tabs
#      expects as "DeltaDelta_annotated.csv".
#   2) Section H's `interaction_delta` (deltadelta_analysis_allsamples.R,
#      run_interaction()) = logFC_FA - logFC_SP computed by combining TWO
#      SEPARATE, OLD, UNPAIRED per-cohort models (01/02's Section A), with
#      its own ad hoc Welch-Satterthwaite t-test. This is NOT the same model
#      and can disagree with (1) in sign, magnitude or significance for any
#      given protein. Ported here verbatim (unmerged) per the original
#      script's own corrected-statistics comments - flagging, not unifying,
#      per the "flag, don't silently fix" principle already applied to the
#      other pre-existing asymmetries in 01-04.
#   3) Section H's Section-8 "rewiring" re-analysis has NO single DeltaDelta
#      number at all - it deliberately separates FA-only and SP-only GSEA and
#      compares their NES values (NES_diff), by design, to avoid collapsing
#      direction information the way (1) and (2) do.
#
# =============================================================================

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(janitor)
library(reshape2)
library(limma)
library(here)
library(readxl)
library(tibble)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(forcats)
library(patchwork)
library(fgsea)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(GSVA)
library(pheatmap)
library(UpSetR)
library(BiocParallel)

register(SerialParam())   # single-threaded: avoids serialize()/connection crash

# --- pub_scale: stash plots instead of exporting directly -----------------
# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).
options(pub_scale.cache_dir = file.path(OUT_DIR, "figure_cache"))

# copied verbatim from mass_spec_FA_T_vs_sp_T.R / ddr_lineage_usp28_
# downstream_analyses.R - lives locally in each script, not in
# pub_scale_core.R, so this script needs its own copy too.
theme_nature <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.title = element_text(colour = "black"),
      axis.text  = element_text(colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 1),
      legend.title = element_text(face = "bold"),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

tidy_name <- function(x) gsub("_", " ", sub("^(HALLMARK|KEGG|REACTOME|GOBP)_", "", x))

out_dir5  <- file.path(OUT_DIR, "interaction_rewiring_and_cross_cohort")
dir.create(out_dir5, recursive = TRUE, showWarnings = FALSE)

sp_dir <- file.path(OUT_DIR, "single_proteins")

# ---- CHECKPOINT (see pub_scale_core.R): Section A's canonical joint-model
# fit below (duplicateCorrelation + lmFit + eBayes, the slow step - NOT
# Section 0's data load, which still runs every time so its files stay
# freshly written) is byte-identical to every other 01-05 script's own copy.
# Fingerprinted on the same ultimate raw inputs as 01-04 (report_
# comprehensive.csv/FFPE_cohort_R.xlsx/annotation_table.csv), even though
# this script reads the already-derived dat4.csv rather than rebuilding it -
# dat4.csv is itself a deterministic function of those raw files, so the fit
# is identical either way, and using the same fingerprint list is what lets
# this script reuse a checkpoint saved by 01/02/03/04 (or vice versa).
options(pub_scale.checkpoint_dir = file.path(OUT_DIR, "checkpoints"))
.canonical_inputs <- c(
  file.path(RAW_DATA_DIR, "report_comprehensive.csv"),
  file.path(PROJECT_DATA_DIR, "FFPE_cohort_R.xlsx"),
  file.path(RAW_DATA_DIR, "annotation_table.csv")
)

# =============================================================================
# SECTION 0: canonical raw-data prep - byte-identical to 01/02/03/04's own
# Section 0 (needed here because Section A re-fits the canonical joint model).
# =============================================================================

dat4 <- read_csv(
  file.path(OUT_DIR, "FA_vs_adj_nt", "dat4.csv")
)

sample_info <- dat4 %>%
  group_by(sample_id) %>%
  summarise(
    sample_name = first(sample_name),
    new_code = first(new_code),
    tumor_classification = first(tumor_classification),
    tissue_type = first(tissue_type),
    .groups = "drop"
  )

write_csv(
  sample_info,
  file.path(OUT_DIR, "sample_info_all.csv")
)

sample_info <- read_csv(
  file.path(OUT_DIR, "sample_info_all.csv"),
  show_col_types = FALSE
)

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

expr_mat_df <- data.frame(
  protein_ids = rownames(expr_mat),
  expr_mat,
  check.names = FALSE
)
write_csv(
  expr_mat_df,
  file.path(OUT_DIR, "FA_vs_adj_nt", "expr_mat_all.csv")
)

idx <- match(colnames(expr_mat), sample_info$sample_id)
if (any(is.na(idx))) stop("Mismatch between expression matrix and sample_info!")
sample_info <- sample_info[idx, ]

sample_info$tumor_classification <- factor(
  sample_info$tumor_classification,
  levels = c("sporadic", "fa")
)
sample_info$tissue_type <- factor(
  sample_info$tissue_type,
  levels = c("adj. nt", "tumor")
)

.ckpt <- load_checkpoint("canonical_joint_model", .canonical_inputs)

if (!is.null(.ckpt)) {

  design <- .ckpt$design; corfit <- .ckpt$corfit; fit <- .ckpt$fit

} else {

design <- model.matrix(~ tumor_classification * tissue_type, data = sample_info)
colnames(design) <- make.names(colnames(design))

corfit <- duplicateCorrelation(expr_mat, design, block = sample_info$new_code)
fit <- lmFit(expr_mat, design, block = sample_info$new_code, correlation = corfit$consensus)
fit <- eBayes(fit)

save_checkpoint("canonical_joint_model", list(design = design, corfit = corfit, fit = fit),
                .canonical_inputs)

} # end if/else on checkpoint - canonical joint model fit

ann <- clean_names(read.csv(
  file.path(RAW_DATA_DIR, "annotation_table.csv"),
  header = TRUE
))
names(ann)[names(ann) == "genes"] <- "protein"

add_protein_names <- function(tt, ann) {
  tt %>% rownames_to_column("protein_ids") %>% left_join(ann, by = "protein_ids")
}


# =============================================================================
# SECTION A: canonical joint model - INTERACTION CONTRASTS ONLY
# (DeltaDelta, Combined_T_vs_TF). See "WHY SECTION A EXISTS" in the header.
# =============================================================================

contrast_matrix_A <- makeContrasts(
  DeltaDelta       = tumor_classificationfa.tissue_typetumor,
  Combined_T_vs_TF = tissue_typetumor + 0.5 * tumor_classificationfa.tissue_typetumor,
  levels = design
)

fit2_A <- contrasts.fit(fit, contrast_matrix_A)
fit2_A <- eBayes(fit2_A)

res_DeltaDelta       <- topTable(fit2_A, coef = "DeltaDelta",       number = Inf, sort.by = "P")
res_Combined_T_vs_TF <- topTable(fit2_A, coef = "Combined_T_vs_TF", number = Inf, sort.by = "P")

res_DeltaDelta       <- add_protein_names(res_DeltaDelta, ann)
res_Combined_T_vs_TF <- add_protein_names(res_Combined_T_vs_TF, ann)

write_csv(res_DeltaDelta,       file.path(sp_dir, "DeltaDelta_annotated.csv"))
write_csv(res_Combined_T_vs_TF, file.path(sp_dir, "Combined_T_vs_TF_annotated.csv"))


# =============================================================================
# SECTION B: paired_limma_plot_<protein> family
# Ported verbatim from mass_spec_single_DUBs_nontransformed_diff.R, lines
# 198-377. One dumbbell plot per protein of interest, FA + sporadic side by
# side, annotated with each cohort's own SP_T_vs_SP_N / FA_T_vs_FA_N limma
# p-value (from 02 / 01 respectively - must have been run already).
# =============================================================================

protein_file <- here("data", "proteins_of_interest.csv")
outdir_B <- file.path(OUT_DIR, "single_protein_plots")
if (!dir.exists(outdir_B)) dir.create(outdir_B, recursive = TRUE)

proteins_to_plot <- read_csv(protein_file, show_col_types = FALSE) %>%
  pull(genes) %>%
  unique()

res_SP <- read_csv(file.path(sp_dir, "SP_T_vs_SP_N_annotated.csv"), show_col_types = FALSE)
res_FA <- read_csv(file.path(sp_dir, "FA_T_vs_FA_N_annotated.csv"), show_col_types = FALSE)

get_limma_stats <- function(protein_name) {
  sp <- res_SP %>%
    filter(protein == protein_name) %>%
    transmute(genes = protein_name, cohort = "sporadic", limma_coef = "SP_T_vs_SP_N",
              limma_logFC = logFC, limma_p = P.Value, limma_adj_p = adj.P.Val)
  fa <- res_FA %>%
    filter(protein == protein_name) %>%
    transmute(genes = protein_name, cohort = "fa", limma_coef = "FA_T_vs_FA_N",
              limma_logFC = logFC, limma_p = P.Value, limma_adj_p = adj.P.Val)
  bind_rows(sp, fa)
}

plot_one_protein <- function(protein_name) {

  df <- dat4 %>%
    filter(genes == protein_name) %>%
    mutate(
      cohort = factor(tumor_classification, levels = c("sporadic", "fa")),
      tissue = factor(tissue_type, levels = c("adj. nt", "tumor"), labels = c("adj. nt", "tumor"))
    )
  if (nrow(df) == 0) { message("Skipping ", protein_name, ": no data."); return(NULL) }

  paired_df <- df %>%
    group_by(new_code, cohort) %>%
    filter(n_distinct(tissue) == 2) %>%
    ungroup()
  if (nrow(paired_df) == 0) { message("Skipping ", protein_name, ": no paired samples."); return(NULL) }

  unpaired_df <- df %>%
    anti_join(paired_df %>% distinct(new_code, cohort, tissue), by = c("new_code", "cohort", "tissue"))

  limma_df <- get_limma_stats(protein_name)
  if (nrow(limma_df) == 0) { message("Skipping ", protein_name, ": no limma stats found."); return(NULL) }

  y_top <- df %>% group_by(cohort) %>% summarise(y_top = max(pg_log2_imputed, na.rm = TRUE), .groups = "drop")
  y_pos <- max(y_top$y_top) + 0.12

  limma_annot <- limma_df %>%
    mutate(group1 = "adj. nt", group2 = "tumor",
           label = paste0("limma p = ", signif(limma_p, 3)), y.position = y_pos)

  p <- ggplot() +
    geom_line(data = paired_df, aes(x = tissue, y = pg_log2_imputed, group = new_code, color = cohort),
              alpha = 0.5, linewidth = 0.8) +
    geom_point(data = paired_df, aes(x = tissue, y = pg_log2_imputed, color = cohort),
               position = position_dodge(width = 0.25), size = 3) +
    geom_point(data = unpaired_df, aes(x = tissue, y = pg_log2_imputed, color = cohort),
               position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.25),
               size = 3, shape = 1, stroke = 1) +
    facet_wrap(~cohort, nrow = 1) +
    stat_pvalue_manual(limma_annot, label = "label", xmin = "group1", xmax = "group2",
                        y.position = "y.position", tip.length = 0.01, size = 4.5) +
    scale_color_manual(values = c("sporadic" = "#a0a0a4", "fa" = "#800080"), labels = c("Sporadic", "FA")) +
    scale_x_discrete(expand = expansion(mult = c(0.03, 0.03))) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.10))) +
    labs(title = protein_name, x = NULL, y = "log2 abundance", color = "Cohort") +
    theme_bw(base_size = 15) +
    theme(strip.background = element_blank(), strip.text = element_blank(),
          legend.position = "right", legend.title = element_blank(),
          panel.spacing = unit(0.5, "lines"), plot.margin = margin(5.5, 5.5, 5.5, 5.5))

  stash_plot(p, paste0("paired_limma_plot_", protein_name))
  write_csv(limma_df, file.path(outdir_B, paste0(protein_name, "_limma_stats.csv")))
  p
}

plots_B <- lapply(proteins_to_plot, plot_one_protein)
names(plots_B) <- proteins_to_plot


# =============================================================================
# SECTION C: DUB cross-cohort panels
# Ported from mass_spec_single_DUBs_nontransformed_diff.R, lines 518-859.
# `p_frac` and `p_hist` dropped - see "DROPPED CONTENT" in the header.
# =============================================================================

fa <- read_csv(file.path(sp_dir, "FA_T_vs_FA_N_annotated.csv"), show_col_types = FALSE)
sp <- read_csv(file.path(sp_dir, "SP_T_vs_SP_N_annotated.csv"), show_col_types = FALSE)

#-- proportion plot: what fraction of detected DUBs are upregulated? -------
# Replaces the old raw-count bar plot (count_plot_DUB_upregulation). Stacked
# bars: "significant & up" (adj.P.Val < sig_cut, logFC > 0) plus "n.s. but
# sufficiently elevated" (logFC > ns_lfc_cut, not significant) as a % of all
# DUBs detected in that contrast.
# GENE SET: this and every other DUB plot in this script now use ONLY the
# official MSigDB GOMF_DEUBIQUITINASE_ACTIVITY set (GO:0101005, C5:GO:MF),
# pulled live via msigdbr (not hardcoded) so it stays current with whatever
# msigdbr version/install is in use - column names differ across msigdbr
# versions, so they're detected the same way Section F (below) detects them.
# The earlier self-curated data/DUBs.csv list (63 detected proteins) has
# been retired from this script entirely per Viola's decision - every block
# that used to read DUBs.csv or filter on it has been switched to
# `dub_list_official` (121 genes, 65 detected) instead; see the per-section
# notes at Section H's zoom triptych and Section I for the two places this
# touched code outside this section.
# NOTE: the old plot's "Up in both" bar has no natural slot in a %-stacked
# layout and was dropped here; ask Viola if she wants that overlap count
# added back as an annotation.
sig_cut    <- 0.05   # adj.P.Val threshold for "significant"
ns_lfc_cut <- 0.5    # logFC threshold above which an n.s. DUB still counts as "elevated"

m_all_C   <- msigdbr::msigdbr(species = "Homo sapiens")
sym_col_C <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all_C))[1]
dub_list_official <- m_all_C %>%
  filter(gs_name == "GOMF_DEUBIQUITINASE_ACTIVITY") %>%
  pull(.data[[sym_col_C]]) %>%
  unique() %>%
  sort()
if (length(dub_list_official) == 0) {
  stop("GOMF_DEUBIQUITINASE_ACTIVITY not found in this msigdbr version/install; ",
       "every DUB plot in this script depends on dub_list_official now that the ",
       "self-curated DUBs.csv list has been retired, so this can no longer be a ",
       "soft warning - fix the msigdbr install/version before re-running.")
}

classify_dub_set <- function(df, gene_list) {
  sub <- df %>% filter(protein %in% gene_list) %>% drop_na(logFC, adj.P.Val)
  n_detected <- n_distinct(sub$protein)
  n_sig <- sub %>% filter(logFC > 0, adj.P.Val < sig_cut) %>% pull(protein) %>% n_distinct()
  n_ns  <- sub %>% filter(logFC > ns_lfc_cut, adj.P.Val >= sig_cut) %>% pull(protein) %>% n_distinct()
  tibble(n_detected = n_detected, n_sig = n_sig, n_ns = n_ns)
}

dub_prop_df <- bind_rows(
  classify_dub_set(fa, dub_list_official) %>% mutate(contrast = "FA T vs FA TF"),
  classify_dub_set(sp, dub_list_official) %>% mutate(contrast = "Sporadic T vs TF")
) %>%
  mutate(
    pct_sig  = 100 * n_sig / n_detected,
    pct_ns   = 100 * n_ns  / n_detected,
    contrast = factor(contrast, levels = c("FA T vs FA TF", "Sporadic T vs TF"))
  )

# long format with explicit stacking bounds (sig at the bottom, n.s. on top)
dub_prop_seg <- bind_rows(
  dub_prop_df %>% transmute(contrast, n_detected, status = "sig", n = n_sig, ymin = 0, ymax = pct_sig),
  dub_prop_df %>% transmute(contrast, n_detected, status = "ns", n = n_ns, ymin = pct_sig, ymax = pct_sig + pct_ns)
) %>%
  mutate(
    fill_key = case_when(
      contrast == "FA T vs FA TF" & status == "sig"      ~ "FA - significant & up",
      contrast == "FA T vs FA TF" & status == "ns"       ~ "FA - n.s., elevated",
      contrast == "Sporadic T vs TF" & status == "sig"   ~ "Sporadic - significant & up",
      contrast == "Sporadic T vs TF" & status == "ns"    ~ "Sporadic - n.s., elevated"
    ),
    fill_key = factor(fill_key, levels = c(
      "FA - significant & up", "FA - n.s., elevated",
      "Sporadic - significant & up", "Sporadic - n.s., elevated"
    )),
    x_num = as.numeric(contrast)
  )

col_fa <- "#800080"
col_sp <- "#a0a0a4"
lighten_color <- function(hex, amount = 0.55) {
  v <- col2rgb(hex) / 255
  v <- v + (1 - v) * amount
  rgb(v[1], v[2], v[3])
}
col_fa_ns <- lighten_color(col_fa, 0.60)
col_sp_ns <- lighten_color(col_sp, 0.55)

dub_prop_totals <- dub_prop_df %>% mutate(pct_total = pct_sig + pct_ns)

p_dub_proportion <- ggplot() +
  geom_rect(data = dub_prop_seg,
            aes(xmin = x_num - 0.32, xmax = x_num + 0.32, ymin = ymin, ymax = ymax, fill = fill_key),
            color = "black", linewidth = 0.3) +
  geom_text(data = dub_prop_seg %>% filter(status == "sig"),
            aes(x = x_num, y = (ymin + ymax) / 2, label = n),
            color = "white", fontface = "bold", size = 3.6) +
  geom_text(data = dub_prop_seg %>% filter(status == "ns"),
            aes(x = x_num, y = (ymin + ymax) / 2, label = n),
            color = "black", size = 3.6) +
  geom_text(data = dub_prop_totals,
            aes(x = as.numeric(contrast), y = pct_total + 3, label = sprintf("%.0f%% of %d", pct_total, n_detected)),
            size = 3, vjust = 0) +
  scale_x_continuous(breaks = c(1, 2), labels = levels(dub_prop_df$contrast),
                      expand = expansion(add = 0.6)) +
  scale_fill_manual(values = c(
    "FA - significant & up"      = col_fa,
    "FA - n.s., elevated"        = col_fa_ns,
    "Sporadic - significant & up" = col_sp,
    "Sporadic - n.s., elevated"   = col_sp_ns
  ), name = NULL) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom", legend.direction = "horizontal") +
  labs(x = NULL, y = "% of detected DUBs upregulated",
       title = "DUB upregulation (GOMF_DEUBIQUITINASE_ACTIVITY, official MSigDB set)")

stash_plot(p_dub_proportion, "dub_upregulation_proportion_official")

write_csv(
  dub_prop_df %>% select(contrast, n_detected, n_sig, n_ns, pct_sig, pct_ns),
  file.path(out_dir5, "dub_upregulation_proportion_official_table.csv")
)

#-- cancer-relevant DUB tier: literature-curated 24-gene list --------------
# Built for the "are cancer-relevant DUBs preferentially upregulated?"
# question Viola raised. This is a literature-grounded tier (reviews +
# individual papers + domain knowledge on which DUBs are reported to drive
# proliferation, survival, DNA-damage response, proteasomal stress, or act
# as tumor suppressors), NOT an exhaustive/systematic DepMap-style pull -
# see chat discussion for sourcing and limitations. USP7/USP22/USP28/USP39
# (the 4 originally highlighted for follow-up assays) are flagged as
# `priority` so they stay visually distinguishable within the tier.
cancer_relevant_dubs <- tribble(
  ~protein,  ~evidence,
  "BAP1",    "Tumor suppressor",
  "BRCC3",   "DNA damage (BRCA1-A)",
  "COPS5",   "Oncoprotein (p27 degradation)",
  "CYLD",    "Tumor suppressor",
  "OTUB1",   "DNA damage / MYC",
  "OTULIN",  "NF-κB signaling",
  "PSMD14",  "Proteasome / drug target",
  "SENP1",   "HIF1α / AR",
  "SENP3",   "ROS / ribosome biogenesis",
  "STAMBP",  "HNSCC dependency",
  "UCHL1",   "Pro-metastatic",
  "UCHL5",   "Proteasome / drug target",
  "USP7",    "MDM2 / p53",
  "USP8",    "EGFR trafficking",
  "USP9X",   "MCL1 / survival",
  "USP10",   "p53 / autophagy",
  "USP14",   "Proteasome / drug target",
  "USP15",   "TGFβ / MDM2",
  "USP22",   "SAGA / MYC / stemness",
  "USP24",   "Lung cancer",
  "USP28",   "MYC / ΔNp63",
  "USP36",   "MYC",
  "USP39",   "Spliceosome / mTORC2",
  "USP47",   "Base excision repair"
) %>%
  mutate(priority = protein %in% c("USP7", "USP22", "USP28", "USP39"))

cancer_relevant_list <- cancer_relevant_dubs$protein

#-- Option A: proportion upregulated, all DUBs vs cancer-relevant tier -----
# Two facets, FA/Sporadic bars in each: left = ALL detected DUBs from the
# official GOMF_DEUBIQUITINASE_ACTIVITY set (unfiltered), right = the
# cancer-relevant tier only. Same %-stacked logic as the proportion plot
# above (sig_cut / ns_lfc_cut). This replaces the earlier "cancer-relevant
# vs rest" 4-bar layout per Viola's request, and (like every other DUB plot
# in this script) now runs on dub_list_official rather than the retired
# self-curated DUBs.csv list.
dub_tier_prop_df <- bind_rows(
  classify_dub_set(fa, dub_list_official) %>% mutate(cohort = "FA",       tier = "All detected DUBs"),
  classify_dub_set(sp, dub_list_official) %>% mutate(cohort = "Sporadic", tier = "All detected DUBs"),
  classify_dub_set(fa, intersect(dub_list_official, cancer_relevant_list)) %>% mutate(cohort = "FA",       tier = "Cancer-relevant tier"),
  classify_dub_set(sp, intersect(dub_list_official, cancer_relevant_list)) %>% mutate(cohort = "Sporadic", tier = "Cancer-relevant tier")
) %>%
  mutate(
    pct_sig = 100 * n_sig / n_detected,
    pct_ns  = 100 * n_ns  / n_detected,
    cohort  = factor(cohort, levels = c("FA", "Sporadic")),
    tier    = factor(tier, levels = c("All detected DUBs", "Cancer-relevant tier")),
    x_num   = as.numeric(cohort)
  )

dub_tier_seg <- bind_rows(
  dub_tier_prop_df %>% transmute(tier, cohort, x_num, n_detected, status = "sig", n = n_sig, ymin = 0, ymax = pct_sig),
  dub_tier_prop_df %>% transmute(tier, cohort, x_num, n_detected, status = "ns", n = n_ns, ymin = pct_sig, ymax = pct_sig + pct_ns)
) %>%
  mutate(
    fill_key = case_when(
      cohort == "FA" & status == "sig"       ~ "FA - significant & up",
      cohort == "FA" & status == "ns"        ~ "FA - n.s., elevated",
      cohort == "Sporadic" & status == "sig" ~ "Sporadic - significant & up",
      cohort == "Sporadic" & status == "ns"  ~ "Sporadic - n.s., elevated"
    ),
    fill_key = factor(fill_key, levels = c(
      "FA - significant & up", "FA - n.s., elevated",
      "Sporadic - significant & up", "Sporadic - n.s., elevated"
    ))
  )

dub_tier_totals <- dub_tier_prop_df %>% mutate(pct_total = pct_sig + pct_ns)

p_dub_cancer_relevant_proportion <- ggplot() +
  geom_rect(data = dub_tier_seg,
            aes(xmin = x_num - 0.32, xmax = x_num + 0.32, ymin = ymin, ymax = ymax, fill = fill_key),
            color = "black", linewidth = 0.3) +
  geom_text(data = dub_tier_seg %>% filter(status == "sig"),
            aes(x = x_num, y = (ymin + ymax) / 2, label = n),
            color = "white", fontface = "bold", size = 3.6) +
  geom_text(data = dub_tier_seg %>% filter(status == "ns"),
            aes(x = x_num, y = (ymin + ymax) / 2, label = n),
            color = "black", size = 3.6) +
  geom_text(data = dub_tier_totals,
            aes(x = x_num, y = pct_total + 3, label = sprintf("%.0f%% of %d", pct_total, n_detected)),
            size = 3, vjust = 0) +
  scale_x_continuous(breaks = c(1, 2), labels = levels(dub_tier_prop_df$cohort),
                      expand = expansion(add = 0.6)) +
  scale_fill_manual(values = c(
    "FA - significant & up"       = col_fa,
    "FA - n.s., elevated"         = col_fa_ns,
    "Sporadic - significant & up" = col_sp,
    "Sporadic - n.s., elevated"   = col_sp_ns
  ), name = NULL) +
  facet_wrap(~ tier, nrow = 1) +
  coord_cartesian(ylim = c(0, 70)) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom", legend.direction = "horizontal") +
  labs(x = NULL, y = "% of detected DUBs upregulated",
       title = "All detected DUBs vs the cancer-relevant tier",
       subtitle = paste0(length(cancer_relevant_list),
                          "-gene literature-curated cancer-relevant tier"))

stash_plot(p_dub_cancer_relevant_proportion, "dub_cancer_relevant_proportion_bars")

write_csv(
  dub_tier_prop_df %>% select(tier, cohort, n_detected, n_sig, n_ns, pct_sig, pct_ns),
  file.path(out_dir5, "dub_cancer_relevant_proportion_bars_table.csv")
)

#-- Option C: volcano-style overview, cancer-relevant tier highlighted -----
# All detected DUBs (official GOMF_DEUBIQUITINASE_ACTIVITY set) per cohort,
# grey background points; the cancer-relevant tier drawn on top in cohort
# color and labelled with ggrepel so labels don't collide in the dense
# low-logFC cluster (the matplotlib mockup version of this plot had
# unresolved label collisions - ggrepel solves that here).
dub_volcano_df <- bind_rows(
  fa %>% filter(protein %in% dub_list_official) %>% transmute(protein, cohort = "FA", logFC, adj.P.Val),
  sp %>% filter(protein %in% dub_list_official) %>% transmute(protein, cohort = "Sporadic", logFC, adj.P.Val)
) %>%
  drop_na(logFC, adj.P.Val) %>%
  left_join(cancer_relevant_dubs %>% select(protein, priority), by = "protein") %>%
  mutate(
    cohort = factor(cohort, levels = c("FA", "Sporadic")),
    priority = replace_na(priority, FALSE),
    is_cancer_relevant = protein %in% cancer_relevant_list,
    neg_log10_padj = -log10(pmax(adj.P.Val, 1e-10))
  )

p_dub_cancer_relevant_volcano <- ggplot() +
  geom_point(data = dub_volcano_df %>% filter(!is_cancer_relevant),
             aes(x = logFC, y = neg_log10_padj),
             color = "grey70", size = 1.6, alpha = 0.7) +
  geom_point(data = dub_volcano_df %>% filter(is_cancer_relevant),
             aes(x = logFC, y = neg_log10_padj, fill = cohort),
             shape = 21, color = "black", size = 3, stroke = 0.4) +
  ggrepel::geom_text_repel(
    data = dub_volcano_df %>% filter(is_cancer_relevant),
    aes(x = logFC, y = neg_log10_padj, label = protein, fontface = ifelse(priority, "bold", "plain")),
    size = 3, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.3, seed = 1
  ) +
  geom_hline(yintercept = -log10(sig_cut), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("FA" = col_fa, "Sporadic" = col_sp), name = NULL) +
  facet_wrap(~ cohort, nrow = 1) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom") +
  labs(x = "log2FC (Tumor vs Adj nt)", y = expression(-log[10]~"(adj. P value)"),
       title = "Cancer-relevant DUBs highlighted among all detected DUBs",
       subtitle = paste0(length(cancer_relevant_list),
                          "-gene literature-curated cancer-relevant tier; grey = remaining detected DUBs"))

stash_plot(p_dub_cancer_relevant_volcano, "dub_cancer_relevant_volcano_overview")

write_csv(
  dub_volcano_df %>%
    select(protein, cohort, logFC, adj.P.Val, is_cancer_relevant, priority) %>%
    arrange(cohort, desc(is_cancer_relevant), desc(logFC)),
  file.path(out_dir5, "dub_cancer_relevant_volcano_overview_table.csv")
)

#-- "Top DUBs" significant-only summary strip -------------------------------
# dub_list_official (GOMF_DEUBIQUITINASE_ACTIVITY), not the retired
# self-curated DUBs.csv list - see Section C header note above.
effect_df <- bind_rows(
  fa %>% filter(protein %in% dub_list_official) %>% transmute(protein, contrast = "FA", logFC, adj.P.Val),
  sp %>% filter(protein %in% dub_list_official) %>% transmute(protein, contrast = "Sporadic", logFC, adj.P.Val)
)
sig_summary <- effect_df %>%
  group_by(protein) %>%
  summarise(sig_any = any(adj.P.Val < 0.05, na.rm = TRUE),
            mean_abs_fc = mean(abs(logFC), na.rm = TRUE),
            mean_fc = mean(logFC, na.rm = TRUE), .groups = "drop")

top_dubs_sig <- sig_summary %>% filter(sig_any) %>% arrange(desc(mean_abs_fc)) %>%
  slice_head(n = 15) %>% pull(protein)
top_dubs <- unique(c("USP28", top_dubs_sig))

ordered_levels <- sig_summary %>% filter(protein %in% top_dubs) %>%
  arrange(desc(mean_abs_fc)) %>% pull(protein)
ordered_levels <- unique(c("USP28", ordered_levels))

plot_df <- effect_df %>%
  filter(protein %in% top_dubs) %>%
  mutate(protein = factor(protein, levels = ordered_levels),
         protein = fct_relevel(protein, "USP28", after = 0),
         protein = fct_rev(protein),
         sig_label = ifelse(adj.P.Val < 0.05, "adj.P.Val < 0.05", "n.s."))

p_top_sig <- ggplot(plot_df, aes(x = logFC, y = protein, color = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(size = sig_label), alpha = 0.9, position = position_dodge(width = 0.4)) +
  scale_color_manual(values = c("FA" = "#800080", "Sporadic" = "#a0a0a4")) +
  scale_size_manual(values = c("n.s." = 1, "adj.P.Val < 0.05" = 2.8), name = "Significance") +
  guides(size = guide_legend(title = "Dot size",
                             override.aes = list(fill = "grey70", color = "grey30", shape = 21))) +
  theme_bw(base_size = 15) +
  labs(x = "log2FC (Tumor vs Adj nt)", y = NULL, color = "Cohort")
stash_plot(p_top_sig, "dot_plot_selected_DUB_upregulation_significant_only")

write_csv(
  plot_df %>% distinct(protein, contrast, logFC, adj.P.Val, sig_label) %>% arrange(desc(abs(logFC))),
  file.path(out_dir5, "dot_plot_selected_DUB_upregulation_significant_only_table.csv")
)

#-- "Top DUBs" upregulated-only, priority genes forced first ---------------
priority_dubs <- c("USP28", "USP22", "USP7", "USP39")

not_up <- sig_summary %>% filter(protein %in% priority_dubs, mean_fc <= 0)
if (nrow(not_up) > 0) {
  warning("Priority DUB(s) not upregulated on average, included anyway per request: ",
          paste(not_up$protein, collapse = ", "))
}

sig_up_other <- sig_summary %>%
  filter(sig_any, mean_fc > 0, !protein %in% priority_dubs) %>%
  arrange(desc(mean_abs_fc)) %>% slice_head(n = 10) %>% pull(protein)

top_dubs_up <- c(priority_dubs, sig_up_other)
ordered_levels_up <- c(priority_dubs, sig_up_other)

plot_df_up <- effect_df %>%
  filter(protein %in% top_dubs_up) %>%
  mutate(protein = factor(protein, levels = rev(ordered_levels_up)),
         sig_label = ifelse(adj.P.Val < 0.05, "adj.P.Val < 0.05", "n.s."))

p_top_up <- ggplot(plot_df_up, aes(x = logFC, y = protein, color = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = length(ordered_levels_up) - length(priority_dubs) + 0.5,
           ymax = length(ordered_levels_up) + 0.5, fill = "#800080", alpha = 0.06) +
  geom_point(aes(size = sig_label), alpha = 0.9, position = position_dodge(width = 0.4)) +
  scale_color_manual(values = c("FA" = "#800080", "Sporadic" = "#a0a0a4")) +
  scale_size_manual(values = c("n.s." = 1, "adj.P.Val < 0.05" = 2.8), name = "Significance") +
  guides(size = guide_legend(title = "Dot size",
                             override.aes = list(fill = "grey70", color = "grey30", shape = 21))) +
  theme_bw(base_size = 15) +
  labs(x = "log2FC (Tumor vs Adj nt)", y = NULL, color = "Cohort",
       title = "Upregulated DUBs only",
       subtitle = "USP28 / USP22 / USP7 / USP39 (highlighted band) + top 10 other upregulated DUBs")
stash_plot(p_top_up, "dot_plot_selected_DUB_upregulated_only_priority4_plus_top10")

write_csv(
  plot_df_up %>% distinct(protein, contrast, logFC, adj.P.Val, sig_label) %>%
    mutate(protein = factor(protein, levels = ordered_levels_up)) %>% arrange(protein),
  file.path(out_dir5, "dot_plot_selected_DUB_upregulated_only_priority4_plus_top10_table.csv")
)

#-- dot plot for effect sizes (the one literally named in the original
#   consolidation map) ------------------------------------------------------
# dub_list_official (GOMF_DEUBIQUITINASE_ACTIVITY), not the retired
# self-curated DUBs.csv list - see Section C header note above.
effect_df_dot <- bind_rows(
  fa %>% filter(protein %in% dub_list_official) %>% transmute(protein, contrast = "FA T vs FA TF", logFC, adj.P.Val),
  sp %>% filter(protein %in% dub_list_official) %>% transmute(protein, contrast = "Sporadic T vs TF", logFC, adj.P.Val)
) %>%
  mutate(protein = fct_reorder(protein, logFC, .fun = mean), sig = adj.P.Val < 0.05)

p_dot <- ggplot(effect_df_dot, aes(x = logFC, y = protein, color = contrast)) +
  geom_point(aes(size = sig), alpha = 0.85) +
  scale_color_manual(values = c("FA T vs FA TF" = "#800080", "Sporadic T vs TF" = "#a0a0a4")) +
  scale_size_manual(values = c(`FALSE` = 1, `TRUE` = 2.8), guide = "none") +
  theme_bw(base_size = 15) +
  labs(x = "log2 fold change", y = NULL, color = NULL)
stash_plot(p_dot, "dot_plot_DUB_upregulation")

# `p_frac` (fraction-upregulated bar chart) and `p_hist` (log2FC histogram)
# intentionally NOT ported here - see "DROPPED CONTENT" in the header.


# =============================================================================
# SECTION D: EMT-marker cross-cohort panel (tumor-only variant)
# Ported from mass_spec_single_DUBs_nontransformed_diff.R, lines 904-1069,
# converted from direct ggsave(PNG) to stash_plot() per Viola's decision.
# Only the actually-saved tumor-only count/dot plots are ported; the
# FA_N_vs_SP_N contrast never affected the top-15 selection for the dot plot
# in the original (filtered out BEFORE top_emt_tumor was picked), so it is
# not read here at all - a harmless simplification, not a behavior change.
# =============================================================================

emt_raw <- read_excel(here("data", "emt_markers.xlsx"))
emt_list <- emt_raw %>% pull(protein) %>% as.character() %>% trimws() %>% unique()

get_emt_up <- function(df) {
  df %>% filter(protein %in% emt_list, logFC > 0, adj.P.Val < 0.05) %>% pull(protein) %>% unique()
}
emt_up_fa <- get_emt_up(fa)
emt_up_sp <- get_emt_up(sp)
emt_up_both <- intersect(emt_up_fa, emt_up_sp)

emt_both_df <- tibble(
  category = c("FA T vs FA TF", "SP T vs SP TF", "Up in both"),
  n_up = c(length(emt_up_fa), length(emt_up_sp), length(emt_up_both))
)
p_emt_count <- ggplot(emt_both_df, aes(x = category, y = n_up, fill = category)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_up), vjust = -0.3, size = 4) +
  scale_fill_manual(values = c("FA T vs FA TF" = "#800080", "SP T vs SP TF" = "#a0a0a4",
                                "Up in both" = "#4B4B4B")) +
  theme_bw(base_size = 15) + theme(legend.position = "none") +
  labs(x = NULL, y = "Number of upregulated EMT markers")
stash_plot(p_emt_count, "count_plot_EMT_marker_upregulation")

emt_effect <- bind_rows(
  fa %>% filter(protein %in% emt_list) %>% transmute(protein, contrast = "FA T vs FA TF", logFC, adj.P.Val),
  sp %>% filter(protein %in% emt_list) %>% transmute(protein, contrast = "SP T vs SP TF", logFC, adj.P.Val)
)
emt_plot_df_tumor <- emt_effect %>%
  group_by(protein) %>% mutate(max_logFC_tumor = max(logFC, na.rm = TRUE)) %>% ungroup()

top_emt_tumor <- emt_plot_df_tumor %>% distinct(protein, max_logFC_tumor) %>%
  arrange(desc(max_logFC_tumor)) %>% slice_head(n = 15) %>% pull(protein)

emt_plot_df_tumor <- emt_plot_df_tumor %>%
  filter(protein %in% top_emt_tumor) %>%
  mutate(protein = fct_reorder(protein, logFC, .fun = max),
         sig_label = ifelse(adj.P.Val < 0.05, "adj.P.Val < 0.05", "n.s."))

p_emt_dot_tumor <- ggplot(emt_plot_df_tumor, aes(x = logFC, y = protein, color = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(size = sig_label), position = position_dodge(width = 0.45), alpha = 0.9) +
  scale_color_manual(values = c("FA T vs FA TF" = "#800080", "SP T vs SP TF" = "#a0a0a4"), name = "Contrast") +
  scale_size_manual(values = c("n.s." = 1.5, "adj.P.Val < 0.05" = 3.5), name = "Significance") +
  guides(size = guide_legend(title = "Dot size",
                             override.aes = list(fill = "grey70", color = "grey30", shape = 21))) +
  theme_bw(base_size = 15) +
  labs(x = "log2FC", y = NULL)
stash_plot(p_emt_dot_tumor, "dot_plot_EMT_marker_upregulation")


# =============================================================================
# SECTION E: Cell-adhesion-protein cross-cohort panel (tumor-only variant)
# Ported from mass_spec_single_DUBs_nontransformed_diff.R, lines 1072-1313,
# converted from direct ggsave(PNG) to stash_plot() per Viola's decision.
# Unlike Section D, `adj` (FA_N_vs_SP_N) IS read here and included in the
# top-15 selection, because in the ORIGINAL script the top-15 cutoff
# (`top_cell`) was computed from the full fa+sp+adj `cell_effect` BEFORE the
# tumor-only filter was applied - so including it here preserves exactly
# which 15 proteins get selected, even though only the tumor-only count/dot
# plots were ever actually saved. The "_all" (including FA_N_vs_SP_N) count/
# dot ggplot objects from the original are not built at all here, since they
# were never saved in the original either (print()-only) and are not reused
# by the tumor-only plots (those are built fresh from the tumor-only data).
# =============================================================================

adj <- read_csv(file.path(sp_dir, "FA_N_vs_SP_N_annotated.csv"), show_col_types = FALSE)

cell_raw <- read_csv(here("data", "cell_adhesion.csv"), show_col_types = FALSE)
cell_list <- cell_raw %>% pull(protein) %>% as.character() %>% trimws() %>%
  sub(";.*", "", .) %>% unique()

get_cell_up <- function(df) {
  df %>% filter(protein %in% cell_list, logFC > 0, adj.P.Val < 0.05) %>% pull(protein) %>% unique()
}
cell_up_fa  <- get_cell_up(fa)
cell_up_sp  <- get_cell_up(sp)
cell_up_adj <- get_cell_up(adj)
cell_up_both_tumor <- intersect(cell_up_fa, cell_up_sp)

cell_count_df_all <- tibble(
  contrast = c("FA T vs FA TF", "SP T vs SP TF", "FA_N vs SP_N", "Up in both"),
  n_up = c(length(cell_up_fa), length(cell_up_sp), length(cell_up_adj), length(cell_up_both_tumor))
)
cell_count_df_tumor <- cell_count_df_all %>% filter(contrast != "FA_N vs SP_N")

p_cell_count_tumor <- ggplot(cell_count_df_tumor, aes(x = contrast, y = n_up, fill = contrast)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_up), vjust = -0.3, size = 4) +
  scale_fill_manual(values = c("FA T vs FA TF" = "#800080", "SP T vs SP TF" = "#a0a0a4",
                                "Up in both" = "#696969")) +
  theme_bw(base_size = 15) + theme(legend.position = "none") +
  labs(x = NULL, y = "Number of upregulated cell adhesion proteins")
stash_plot(p_cell_count_tumor, "count_plot_cell_adhesion_upregulation")

cell_effect <- bind_rows(
  fa %>% filter(protein %in% cell_list) %>% transmute(protein, contrast = "FA T vs FA TF", logFC, adj.P.Val),
  sp %>% filter(protein %in% cell_list) %>% transmute(protein, contrast = "SP T vs SP TF", logFC, adj.P.Val),
  adj %>% filter(protein %in% cell_list) %>% transmute(protein, contrast = "FA_N vs SP_N", logFC, adj.P.Val)
)

top_cell <- cell_effect %>% group_by(protein) %>%
  summarise(max_logFC = max(logFC, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_logFC)) %>% slice_head(n = 15) %>% pull(protein)

cell_plot_df_all <- cell_effect %>%
  filter(protein %in% top_cell) %>%
  mutate(protein = fct_reorder(protein, logFC, .fun = max),
         sig_label = ifelse(adj.P.Val < 0.05, "adj.P.Val < 0.05", "n.s."))

cell_plot_df_tumor <- cell_plot_df_all %>% filter(contrast != "FA_N vs SP_N")

p_cell_dot_tumor <- ggplot(cell_plot_df_tumor, aes(x = logFC, y = protein, color = contrast, size = sig_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(position = position_dodge(width = 0.45), alpha = 0.9) +
  scale_color_manual(values = c("FA T vs FA TF" = "#800080", "SP T vs SP TF" = "#a0a0a4"), name = "Contrast") +
  scale_size_manual(values = c("n.s." = 2.4, "adj.P.Val < 0.05" = 3.8), name = "Significance") +
  guides(size = guide_legend(title = "Dot size",
                             override.aes = list(fill = "grey70", color = "grey30", shape = 21))) +
  theme_bw(base_size = 15) +
  labs(x = "log2FC", y = NULL)
stash_plot(p_cell_dot_tumor, "dot_plot_cell_adhesion_upregulation")


# =============================================================================
# SECTION F: exploratory GSEA dot plots ("Option 1/2/3")
# Ported from mass_spec_single_DUBs_nontransformed_diff.R, lines 1314-1522,
# converted from direct ggsave(PNG) to stash_plot() per Viola's decision.
# `m_all`/`cat_col`/`sym_col` built once here and reused by Section G below
# (both sections independently called msigdbr::msigdbr() with identical
# logic in the original two scripts; merging the call is a harmless
# efficiency gain, not a behavior change, since the gene-set universe is the
# same msigdbr database read either way).
# =============================================================================

gene_set_F    <- "HALLMARK"
rank_metric_F <- "signed_p"
padj_cutoff_F <- 0.05

m_all   <- msigdbr::msigdbr(species = "Homo sapiens")
cat_col <- intersect(c("gs_collection", "gs_cat"), colnames(m_all))[1]
sub_col <- intersect(c("gs_subcollection", "gs_subcat"), colnames(m_all))[1]
sym_col <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all))[1]

if (gene_set_F == "HALLMARK") {
  sel_F <- m_all[m_all[[cat_col]] == "H", ]
} else {
  sel_F <- m_all[m_all[[cat_col]] == "C2" & grepl("KEGG", m_all[[sub_col]]), ]
}
pathways_F <- lapply(split(sel_F[[sym_col]], sel_F$gs_name), unique)

read_list_F <- function(path, col = NULL) {
  x <- if (grepl("\\.xlsx?$", path)) read_excel(path) else read_csv(path, show_col_types = FALSE)
  v <- if (is.null(col)) x[[1]] else x[[col]]
  as.character(v) |> trimws() |> (\(z) sub(";.*", "", z))() |> unique()
}
custom_pathways_F <- list(
  EMT_markers   = read_list_F(here("data", "emt_markers.xlsx"), "protein"),
  Cell_adhesion = read_list_F(here("data", "cell_adhesion.csv"), "protein"),
  DUBs          = read_list_F(here("data", "DUBs.csv"))
)

get_ranks_F <- function(csv_file) {
  df <- as.data.frame(read_csv(file.path(sp_dir, csv_file), show_col_types = FALSE))
  sc <- intersect(c("protein", "genes", "gene", "gene_symbol", "symbol"), names(df))[1]
  if (is.na(sc)) stop("No symbol column in ", csv_file)
  df$protein <- as.character(df[[sc]])
  rk <- df %>% filter(!is.na(protein), protein != "", !is.na(logFC)) %>%
    mutate(protein = sub(";.*", "", trimws(protein)))
  if (rank_metric_F == "signed_p") {
    rk <- rk %>% mutate(P.Value = ifelse(is.na(P.Value) | P.Value <= 0, .Machine$double.xmin, P.Value),
                         metric  = sign(logFC) * -log10(P.Value))
  } else {
    rk <- rk %>% mutate(metric = logFC)
  }
  rk <- rk %>% group_by(protein) %>% slice_max(abs(metric), n = 1, with_ties = FALSE) %>% ungroup()
  ranks <- sort(setNames(rk$metric, rk$protein), decreasing = TRUE)
  if (any(duplicated(ranks))) {
    eps <- (max(abs(ranks)) + 1) * 1e-9
    ranks <- sort(ranks - seq_along(ranks) * eps, decreasing = TRUE)
  }
  ranks
}

run_gsea_F <- function(csv_file, cohort_label, pw, minSize = 15, maxSize = 500) {
  ranks <- get_ranks_F(csv_file)
  set.seed(42)
  fg <- fgseaMultilevel(pathways = pw, stats = ranks, minSize = minSize, maxSize = maxSize,
                        eps = 0.0, BPPARAM = SerialParam())
  fg$cohort <- cohort_label
  fg
}

fg_fa_F <- run_gsea_F("FA_T_vs_FA_N_annotated.csv", "FA",       pathways_F)
fg_sp_F <- run_gsea_F("SP_T_vs_SP_N_annotated.csv", "Sporadic", pathways_F)
fg_all_F <- bind_rows(fg_fa_F, fg_sp_F)
stopifnot(nrow(fg_all_F) > 0)

fg_out_F <- fg_all_F
fg_out_F$leadingEdge <- vapply(fg_out_F$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_out_F), file.path(out_dir5, sprintf("fgsea_%s_FA_vs_SP.csv", gene_set_F)))

build_dotplot_F <- function(df_all, keep, title, subtitle, order_source) {
  pdf_ <- df_all %>%
    filter(pathway %in% keep, is.finite(NES)) %>%
    mutate(sig = padj < padj_cutoff_F,
           neglog_padj = -log10(pmax(padj, .Machine$double.xmin)),
           pw_label = tidy_name(pathway))

  ord <- order_source %>% filter(pathway %in% keep) %>% arrange(NES) %>% pull(pathway)
  extra <- df_all %>% filter(pathway %in% setdiff(keep, ord)) %>%
    group_by(pathway) %>% summarise(m = mean(NES, na.rm = TRUE), .groups = "drop") %>%
    arrange(m) %>% pull(pathway)
  ord <- c(extra, ord)
  pdf_$pw_label <- factor(pdf_$pw_label, levels = tidy_name(ord))

  ggplot(pdf_, aes(x = NES, y = pw_label, color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_line(aes(group = pw_label), color = "grey80", linewidth = 0.5, show.legend = FALSE) +
    geom_point(data = subset(pdf_, sig), aes(size = neglog_padj, fill = cohort),
               shape = 21, stroke = 0.8, alpha = 0.95) +
    geom_point(data = subset(pdf_, !sig), aes(size = neglog_padj), shape = 21, fill = NA, stroke = 1.1) +
    scale_color_manual(values = c("FA" = "#800080", "Sporadic" = "#a0a0a4"), name = "Cohort") +
    scale_fill_manual(values = c("FA" = "#800080", "Sporadic" = "#a0a0a4"), name = "Cohort") +
    scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(1.8, 7),
                          breaks = c(-log10(0.05), -log10(0.01), -log10(0.001)),
                          labels = c("0.05", "0.01", "0.001")) +
    labs(title = title, subtitle = subtitle, x = "Normalized Enrichment Score (NES)", y = NULL) +
    guides(fill = guide_legend(override.aes = list(size = 4)),
           color = guide_legend(override.aes = list(size = 4))) +
    theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
}

#-- Option 1: pathways significant in EITHER cohort -------------------------
keep1_F <- fg_all_F %>% filter(padj < padj_cutoff_F) %>% distinct(pathway) %>% pull(pathway)
p_opt1_F <- build_dotplot_F(
  fg_all_F, keep1_F,
  title = sprintf("%s pathway enrichment: tumor effect (Tumor vs Adj. nt)", gene_set_F),
  subtitle = "Significant in \u2265 1 cohort | dot size = \u2212log10 padj; hollow = n.s.",
  order_source = fg_fa_F
)
stash_plot(p_opt1_F, "gsea_option1_pathway_enrichment_FA_vs_SP")

#-- Option 2: significant set PLUS forced EMT / Angiogenesis / Apical Junction
always_show_F <- c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ANGIOGENESIS",
                    "HALLMARK_APICAL_JUNCTION")
keep2_F <- union(keep1_F, intersect(always_show_F, fg_all_F$pathway))
p_opt2_F <- build_dotplot_F(
  fg_all_F, keep2_F,
  title = sprintf("%s enrichment + forced EMT / Angiogenesis / Apical Junction", gene_set_F),
  subtitle = "Forced pathways shown even if n.s. | dot size = \u2212log10 padj; hollow = n.s.",
  order_source = fg_fa_F
)
stash_plot(p_opt2_F, "gsea_option2_pathway_enrichment_forced_EMT")

#-- Option 3: GSEA on curated gene lists (EMT / adhesion / DUBs) ------------
fg_fa_c_F <- run_gsea_F("FA_T_vs_FA_N_annotated.csv", "FA",       custom_pathways_F, minSize = 3, maxSize = 5000)
fg_sp_c_F <- run_gsea_F("SP_T_vs_SP_N_annotated.csv", "Sporadic", custom_pathways_F, minSize = 3, maxSize = 5000)
fg_custom_F <- bind_rows(fg_fa_c_F, fg_sp_c_F)

fg_c_out_F <- fg_custom_F
fg_c_out_F$leadingEdge <- vapply(fg_c_out_F$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_c_out_F), file.path(out_dir5, "fgsea_customlists_FA_vs_SP.csv"))

keep3_F <- unique(fg_custom_F$pathway)
p_opt3_F <- build_dotplot_F(
  fg_custom_F, keep3_F,
  title = "GSEA on curated lists: EMT / Cell adhesion / DUBs (Tumor vs Adj. nt)",
  subtitle = "Custom gene sets | dot size = \u2212log10 padj; hollow = n.s.",
  order_source = fg_fa_c_F
)
stash_plot(p_opt3_F, "gsea_option3_curated_lists_FA_vs_SP")


# =============================================================================
# SECTION G: inflammatory-signalling programme comparison + TNFA/NFKB check
# Section G1-G2 ported from mass_spec_FA_adj_n_vs_sp_adj_nt.R's "Section D"
# (its lines ~393-651); Section G3 ported from gsea_inflammatory_FA_vs_SP.R
# in full. Folded together per the earlier AskUserQuestion decision ("Move
# to 05" + "Fold into wherever Section D ends up").
#
# HARD DEPENDENCY: G1/G2 read immune_programme_summary.csv / _membership.csv,
# written by script 04 (FA_T_vs_SP_T, its own Section 11a) to
# FA_vs_SP_tumor/figure_main/ - 04 must have been run already.
# =============================================================================

immune_fig_dir_T <- file.path(OUT_DIR, "FA_vs_SP_tumor", "figure_main")
t_summary_path    <- file.path(immune_fig_dir_T, "immune_programme_summary.csv")
t_membership_path <- file.path(immune_fig_dir_T, "immune_programme_membership.csv")
if (!file.exists(t_summary_path) || !file.exists(t_membership_path)) {
  stop("Run 04_FA_T_vs_SP_T.R first - Section G reads its immune-programme ",
       "output from:\n  ", t_summary_path, "\n  ", t_membership_path)
}

gsea_dir_G <- file.path(out_dir5, "inflammatory_signalling")
dir.create(gsea_dir_G, recursive = TRUE, showWarnings = FALSE)

col_adjnt_G <- "#d8c9a3"   # beige - adj. nt (FA_N_vs_SP_N)
col_tumor_G <- "#b3202c"   # red   - tumor  (FA_T_vs_SP_T)

# same regex/keyword logic as mass_spec_FA_T_vs_sp_T.R section 11a
assign_programme_immune_G <- function(label) {
  case_when(
    str_detect(label, "INTERFERON") ~ "Interferon signalling",
    str_detect(label, "ANTIGEN RECEPTOR") ~ "Antigen receptor signalling",
    str_detect(label, "ANTIGEN PROCESSING|ANTIGEN PRESENTATION|MHC") ~ "Antigen presentation",
    str_detect(label, "T CELL ACTIVATION|T CELL PROLIFERATION|T CELL DIFFERENTIATION|T CELL RECEPTOR") ~ "T-cell activation",
    str_detect(label, "B CELL ACTIVATION|B CELL MEDIATED|IMMUNOGLOBULIN|HUMORAL") ~ "B-cell / humoral immunity",
    str_detect(label, "ADAPTIVE IMMUNE") ~ "Adaptive immunity",
    str_detect(label, "LEUKOCYTE|LYMPHOCYTE") ~ "Lymphocyte regulation",
    str_detect(label, "COMPLEMENT") ~ "Complement",
    str_detect(label, "INFLAMMATORY RESPONSE|IL6 JAK STAT3|TNFA SIGNALING VIA NFKB|CYTOKINE|CHEMOKINE") ~ "Inflammatory signalling",
    TRUE ~ "Other immune"
  )
}
immune_pat_G <- paste0("IMMUN|INTERFERON|INFLAMMAT|COMPLEMENT|IL[0-9]|LEUKOCYTE|",
                       "LYMPHOCYTE|CYTOKINE|ANTIGEN|TNFA|T_CELL|B_CELL|ALLOGRAFT|",
                       "INNATE|ADAPTIVE|CHEMOKINE|MHC")

gobp_imm_G <- m_all[m_all[[cat_col]] == "C5" &
                     grepl("^GOBP", m_all$gs_name) &
                     grepl(paste0("IMMUN|INTERFERON|INFLAMMAT|LEUKOCYTE|LYMPHOCYTE|",
                                  "CYTOKINE|ANTIGEN|T_CELL|B_CELL|COMPLEMENT|",
                                  "INNATE|ADAPTIVE|CHEMOKINE|MHC"),
                          m_all$gs_name), ]
hall_sel_G     <- m_all[m_all[[cat_col]] == "H", ]
sel_imm_G      <- bind_rows(hall_sel_G, gobp_imm_G)
pathways_imm_G <- lapply(split(sel_imm_G[[sym_col]], sel_imm_G$gs_name), unique)

ranks_N_G <- get_ranks_F("FA_N_vs_SP_N_annotated.csv")

set.seed(42)
fg_imm_N_G <- fgseaMultilevel(pathways = pathways_imm_G, stats = ranks_N_G,
                              minSize = 10, maxSize = 500, eps = 0.0, BPPARAM = SerialParam())
fg_imm_N_G <- fg_imm_N_G[order(fg_imm_N_G$padj, -abs(fg_imm_N_G$NES)), ]

fg_imm_N_out_G <- fg_imm_N_G
fg_imm_N_out_G$leadingEdge <- vapply(fg_imm_N_out_G$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_imm_N_out_G),
          file.path(gsea_dir_G, "fgsea_FA_N_vs_SP_N_HALLMARK_GOBP_IMMUNE_ALL.csv"))

imm_N_G <- fg_imm_N_G %>%
  as_tibble() %>%
  filter(grepl(immune_pat_G, pathway)) %>%
  filter(padj < 0.05 | grepl("HALLMARK", pathway)) %>%
  mutate(pw_label = tidy_name(pathway), sig = padj < 0.05,
         neglog_padj = -log10(pmax(padj, .Machine$double.xmin)),
         direction = ifelse(NES > 0, "Higher in FA adj. nt", "Higher in sporadic adj. nt"))

write_csv(as.data.frame(imm_N_G %>% select(-leadingEdge)),
          file.path(gsea_dir_G, "fgsea_FA_N_vs_SP_N_IMMUNE.csv"))

infl_prog_long_N_G <- imm_N_G %>%
  mutate(programme = assign_programme_immune_G(pw_label)) %>%
  filter(programme == "Inflammatory signalling")

if (nrow(infl_prog_long_N_G) == 0) {
  stop("No pathways were assigned to the 'Inflammatory signalling' programme ",
       "for FA_N_vs_SP_N - check gene-set loading before continuing.")
}

infl_summary_N_G <- infl_prog_long_N_G %>%
  summarise(n_pathways = n(), NES_mean = weighted.mean(NES, w = neglog_padj, na.rm = TRUE),
            padj_min = min(padj, na.rm = TRUE), neglog_padj_max = max(neglog_padj, na.rm = TRUE)) %>%
  mutate(contrast = "Adj. nt (FA_N vs SP_N)")

write_csv(infl_prog_long_N_G, file.path(gsea_dir_G, "inflammatory_signalling_membership_FA_N_vs_SP_N.csv"))

#-- G1: weighted-mean-NES, both contrasts -----------------------------------
infl_summary_T_G <- read_csv(t_summary_path, show_col_types = FALSE) %>%
  filter(programme == "Inflammatory signalling") %>%
  mutate(contrast = "Tumor (FA_T vs SP_T)")

if (nrow(infl_summary_T_G) == 0) {
  stop("'Inflammatory signalling' is not present in ", t_summary_path,
       " - re-run 04_FA_T_vs_SP_T.R.")
}

infl_compare_G <- bind_rows(
  infl_summary_T_G %>% select(contrast, NES_mean, padj_min, neglog_padj_max, n_pathways),
  infl_summary_N_G %>% select(contrast, NES_mean, padj_min, neglog_padj_max, n_pathways)
) %>%
  mutate(contrast = factor(contrast, levels = c("Adj. nt (FA_N vs SP_N)", "Tumor (FA_T vs SP_T)")),
         sig = padj_min < 0.05)

write_csv(infl_compare_G, file.path(gsea_dir_G, "inflammatory_signalling_programme_FA_vs_SP_by_tissue.csv"))

p_infl_compare_G <- ggplot(infl_compare_G, aes(x = NES_mean, y = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_segment(aes(x = 0, xend = NES_mean, yend = contrast), color = "grey82", linewidth = 0.6) +
  geom_point(data = subset(infl_compare_G, sig), aes(size = neglog_padj_max, fill = contrast),
             shape = 21, color = "black", stroke = 0.6) +
  geom_point(data = subset(infl_compare_G, !sig), aes(size = neglog_padj_max, color = contrast),
             shape = 21, fill = NA, stroke = 1.1) +
  scale_fill_manual(values = c("Adj. nt (FA_N vs SP_N)" = col_adjnt_G, "Tumor (FA_T vs SP_T)" = col_tumor_G), guide = "none") +
  scale_color_manual(values = c("Adj. nt (FA_N vs SP_N)" = col_adjnt_G, "Tumor (FA_T vs SP_T)" = col_tumor_G), guide = "none") +
  scale_size_continuous(name = expression(-log[10]~"(min padj)"), range = c(2, 6)) +
  scale_x_continuous(expand = expansion(mult = 0.3)) +
  labs(title = "Inflammatory signalling programme: FA vs sporadic",
       subtitle = "Weighted mean NES across all pathways assigned to this programme\n(filled = padj < 0.05, hollow = n.s.; beige = adj. nt, red = tumor)",
       x = "Weighted mean NES (Inflammatory signalling)", y = NULL) +
  theme_nature(11) + theme(legend.position = "right")
stash_plot(p_infl_compare_G, "inflammatory_signalling_programme_FA_vs_SP_by_tissue")

#-- G2: every member pathway, both contrasts --------------------------------
infl_membership_T_G <- read_csv(t_membership_path, show_col_types = FALSE) %>%
  filter(programme == "Inflammatory signalling") %>%
  transmute(contrast = "Tumor (FA_T vs SP_T)", pathway, pw_label, NES, padj, neglog_padj, sig)

infl_membership_N_G <- infl_prog_long_N_G %>%
  transmute(contrast = "Adj. nt (FA_N vs SP_N)", pathway, pw_label, NES, padj, neglog_padj, sig)

infl_all_members_G <- bind_rows(infl_membership_T_G, infl_membership_N_G) %>%
  mutate(contrast = factor(contrast, levels = c("Adj. nt (FA_N vs SP_N)", "Tumor (FA_T vs SP_T)")))

write_csv(infl_all_members_G, file.path(gsea_dir_G, "inflammatory_signalling_ALL_MEMBER_PATHWAYS_FA_vs_SP_by_tissue.csv"))

pw_order_G <- infl_all_members_G %>% group_by(pw_label) %>%
  summarise(order_nes = mean(NES, na.rm = TRUE), .groups = "drop") %>%
  arrange(order_nes) %>% pull(pw_label)
infl_all_members_G <- infl_all_members_G %>% mutate(pw_label = factor(pw_label, levels = pw_order_G))

p_infl_members_G <- ggplot(infl_all_members_G, aes(x = NES, y = pw_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_point(data = subset(infl_all_members_G, sig), aes(size = neglog_padj, fill = contrast),
             shape = 21, color = "black", stroke = 0.6) +
  geom_point(data = subset(infl_all_members_G, !sig), aes(size = neglog_padj, color = contrast),
             shape = 21, fill = NA, stroke = 1.1) +
  scale_fill_manual(values = c("Adj. nt (FA_N vs SP_N)" = col_adjnt_G, "Tumor (FA_T vs SP_T)" = col_tumor_G),
                    name = "Contrast (always FA vs sporadic)") +
  scale_color_manual(values = c("Adj. nt (FA_N vs SP_N)" = col_adjnt_G, "Tumor (FA_T vs SP_T)" = col_tumor_G), guide = "none") +
  scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(1.5, 4.5)) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  labs(title = "Inflammatory signalling programme: individual member pathways",
       subtitle = paste0("Every pathway assigned to the programme in either contrast; NES > 0 = higher in FA\n",
                         "filled = padj < 0.05, hollow = n.s."),
       x = "Normalized Enrichment Score (NES)", y = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 3))) +
  theme_nature(11) + theme(legend.position = "right", axis.text.y = element_text(size = 7))
stash_plot(p_infl_members_G, "inflammatory_signalling_member_pathways_FA_vs_SP_by_tissue")

#-- G3: TNFA/NFKB single-pathway check (gsea_inflammatory_FA_vs_SP.R, ported
#   in full, direct-PDF-export architecture preserved as-is) ----------------
PATHWAY_NAME_G3 <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
AXIS_LABEL_G3   <- "NES (TNFa / NF-kB signalling)"

claude_dir_G3 <- here("CLAUDE_R")
if (!dir.exists(claude_dir_G3)) dir.create(claude_dir_G3, recursive = TRUE)

fg_tumor_G3  <- run_gsea_F("FA_T_vs_SP_T_annotated.csv", "FA vs Sporadic (Tumor)", pathways_F)
fg_normal_G3 <- run_gsea_F("FA_N_vs_SP_N_annotated.csv", "FA vs Sporadic (adj. nt)", pathways_F)
fg_all_G3 <- bind_rows(fg_tumor_G3, fg_normal_G3)
names(fg_all_G3)[names(fg_all_G3) == "cohort"] <- "comparison"

fg_out_G3 <- fg_all_G3
fg_out_G3$leadingEdge <- vapply(fg_out_G3$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
write_csv(as.data.frame(fg_out_G3), file.path(claude_dir_G3, "fgsea_HALLMARK_FA_vs_SP_by_tissue.csv"))

infl_G3 <- fg_all_G3 %>% filter(pathway == PATHWAY_NAME_G3)
write_csv(infl_G3, file.path(claude_dir_G3, "gsea_inflammatory_signaling_FA_vs_SP.csv"))

infl_G3$comparison <- factor(infl_G3$comparison, levels = c("FA vs Sporadic (adj. nt)", "FA vs Sporadic (Tumor)"))
infl_G3$sig <- infl_G3$padj < 0.05
infl_G3$neglog_padj <- -log10(pmax(infl_G3$padj, .Machine$double.xmin))

p_G3 <- ggplot(infl_G3, aes(x = NES, y = comparison)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(data = subset(infl_G3, sig), aes(size = neglog_padj), color = "#800080", alpha = 0.9) +
  geom_point(data = subset(infl_G3, !sig), aes(size = neglog_padj), shape = 21, color = "#800080",
             fill = NA, stroke = 1.2) +
  geom_text(aes(label = sprintf("padj=%.3f", padj)), hjust = -0.25, size = 3.8) +
  scale_size_continuous(name = expression(-log[10]~"(padj)"), range = c(4, 14)) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.35))) +
  labs(x = AXIS_LABEL_G3, y = NULL,
       title = paste0(gsub("_", " ", sub("HALLMARK_", "", PATHWAY_NAME_G3)), ": FA vs Sporadic")) +
  theme_bw(base_size = 15) + theme(panel.grid.minor = element_blank())

ggsave(file.path(claude_dir_G3, "gsea_dotplot_inflammatory_FA_vs_SP_nature.pdf"), p_G3, width = 7.5, height = 3.5)


# =============================================================================
# SECTION H: deltadelta_analysis_allsamples.R, ported in full.
# Variables renamed `_unpaired` where the original plainly reused `fa`/`sp`
# (which mean something different in Sections C-G above - the OLD UNPAIRED
# per-cohort models from 01/02's Section A, not the canonical joint-model
# per-cohort tumor-vs-adjacent results) to avoid any ambiguity in this merged
# script. See the "THREE DIFFERENT DeltaDelta QUANTITIES" flag in the header.
# =============================================================================

fa_unpaired <- read_csv(file.path(OUT_DIR, "FA_vs_adj_nt", "fa_TvsTF_unpaired_annotated.csv"))
sp_unpaired <- read_csv(file.path(OUT_DIR, "sporadicSCC_vs_adj_nt", "sp_TvsTF_annotated_unpaired.csv"))

expr_mat_all_H <- as.matrix(read.csv(
  file.path(OUT_DIR, "expr_mat_all.csv"),
  row.names = 1, check.names = FALSE
))

ann_H <- read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv")) %>% clean_names()

dd_dir_H <- file.path(OUT_DIR, "deltadelta_allsamples")
dir.create(dd_dir_H, recursive = TRUE, showWarnings = FALSE)

get_logfc_col_H <- function(df) { c <- c("logFC","log_fc","log2fc","log2FoldChange"); intersect(c, names(df))[1] }
get_t_col_H     <- function(df) { c <- c("t","t_stat","t_statistic"); intersect(c, names(df))[1] }
get_df_col_H    <- function(df) { c <- c("df","df_total","df.total","df_residual"); intersect(c, names(df))[1] }

# CORRECTED run_interaction(): inner_join (only proteins quantified in BOTH
# cohorts), Welch-type t-test (not pnorm/z) using Welch-Satterthwaite df.
run_interaction_H <- function(fa, sp, df_fa = NULL, df_sp = NULL) {
  fc_fa <- get_logfc_col_H(fa); t_fa <- get_t_col_H(fa); dfcol_fa <- get_df_col_H(fa)
  fc_sp <- get_logfc_col_H(sp); t_sp <- get_t_col_H(sp); dfcol_sp <- get_df_col_H(sp)

  fa2 <- fa %>% transmute(protein_ids = protein_ids, logfc_fa = .data[[fc_fa]],
                          se_fa = abs(.data[[fc_fa]] / .data[[t_fa]]),
                          df_fa_row = if (!is.na(dfcol_fa)) .data[[dfcol_fa]] else NA_real_)
  sp2 <- sp %>% transmute(protein_ids = protein_ids, logfc_sp = .data[[fc_sp]],
                          se_sp = abs(.data[[fc_sp]] / .data[[t_sp]]),
                          df_sp_row = if (!is.na(dfcol_sp)) .data[[dfcol_sp]] else NA_real_)

  merged <- inner_join(fa2, sp2, by = "protein_ids") %>%
    mutate(interaction_delta = logfc_fa - logfc_sp, interaction_se = sqrt(se_fa^2 + se_sp^2))

  n_total <- nrow(merged)
  message(sprintf("run_interaction(): %d proteins quantified in BOTH cohorts (inner_join).", n_total))

  has_row_df <- all(!is.na(merged$df_fa_row)) && all(!is.na(merged$df_sp_row))
  if (has_row_df) {
    df_fa_vec <- merged$df_fa_row; df_sp_vec <- merged$df_sp_row
  } else if (!is.null(df_fa) && !is.null(df_sp)) {
    df_fa_vec <- rep(df_fa, n_total); df_sp_vec <- rep(df_sp, n_total)
  } else {
    warning(paste("No degrees-of-freedom column found in either input and no df_fa/df_sp",
                  "supplied. Falling back to df_fa = 4, df_sp = 3 (n=5-1 / n=4-1 paired design)."))
    df_fa_vec <- rep(4, n_total); df_sp_vec <- rep(3, n_total)
  }

  se_fa_vec <- merged$se_fa; se_sp_vec <- merged$se_sp
  df_welch <- (se_fa_vec^2 + se_sp_vec^2)^2 / ((se_fa_vec^4 / df_fa_vec) + (se_sp_vec^4 / df_sp_vec))
  t_stat <- merged$interaction_delta / merged$interaction_se
  p_interaction <- 2 * pt(-abs(t_stat), df = df_welch)

  merged %>%
    mutate(df_welch = df_welch, t_interaction = t_stat, p_interaction = p_interaction,
           adj_p_interaction = p.adjust(p_interaction, method = "BH")) %>%
    select(-df_fa_row, -df_sp_row)
}

interaction_df_H <- run_interaction_H(fa_unpaired, sp_unpaired)
write_csv(interaction_df_H, file.path(dd_dir_H, "interaction_df_all_samples.csv"))

interaction_df_H <- interaction_df_H %>% left_join(ann_H, by = "protein_ids")
write_csv(interaction_df_H, file.path(dd_dir_H, "interaction_annotated_all_samples.csv"))

interaction_ranked_H <- interaction_df_H %>% arrange(adj_p_interaction)
write_csv(interaction_ranked_H, file.path(dd_dir_H, "interaction_ranked_all_samples.csv"))

#-- Section 5: protein-level visuals -----------------------------------------
plot_delta_volcano_H <- function(df, effect_cutoff = 1, fdr_cutoff = 0.05, label_col = "genes") {
  df <- df %>%
    mutate(neglogFDR = -log10(adj_p_interaction),
           category = case_when(
             interaction_delta > effect_cutoff & adj_p_interaction < fdr_cutoff ~ "FA-specific",
             interaction_delta < -effect_cutoff & adj_p_interaction < fdr_cutoff ~ "SP-specific",
             adj_p_interaction < fdr_cutoff ~ "Significant",
             TRUE ~ "NS"),
           category = trimws(category),
           category = factor(category, levels = c("FA-specific", "SP-specific", "Significant", "NS")))

  label_df <- df %>% filter(category != "NS") %>% arrange(adj_p_interaction) %>% head(25)

  ggplot(df, aes(x = interaction_delta, y = neglogFDR)) +
    geom_point(aes(color = category), alpha = 0.6, size = 3) +
    geom_vline(xintercept = c(-effect_cutoff, effect_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed") +
    geom_text_repel(data = label_df, aes(label = .data[[label_col]]), size = 5, max.overlaps = 20) +
    scale_color_manual(values = c("FA-specific" = "#800080", "SP-specific" = "#4B4B4B",
                                  "Significant" = "darkgray", "NS" = "lightgray")) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right",
          axis.line = element_line(linewidth = 0.6)) +
    labs(title = "\u0394\u0394 Volcano: FA vs Sporadic Tumor Response",
         x = "\u0394\u0394 (FA - SP)", y = expression(-log[10] ~ "FDR"), color = "Category")
}
p_volcano_H <- plot_delta_volcano_H(interaction_ranked_H)
stash_plot(p_volcano_H, "deltadelta_interaction_volcano")

run_spearman_concordance_H <- function(df, x = "logfc_fa", y = "logfc_sp") {
  df_clean <- df %>% dplyr::filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
  sr <- cor.test(df_clean[[x]], df_clean[[y]], method = "spearman", exact = FALSE)
  list(n = nrow(df_clean), rho = unname(sr$estimate), p_value = sr$p.value)
}

# plot_concordance_H now optionally overlays a highlighted gene subset
# (drawn as a LATER ggplot layer than the base scatter, so it renders on top
# and stays visible against the black points underneath) and lets the stats
# box report a correlation computed on just that subset rather than on the
# full `df` passed in - used below so Figure legend B's "all proteins in
# black, DUBs in magenta, Spearman correlation of detected DUBs (n=...)"
# description matches a single real plot instead of a hand post-processed one.
plot_concordance_H <- function(df, stats, x = "logfc_fa", y = "logfc_sp", label_col = "genes",
                                highlight_genes = NULL, highlight_color = "#CC0099") {
  df <- df %>% dplyr::filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
  p_text <- if (stats$p_value < 1e-300) "< 1e-300" else format(stats$p_value, scientific = TRUE)
  cor_text <- paste0("Spearman \u03c1 = ", round(stats$rho, 3), "\np = ", p_text, "\nN = ", stats$n)

  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(alpha = 0.5, size = 1, color = "black")

  if (!is.null(highlight_genes)) {
    df_highlight <- df %>% dplyr::filter(.data[[label_col]] %in% highlight_genes)
    p <- p + geom_point(data = df_highlight, color = highlight_color, size = 1.6, alpha = 0.9)
  }

  p +
    geom_abline(slope = 1, linetype = "dashed") +
    annotate("label", x = min(df[[x]], na.rm = TRUE), y = max(df[[y]], na.rm = TRUE),
             label = cor_text, hjust = 0, vjust = 1, size = 4, label.size = 0.2) +
    theme_classic(base_size = 14) +
    labs(title = "Concordance of Tumor Response (FA vs Sporadic)", x = "FA logFC", y = "Sporadic logFC")
}

spearman_result_H <- run_spearman_concordance_H(interaction_ranked_H)
p_concordance_H <- plot_concordance_H(interaction_ranked_H, stats = spearman_result_H)
stash_plot(p_concordance_H, "deltadelta_concordance_plot")

# DUB-highlighted variant of the plot above - a SEPARATE stash id, not a
# replacement: deltadelta_concordance_plot (whole-proteome stats, no
# highlighting) is kept as-is for whatever else it's used for. DUB
# membership here uses the official MSigDB GOMF_DEUBIQUITINASE_ACTIVITY set
# (`dub_list_official`, pulled live via msigdbr back in Section C - not
# re-fetched here) instead of the self-curated DUBs.csv list, per Viola's
# decision. The stats box reports the Spearman correlation on the DUB
# subset only (matches the figure legend), while every quantified protein
# (not just DUBs) is still plotted, in black, with DUBs overlaid in magenta.
spearman_result_dub_H <- run_spearman_concordance_H(
  interaction_ranked_H %>% dplyr::filter(genes %in% dub_list_official)
)
p_concordance_dub_highlighted_H <- plot_concordance_H(
  interaction_ranked_H, stats = spearman_result_dub_H,
  highlight_genes = dub_list_official
)
stash_plot(p_concordance_dub_highlighted_H, "deltadelta_concordance_plot_dub_highlighted")

#-- Section 5b: concordance zoom triptych ------------------------------------
# DUB membership here uses dub_list_official (official MSigDB
# GOMF_DEUBIQUITINASE_ACTIVITY set, pulled live via msigdbr back in Section
# C) instead of the self-curated DUBs.csv list - retired from this script
# per Viola's decision; see Section C's header note for the full rationale.

DDR_PANELS_ZOOM_H <- list(
  FA_ICL_repair = c("FANCA","FANCB","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCI","FANCL",
                     "FANCM","FAAP24","FAAP100","UBE2T","BRCA2","BRCA1","PALB2","RAD51C","XRCC2",
                     "SLX4","ERCC4","REV1","RMI1","RMI2","BLM","TOP3A","FAN1"),
  Homologous_recombination = c("BRCA1","BRCA2","PALB2","RAD51","RAD51B","RAD51C","RAD51D","RAD52",
                                 "RAD54L","XRCC2","XRCC3","MRE11","RAD50","NBN","BRIP1","ATM","ATR",
                                 "TOPBP1","RPA1","RPA2","RPA3","BARD1"),
  NHEJ = c("XRCC5","XRCC6","PRKDC","LIG4","XRCC4","NHEJ1","POLL","POLM","DCLRE1C"),
  Nucleotide_excision_repair = c("XPA","XPC","ERCC1","ERCC2","ERCC3","ERCC4","ERCC5","RPA1","RPA2",
                                   "DDB1","DDB2","RAD23A","RAD23B","CETN2","POLE","LIG1","CCNH","GTF2H1"),
  Base_excision_repair = c("OGG1","XRCC1","POLB","LIG3","APEX1","PARP1","PARP2","MUTYH","NEIL1",
                             "NEIL2","FEN1","PCNA","NTHL1"),
  Mismatch_repair = c("MLH1","MSH2","MSH3","MSH6","PMS2","PMS1","MLH3","EXO1","RFC1","RPA1"),
  Translesion_synthesis = c("POLH","POLI","POLK","REV1","REV3L","POLD3","UBE2N","RAD18","PCNA","MAD2L2"),
  Checkpoint_damage_response = c("ATM","ATR","CHEK1","CHEK2","TP53","MDC1","TP53BP1","H2AFX","CLSPN","RPA1")
)
ddr_genes_zoom_H <- unique(unlist(DDR_PANELS_ZOOM_H, use.names = FALSE))

zoom_range_H <- range(c(interaction_ranked_H$logfc_fa, interaction_ranked_H$logfc_sp), na.rm = TRUE)
zoom_pad_H <- 0.06 * diff(zoom_range_H)
zoom_lim_H <- c(zoom_range_H[1] - zoom_pad_H, zoom_range_H[2] + zoom_pad_H)

plot_concordance_zoom_H <- function(df, panel_title, x = "logfc_fa", y = "logfc_sp") {
  df <- df %>% dplyr::filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
  sr <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  rho <- unname(sr$estimate); p_val <- sr$p.value
  p_text <- if (p_val < 1e-300) "< 1e-300" else format(p_val, digits = 3, scientific = TRUE)
  stat_text <- paste0("Spearman \u03c1 = ", round(rho, 3), "\np ", p_text, "\nN = ", nrow(df))
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(alpha = 0.45, size = 1, color = "black") +
    geom_abline(slope = 1, linetype = "dashed", color = "grey40") +
    annotate("label", x = zoom_lim_H[1], y = zoom_lim_H[2], label = stat_text,
             hjust = 0, vjust = 1, size = 3, label.size = 0.2) +
    coord_cartesian(xlim = zoom_lim_H, ylim = zoom_lim_H) +
    theme_classic(base_size = 14) +
    labs(title = panel_title, x = "FA log2FC", y = "Sporadic log2FC")
}

p_zoom_whole_H <- plot_concordance_zoom_H(interaction_ranked_H, "Whole proteome")
p_zoom_dna_repair_H <- plot_concordance_zoom_H(
  interaction_ranked_H %>% filter(genes %in% ddr_genes_zoom_H), "DNA repair (curated sub-pathways)")
p_zoom_dub_H <- plot_concordance_zoom_H(
  interaction_ranked_H %>% filter(genes %in% dub_list_official), "DUB family")

stash_plot(p_zoom_whole_H, "deltadelta_concordance_zoom_whole_proteome")
stash_plot(p_zoom_dna_repair_H, "deltadelta_concordance_zoom_dna_repair")
stash_plot(p_zoom_dub_H, "deltadelta_concordance_zoom_dub_family")

# NOTE: patchwork composite - direct ggsave(), not stash_plot(), same
# reasoning as the combined main figures in 04 (section 13 of
# mass_spec_FA_T_vs_sp_T.R): patchwork needs `&` (not the `+` that
# render_from_cache() applies) to restyle every sub-panel at once.
p_concordance_zoom_triptych_H <- (p_zoom_whole_H | p_zoom_dna_repair_H | p_zoom_dub_H) +
  plot_annotation(title = "Concordance zoom: whole proteome \u2192 DNA repair \u2192 DUB family")
ggsave(file.path(dd_dir_H, "concordance_zoom_triptych.pdf"), p_concordance_zoom_triptych_H,
       device = grDevices::cairo_pdf, width = 12, height = 4.3)

write_csv(
  interaction_ranked_H %>% mutate(in_dna_repair = genes %in% ddr_genes_zoom_H,
                                  in_dub_family = genes %in% dub_list_official),
  file.path(dd_dir_H, "concordance_zoom_triptych_table.csv")
)

#-- Section 6: GSEA on interaction_delta ranks -------------------------------
gene_list_H <- interaction_ranked_H %>%
  filter(!is.na(genes), !is.na(interaction_delta)) %>%
  group_by(genes) %>% summarise(score = mean(interaction_delta), .groups = "drop") %>% deframe()
gene_list_H <- sort(gene_list_H, decreasing = TRUE)

msig_H <- msigdbr(species = "Homo sapiens", category = "H")
term2gene_H <- msig_H %>% dplyr::select(gs_name, gene_symbol)

gsea_res_H <- GSEA(geneList = gene_list_H, TERM2GENE = term2gene_H, verbose = FALSE, pvalueCutoff = 1)
gsea_df_H <- as.data.frame(gsea_res_H)
write_csv(gsea_df_H, file.path(dd_dir_H, "gsea_results_all_samples.csv"))

gsea_df_sig_H <- gsea_df_H %>% filter(p.adjust < 0.05)

p_gsea_dot_H <- ggplot(gsea_df_sig_H, aes(x = NES, y = reorder(Description, NES))) +
  geom_point(aes(size = -log10(p.adjust), color = NES)) +
  scale_color_gradient2(low = "#4B4B4B", mid = "white", high = "#800080") +
  theme_minimal(base_size = 13) +
  labs(title = "GSEA Pathway Enrichment (Interaction \u0394\u0394)",
       x = "Normalized Enrichment Score (NES)", y = "Pathway", size = "-log10(FDR)")
stash_plot(p_gsea_dot_H, "deltadelta_gsea_dotplot")

gsea_df_bar_H <- gsea_df_H %>% arrange(NES) %>% mutate(Description = factor(Description, levels = Description))
p_gsea_bar_H <- ggplot(gsea_df_bar_H, aes(x = NES, y = reorder(Description, NES), fill = NES)) +
  geom_col() +
  scale_fill_gradient2(low = "#A0A0A4", mid = "white", high = "#800080") +
  theme_minimal(base_size = 13) + theme(plot.title = element_text(hjust = 0.8)) +
  labs(title = "Pathway Activity Shift (FA vs Sporadic)", x = "NES", y = "Pathway")
stash_plot(p_gsea_bar_H, "deltadelta_gsea_barplot")

top5_H <- gsea_res_H@result$ID[1:5]
for (i in seq_along(top5_H)) {
  p_hill <- enrichplot::gseaplot2(gsea_res_H, geneSetID = top5_H[i],
                                  title = gsea_res_H@result$Description[i], pvalue_table = TRUE)
  stash_plot(p_hill, paste0("deltadelta_gsea_hill_", top5_H[i]))
}

#-- Section 7: GSVA all-samples heatmap (Hallmark) ---------------------------
# POSSIBLE DUPLICATION FLAGGED, NOT RESOLVED - see header note. Left here
# unchanged from the source script pending a cross-check against 06.
expr_df_H <- expr_mat_all_H %>% as.data.frame() %>% tibble::rownames_to_column("protein_ids") %>%
  left_join(ann_H %>% dplyr::select(protein_ids, genes), by = "protein_ids") %>% filter(!is.na(genes))
expr_gene_H <- expr_df_H %>% group_by(genes) %>% summarise(across(where(is.numeric), mean), .groups = "drop")
mat_H <- as.matrix(expr_gene_H[, -1]); rownames(mat_H) <- expr_gene_H$genes
storage.mode(mat_H) <- "numeric"

msig_gsva_H <- msigdbr(species = "Homo sapiens", category = "H")
gene_sets_H <- split(msig_gsva_H$gene_symbol, msig_gsva_H$gs_name)

gsva_par_H <- gsvaParam(exprData = mat_H, geneSets = gene_sets_H, kcdf = "Gaussian")
gsva_scores_H <- gsva(gsva_par_H, verbose = TRUE)

sample_info_H <- read.csv(
  file.path(OUT_DIR, "sample_info_all.csv"),
  check.names = FALSE
) %>%
  mutate(tissue_type = case_when(
    tissue_type == "tumor" ~ "tumor",
    tissue_type %in% c("adj. nt", "adj_nt", "adj.nt") ~ "adj.nt",
    TRUE ~ as.character(tissue_type)),
    display_id = paste0(coalesce(new_code, sample_id), "_", tissue_type))

sample_info_H <- sample_info_H[match(colnames(gsva_scores_H), sample_info_H$sample_id), ]
stopifnot(all(sample_info_H$sample_id == colnames(gsva_scores_H)))
sample_info_H$display_id <- make.unique(sample_info_H$display_id)
colnames(gsva_scores_H) <- sample_info_H$display_id

write.csv(gsva_scores_H, file.path(dd_dir_H, "gsva_scores_allsamples.csv"), quote = FALSE)

annotation_col_H <- data.frame(Cohort = factor(sample_info_H$tumor_classification),
                               Tissue = factor(sample_info_H$tissue_type))
rownames(annotation_col_H) <- sample_info_H$display_id
ann_colors_H <- list(Tissue = c("adj.nt" = "#DCC9A3", "tumor" = "#CB4154"),
                     Cohort = c("fa" = "#800080", "sporadic" = "#A0A0A4"))

gsva_scaled_H <- t(scale(t(gsva_scores_H)))
rownames(gsva_scaled_H) <- rownames(gsva_scores_H)

# NOTE: pheatmap() grobs are NOT ggplot objects and can't go through
# stash_plot()/render_from_cache() - fontsize is set directly (thesis
# uniform size = 10; for Nature re-run with fontsize = 7).
p_heatmap_H <- pheatmap(
  gsva_scaled_H, labels_row = rownames(gsva_scaled_H), annotation_col = annotation_col_H,
  annotation_colors = ann_colors_H, show_rownames = TRUE, show_colnames = TRUE,
  clustering_distance_rows = "correlation", clustering_distance_cols = "euclidean",
  clustering_method = "complete", fontsize = 10,
  main = "GSVA: FA vs Sporadic SCC (Tumor vs Adj NT)"
)
ggsave(filename = file.path(dd_dir_H, "sva_heatmap_pathway_all_samples_thesis.pdf"),
       plot = p_heatmap_H, device = grDevices::cairo_pdf, width = 9, height = 10, dpi = 300)

#-- Section 8: directional pathway rewiring re-analysis ----------------------
# Deliberately NOT a single DeltaDelta number - separate FA-only and SP-only
# GSEA, compared via NES_diff, to avoid collapsing direction information.
fa_rank_H <- fa_unpaired %>% filter(!is.na(protein)) %>%
  group_by(protein) %>% summarise(score = mean(logFC), .groups = "drop") %>% deframe()
fa_rank_H <- sort(fa_rank_H, decreasing = TRUE)

sp_rank_H <- sp_unpaired %>% filter(!is.na(protein)) %>%
  group_by(protein) %>% summarise(score = mean(logFC), .groups = "drop") %>% deframe()
sp_rank_H <- sort(sp_rank_H, decreasing = TRUE)

gsea_fa_H <- GSEA(geneList = fa_rank_H, TERM2GENE = term2gene_H, verbose = FALSE, pvalueCutoff = 1)
gsea_sp_H <- GSEA(geneList = sp_rank_H, TERM2GENE = term2gene_H, verbose = FALSE, pvalueCutoff = 1)

fa_df_H <- as.data.frame(gsea_fa_H) %>% select(ID, NES, p.adjust) %>% rename(NES_FA = NES, FDR_FA = p.adjust)
sp_df_H <- as.data.frame(gsea_sp_H) %>% select(ID, NES, p.adjust) %>% rename(NES_SP = NES, FDR_SP = p.adjust)

rewiring_df_H <- full_join(fa_df_H, sp_df_H, by = "ID") %>%
  mutate(NES_diff = NES_FA - NES_SP,
         category = case_when(NES_FA > 0 & NES_SP < 0 ~ "FA up / SP down",
                              NES_FA < 0 & NES_SP > 0 ~ "FA down / SP up",
                              TRUE ~ "concordant"))
write_csv(rewiring_df_H, file.path(dd_dir_H, "gsea_rewiring_table.csv"))

rewiring_sig_H <- rewiring_df_H %>% filter(FDR_FA < 0.05 | FDR_SP < 0.05)

p_rewiring_H <- ggplot(rewiring_sig_H, aes(x = NES_FA, y = NES_SP, color = category)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed") + geom_hline(yintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("FA up / SP down" = "#800080", "FA down / SP up" = "#0072B2",
                                "concordant" = "grey60")) +
  theme_minimal(base_size = 14) +
  labs(title = "Pathway Rewiring: FA vs Sporadic Tumor Programs",
       subtitle = "Each point = pathway (GSEA NES comparison)",
       x = "NES in FA tumors", y = "NES in Sporadic tumors", color = "Rewiring class")
stash_plot(p_rewiring_H, "deltadelta_gsea_rewiring_scatter")

rewiring_df_H <- rewiring_df_H %>%
  mutate(category = trimws(category),
         FDR_min = pmin(FDR_FA, FDR_SP, na.rm = TRUE),
         FDR_min = ifelse(FDR_min <= 0 | is.na(FDR_min), 1e-300, FDR_min),
         neglogFDR = -log10(FDR_min)) %>%
  filter(FDR_min < 0.05)

label_df_H <- rewiring_df_H %>% filter(category == "FA up / SP down") %>%
  filter(!is.na(NES_diff), !is.na(neglogFDR)) %>% distinct(ID, .keep_all = TRUE) %>%
  arrange(desc(abs(NES_diff))) %>% slice_head(n = 25)

p_rewiring_mag_H <- ggplot(rewiring_df_H, aes(x = NES_diff, y = neglogFDR)) +
  geom_point(aes(color = category), alpha = 0.7, size = 3) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = label_df_H, aes(label = ID), size = 4, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c("FA up / SP down" = "#800080", "FA down / SP up" = "#0072B2",
                                "concordant" = "grey70")) +
  theme_minimal(base_size = 14) +
  labs(title = "Pathway Rewiring Magnitude (FA vs Sporadic)",
       subtitle = "X = NES_FA \u2212 NES_SP | Y = -log10(min FDR)",
       x = "Rewiring strength (NES_FA \u2212 NES_SP)", y = "-log10(FDR min across FA/SP)",
       color = "Rewiring class")
stash_plot(p_rewiring_mag_H, "deltadelta_pathway_rewiring_magnitude")


# =============================================================================
# SECTION I: dub_per_sample_recurrence.R, ported in full.
# Per-PATIENT (not per-cohort-mean) DUB enrichment recurrence. Architecture
# preserved as-is: direct ggsave()/pdf()/pheatmap() exports straight to PDF
# in CLAUDE_R/, bypassing stash_plot() - same reasoning already documented
# for 04's/ddr_lineage's direct-export figures (one-off downstream analysis,
# deliberately not cached for later re-theming).
# =============================================================================

claude_dir_I <- here("CLAUDE_R")
if (!dir.exists(claude_dir_I)) dir.create(claude_dir_I, recursive = TRUE)

expr_mat_I <- read_csv(file.path(OUT_DIR, "expr_mat_all.csv"),
                      show_col_types = FALSE) %>% column_to_rownames("protein_ids") %>% as.matrix()

sample_info_I <- read_csv(file.path(OUT_DIR, "sample_info_all.csv"),
                          show_col_types = FALSE) %>% mutate(tissue_type = trimws(tissue_type))

ann_I <- janitor::clean_names(read.csv(here("data", "annotation_table.csv"), header = TRUE))
prot2gene_I <- setNames(ann_I$genes, ann_I$protein_ids)

gene_of_I <- prot2gene_I[rownames(expr_mat_I)]
expr_df_I <- as.data.frame(expr_mat_I) %>%
  mutate(gene = gene_of_I) %>% filter(!is.na(gene)) %>%
  group_by(gene) %>% summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop") %>%
  column_to_rownames("gene") %>% as.matrix()

# GENE SET: dub_list_I now reuses dub_list_official (official MSigDB
# GOMF_DEUBIQUITINASE_ACTIVITY set, pulled live via msigdbr back in Section
# C), not a fresh read of the self-curated DUBs.csv list. The original
# dub_per_sample_recurrence.R (and the consolidated version of this section
# until now) read data/DUBs.csv directly here and had its own ";"-strip
# bugfix (see header "BUGFIX IN SECTION I" note - kept for provenance: that
# bug and fix were real, against the self-curated list, before it was
# retired from this script entirely per Viola's decision). That self-curated
# read is gone; every DUB-membership check in this section now flows from
# the same single dub_list_official already used everywhere else.
dub_list_I <- dub_list_official

paired_I <- sample_info_I %>%
  select(sample_id, new_code, tumor_classification, tissue_type) %>%
  pivot_wider(id_cols = c(new_code, tumor_classification), names_from = tissue_type, values_from = sample_id) %>%
  filter(!is.na(tumor), !is.na(`adj. nt`))

dubs_detected_I <- intersect(dub_list_I, rownames(expr_df_I))

delta_I <- sapply(seq_len(nrow(paired_I)), function(i) {
  expr_df_I[dubs_detected_I, paired_I$tumor[i]] - expr_df_I[dubs_detected_I, paired_I$`adj. nt`[i]]
})
colnames(delta_I) <- paired_I$new_code
rownames(delta_I) <- dubs_detected_I

fa_patients_I <- paired_I$new_code[paired_I$tumor_classification == "fa"]
sp_patients_I <- paired_I$new_code[paired_I$tumor_classification == "sporadic"]
n_patients_I  <- ncol(delta_I)

enriched_any_I   <- delta_I > 0
enriched_2fold_I <- delta_I > 1

recur_I <- tibble(
  protein = rownames(delta_I),
  n_samples_up_any = rowSums(enriched_any_I),
  n_samples_up_2fold = rowSums(enriched_2fold_I),
  n_FA_up_any = rowSums(enriched_any_I[, fa_patients_I, drop = FALSE]),
  n_SP_up_any = rowSums(enriched_any_I[, sp_patients_I, drop = FALSE]),
  mean_delta = rowMeans(delta_I)
) %>% arrange(desc(n_samples_up_any))

write_csv(recur_I, file.path(claude_dir_I, "DUB_per_sample_recurrence_table.csv"))
write_csv(as.data.frame(delta_I) %>% rownames_to_column("protein"),
          file.path(claude_dir_I, "DUB_per_patient_delta_matrix.csv"))

#-- (1) recurrence histogram --------------------------------------------------
hist_df_I <- bind_rows(
  recur_I %>% count(n_samples_up_any, name = "count") %>% rename(n = n_samples_up_any) %>% mutate(cutoff = "any increase (delta>0)"),
  recur_I %>% count(n_samples_up_2fold, name = "count") %>% rename(n = n_samples_up_2fold) %>% mutate(cutoff = "2-fold (delta>1 log2)")
)
p_hist_I <- ggplot(hist_df_I, aes(x = factor(n, levels = 0:n_patients_I), y = count)) +
  geom_col(fill = "#800080", width = 0.7) +
  geom_text(aes(label = count), vjust = -0.3, size = 3.5) +
  facet_wrap(~cutoff, scales = "free_y") +
  theme_bw(base_size = 13) +
  labs(x = sprintf("number of samples (of %d paired patients) DUB is up", n_patients_I),
       y = "number of DUBs",
       title = "Recurrence of DUB tumor-vs-adj.nt enrichment across individual patients")
ggsave(file.path(claude_dir_I, "DUB_recurrence_histogram_nature.pdf"), p_hist_I, width = 8, height = 4.2)

#-- (2) UpSet plot of top-25 recurrent DUBs -----------------------------------
top_n_I <- 25
top_dubs_I <- head(recur_I$protein, top_n_I)
upset_df_I <- as.data.frame(enriched_any_I[top_dubs_I, , drop = FALSE] * 1)
upset_df_I <- cbind(protein = rownames(upset_df_I), upset_df_I)

pdf(file.path(claude_dir_I, "DUB_per_sample_UpSet_top25_nature.pdf"), width = 11, height = 6, onefile = FALSE)
print(upset(
  upset_df_I, sets = c(fa_patients_I, sp_patients_I), keep.order = TRUE, order.by = "freq",
  mainbar.y.label = "DUBs shared across this exact set of patients",
  sets.x.label = "DUBs enriched in this patient (of top 25 recurrent)", text.scale = 1.3
))
dev.off()

#-- (3) sample x DUB heatmap ---------------------------------------------------
mat_top_I <- enriched_any_I[top_dubs_I, c(fa_patients_I, sp_patients_I), drop = FALSE] * 1
ann_col_I <- data.frame(cohort = ifelse(colnames(mat_top_I) %in% fa_patients_I, "FA", "Sporadic"),
                       row.names = colnames(mat_top_I))
pheatmap(mat_top_I, cluster_rows = FALSE, cluster_cols = FALSE,
         color = c("white", "#800080"), legend_breaks = c(0, 1), legend_labels = c("not up", "up"),
         annotation_col = ann_col_I,
         annotation_colors = list(cohort = c(FA = "#800080", Sporadic = "#a0a0a4")),
         gaps_col = length(fa_patients_I),
         main = "Top 25 most recurrently up-regulated DUBs (per patient)",
         filename = file.path(claude_dir_I, "DUB_per_sample_matrix_top25_nature.pdf"),
         width = 8, height = 7)

#-- (4) recurrence vs cohort-level significance -------------------------------
fa_tt_I <- read_csv(file.path(sp_dir, "FA_T_vs_FA_N_annotated.csv"), show_col_types = FALSE)
sp_tt_I <- read_csv(file.path(sp_dir, "SP_T_vs_SP_N_annotated.csv"), show_col_types = FALSE)
sig_fa_I <- fa_tt_I %>% filter(adj.P.Val < 0.05, logFC > 0) %>% pull(protein)
sig_sp_I <- sp_tt_I %>% filter(adj.P.Val < 0.05, logFC > 0) %>% pull(protein)
recur_I <- recur_I %>% mutate(sig_either_cohort = protein %in% union(sig_fa_I, sig_sp_I))

p_scatter_I <- ggplot(recur_I, aes(x = n_samples_up_any, y = mean_delta, color = sig_either_cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 2.5, alpha = 0.85) +
  scale_color_manual(values = c(`TRUE` = "#800080", `FALSE` = "#a0a0a4"),
                      labels = c(`TRUE` = "significant in \u2265 1 cohort (group mean)",
                                 `FALSE` = "not significant at cohort level"), name = NULL) +
  scale_x_continuous(breaks = 0:n_patients_I) +
  theme_bw(base_size = 13) + theme(legend.position = "top") +
  labs(x = sprintf("number of patients (of %d) with tumor > adj.nt", n_patients_I),
       y = "mean \u0394 (log2, tumor \u2212 adj.nt) across all paired patients",
       title = "DUB recurrence vs. mean effect size")
ggsave(file.path(claude_dir_I, "DUB_recurrence_vs_significance_nature.pdf"), p_scatter_I, width = 6.5, height = 6)


# =============================================================================
# SECTION J: from ddr_lineage_usp28_downstream_analyses.R - ONLY the DDR
# concordance plot (its section 6b) and the USP28-vs-substrate correlation
# (its section 7). The group-mean heatmaps, dot-plot summaries, EGFR/
# lineage/ALDH panels and lineage volcanoes from that script stay in 06
# (they summarise all-samples pathway/protein levels, not a cross-cohort
# comparison). Architecture preserved as-is: save_nature_figure()/direct
# ggsave() to a final-sized PDF, same reasoning as Section I above.
# =============================================================================

# NOTE: pub_scale_nature.R (NATURE_* size constants, nature_text_theme(),
# save_nature_figure()) is NOT included in this repo - it is a personal-
# machine helper file, not part of the tracked analysis. This script still
# calls those functions; point this source() at your own copy, or swap them
# for plain theme_bw()/ggsave() as the other figure_3-*.R scripts here do.
# source("pub_scale_nature.R")

base_dir_J <- OUT_DIR
out_dir_J  <- file.path(base_dir_J, "ddr_lineage_usp28_downstream")
dir.create(out_dir_J, recursive = TRUE, showWarnings = FALSE)

expr_mat_all_J <- as.matrix(read.csv(file.path(base_dir_J, "expr_mat_all.csv"), row.names = 1, check.names = FALSE))
sample_info_J  <- read.csv(file.path(base_dir_J, "sample_info_all.csv"), check.names = FALSE) %>%
  mutate(tissue_type = trimws(tissue_type))
ann_J <- read.csv(file.path(RAW_DATA_DIR, "annotation_table.csv")) %>% clean_names()

expr_gene_df_J <- expr_mat_all_J %>% as.data.frame() %>% rownames_to_column("protein_ids") %>%
  left_join(ann_J %>% dplyr::select(protein_ids, genes), by = "protein_ids") %>%
  filter(!is.na(genes)) %>%
  group_by(genes) %>% summarise(across(where(is.numeric), mean), .groups = "drop")
expr_gene_J <- as.matrix(expr_gene_df_J[, -1]); rownames(expr_gene_J) <- expr_gene_df_J$genes
storage.mode(expr_gene_J) <- "numeric"

sample_info_J <- sample_info_J[match(colnames(expr_gene_J), sample_info_J$sample_id), ]

CONTRAST_NAMES_J <- c("FA_T_vs_FA_N", "SP_T_vs_SP_N", "DeltaDelta", "FA_T_vs_SP_T", "FA_N_vs_SP_N", "Combined_T_vs_TF")
contrast_tabs_J <- lapply(CONTRAST_NAMES_J, function(nm) {
  read_csv(file.path(sp_dir, paste0(nm, "_annotated.csv")), show_col_types = FALSE) %>%
    distinct(protein, .keep_all = TRUE)
})
names(contrast_tabs_J) <- CONTRAST_NAMES_J

build_stat_table_J <- function(genes) {
  out <- tibble(protein = genes)
  for (nm in CONTRAST_NAMES_J) {
    tt <- contrast_tabs_J[[nm]] %>% dplyr::select(protein, logFC, adj.P.Val) %>%
      rename_with(~paste0(., "_", nm), -protein)
    out <- left_join(out, tt, by = "protein")
  }
  out$detected_in_MS <- out$protein %in% rownames(expr_gene_J)
  out
}

usp28_raw_J <- readxl::read_excel(here("data", "USP28substrates.xlsx"))$gene
usp28_alias_J <- c(FBW7 = "FBXW7", Claspin = "CLSPN", KDM1a = "KDM1A",
                   `HIF-1a` = "HIF1A", Mast1 = "MASTL", PPAR = "PPARG")
USP28_SUBSTRATES_J <- unname(ifelse(usp28_raw_J %in% names(usp28_alias_J), usp28_alias_J[usp28_raw_J], usp28_raw_J))

DDR_PANELS_J <- list(
  FA_ICL_repair = c("FANCA","FANCB","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCI","FANCL",
                     "FANCM","FAAP24","FAAP100","UBE2T","BRCA2","BRCA1","PALB2","RAD51C","XRCC2",
                     "SLX4","ERCC4","REV1","RMI1","RMI2","BLM","TOP3A","FAN1"),
  Homologous_recombination = c("BRCA1","BRCA2","PALB2","RAD51","RAD51B","RAD51C","RAD51D","RAD52",
                                 "RAD54L","XRCC2","XRCC3","MRE11","RAD50","NBN","BRIP1","ATM","ATR",
                                 "TOPBP1","RPA1","RPA2","RPA3","BARD1"),
  NHEJ = c("XRCC5","XRCC6","PRKDC","LIG4","XRCC4","NHEJ1","POLL","POLM","DCLRE1C"),
  Nucleotide_excision_repair = c("XPA","XPC","ERCC1","ERCC2","ERCC3","ERCC4","ERCC5","RPA1","RPA2",
                                   "DDB1","DDB2","RAD23A","RAD23B","CETN2","POLE","LIG1","CCNH","GTF2H1"),
  Base_excision_repair = c("OGG1","XRCC1","POLB","LIG3","APEX1","PARP1","PARP2","MUTYH","NEIL1",
                             "NEIL2","FEN1","PCNA","NTHL1"),
  Mismatch_repair = c("MLH1","MSH2","MSH3","MSH6","PMS2","PMS1","MLH3","EXO1","RFC1","RPA1"),
  Translesion_synthesis = c("POLH","POLI","POLK","REV1","REV3L","POLD3","UBE2N","RAD18","PCNA","MAD2L2"),
  Checkpoint_damage_response = c("ATM","ATR","CHEK1","CHEK2","TP53","MDC1","TP53BP1","H2AFX","CLSPN","RPA1")
)

#-- J1 (6b): DDR concordance plot --------------------------------------------
ddr_all_J <- bind_rows(lapply(names(DDR_PANELS_J), function(nm) {
  stat <- build_stat_table_J(DDR_PANELS_J[[nm]]) %>% filter(detected_in_MS)
  stat$panel <- nm
  stat
})) %>% distinct(protein, .keep_all = TRUE)

ddr_all_J <- ddr_all_J %>% mutate(sig_either = adj.P.Val_FA_T_vs_FA_N < 0.05 | adj.P.Val_SP_T_vs_SP_N < 0.05)
ct_J <- cor.test(ddr_all_J$logFC_FA_T_vs_FA_N, ddr_all_J$logFC_SP_T_vs_SP_N)
lim_J <- max(abs(c(ddr_all_J$logFC_FA_T_vs_FA_N, ddr_all_J$logFC_SP_T_vs_SP_N))) * 1.15

p_concordance_J <- ggplot(ddr_all_J, aes(logFC_FA_T_vs_FA_N, logFC_SP_T_vs_SP_N)) +
  geom_hline(yintercept = 0, color = "grey90") + geom_vline(xintercept = 0, color = "grey90") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(aes(fill = panel, size = sig_either), shape = 21, color = "black", stroke = 0.2, alpha = 0.85) +
  scale_size_manual(values = c(`TRUE` = 2.2, `FALSE` = 1), guide = "none") +
  coord_equal(xlim = c(-lim_J, lim_J), ylim = c(-lim_J, lim_J)) +
  labs(title = "DNA repair proteins move together in both cohorts",
       subtitle = sprintf("Pearson r = %.2f, p = %.1e (n = %d detected DDR proteins, 8 pathways)",
                          ct_J$estimate, ct_J$p.value, nrow(ddr_all_J)),
       x = "logFC: FA SCC vs FA adj.nt", y = "logFC: Sporadic SCC vs Sporadic adj.nt", fill = "DDR sub-pathway") +
  theme_bw()
save_nature_figure(p_concordance_J, file.path(out_dir_J, "concordance_DDR_FA_vs_Sporadic_nature.pdf"),
                   target_width_mm = NATURE_SINGLE_COL_MM, target_height_mm = 100)

#-- J2 (7): USP28 vs substrate correlation (per cohort) -----------------------
paired_wide_J <- sample_info_J %>%
  dplyr::select(sample_id, new_code, tissue_type, tumor_classification) %>%
  pivot_wider(id_cols = c(new_code, tumor_classification), names_from = tissue_type, values_from = sample_id) %>%
  filter(!is.na(tumor) & !is.na(`adj. nt`))

substrates_present_J <- setdiff(intersect(USP28_SUBSTRATES_J, rownames(expr_gene_J)), "USP28")
delta_list_J <- lapply(seq_len(nrow(paired_wide_J)), function(i) {
  t_col <- paired_wide_J$tumor[i]; n_col <- paired_wide_J$`adj. nt`[i]
  rec <- tibble(patient = paired_wide_J$new_code[i], cohort = paired_wide_J$tumor_classification[i],
                delta_USP28 = expr_gene_J["USP28", t_col] - expr_gene_J["USP28", n_col])
  for (g in substrates_present_J) rec[[paste0("delta_", g)]] <- expr_gene_J[g, t_col] - expr_gene_J[g, n_col]
  rec
})
delta_df_J <- bind_rows(delta_list_J)
write_csv(delta_df_J, file.path(out_dir_J, "USP28_vs_substrates_patient_deltas.csv"))

corr_rows_J <- lapply(substrates_present_J, function(g) {
  bind_rows(lapply(c("fa", "sporadic"), function(coh) {
    sub <- delta_df_J[delta_df_J$cohort == coh, ]
    x <- sub$delta_USP28; y <- sub[[paste0("delta_", g)]]
    ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 3) return(tibble(substrate = g, cohort = coh, n = sum(ok), pearson_r = NA_real_, p = NA_real_))
    ctg <- suppressWarnings(cor.test(x[ok], y[ok]))
    tibble(substrate = g, cohort = coh, n = sum(ok), pearson_r = unname(ctg$estimate), p = ctg$p.value)
  }))
})
corr_df_J <- bind_rows(corr_rows_J) %>%
  group_by(cohort) %>% mutate(padj_BH = p.adjust(p, method = "BH")) %>% ungroup() %>% arrange(substrate, cohort)
write_csv(corr_df_J, file.path(out_dir_J, "USP28_vs_substrates_correlation_stats_by_cohort.csv"))

delta_long_J <- delta_df_J %>%
  pivot_longer(starts_with("delta_") & !matches("delta_USP28$"), names_to = "substrate", values_to = "delta_substrate") %>%
  mutate(substrate = sub("^delta_", "", substrate))
cohort_colors_J <- c(fa = "#800080", sporadic = "#a0a0a4")

p_corr_J <- ggplot(delta_long_J, aes(delta_USP28, delta_substrate, color = cohort)) +
  geom_hline(yintercept = 0, color = "grey85") + geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 1) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.35) +
  facet_wrap(~substrate, scales = "free_y") +
  scale_color_manual(values = cohort_colors_J) +
  labs(x = expression(Delta*" USP28 (T - adj.nt)"), y = expression(Delta*" substrate (T - adj.nt)"),
       title = "Per-patient USP28 vs substrate abundance change, fit separately by cohort") +
  theme_bw()
save_nature_figure(p_corr_J, file.path(out_dir_J, "scatter_USP28_vs_substrates_deltas_by_cohort_nature.pdf"),
                   target_width_mm = NATURE_DOUBLE_COL_MM, target_height_mm = 180)

corr_wide_J <- corr_df_J %>% dplyr::select(substrate, cohort, pearson_r) %>%
  pivot_wider(names_from = cohort, values_from = pearson_r) %>%
  filter(!is.na(fa) | !is.na(sporadic)) %>%
  mutate(max_abs_r = pmax(abs(fa), abs(sporadic), na.rm = TRUE)) %>%
  arrange(max_abs_r) %>% mutate(substrate = factor(substrate, levels = substrate))
corr_long_J <- corr_wide_J %>% pivot_longer(c(fa, sporadic), names_to = "cohort", values_to = "pearson_r")

p_corr_summary_J <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(data = corr_wide_J, aes(x = fa, xend = sporadic, y = substrate, yend = substrate),
               color = "grey70", linewidth = 0.4) +
  geom_point(data = corr_long_J, aes(pearson_r, substrate, color = cohort), size = 1.8) +
  scale_color_manual(values = cohort_colors_J, labels = c(fa = "FA", sporadic = "Sporadic")) +
  labs(x = "Pearson r: \u0394 USP28 vs \u0394 substrate (per patient)", y = NULL, color = NULL,
       title = "USP28-substrate correlation, FA vs sporadic cohort") +
  theme_bw()
save_nature_figure(p_corr_summary_J, file.path(out_dir_J, "USP28_vs_substrates_correlation_by_cohort_nature.pdf"),
                   target_width_mm = NATURE_SINGLE_COL_MM,
                   target_height_mm = min(NATURE_MAX_HEIGHT_MM, 30 + 5 * nlevels(corr_wide_J$substrate)))

message("05_interaction_rewiring_and_cross_cohort_panels.R complete.")
