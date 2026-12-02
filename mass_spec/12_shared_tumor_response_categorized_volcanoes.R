# =============================================================================
# 12_shared_tumor_response_categorized_volcanoes.R
# -----------------------------------------------------------------------------
# "Shared tumor response" chapter support figure. 
#
#   - Proliferation : HALLMARK_E2F_TARGETS + HALLMARK_G2M_CHECKPOINT,
#                      pooled into a single colour (one colour per category,
#                      matching how DDR was originally pooled)
#   - DDR            : SIX separate official KEGG pathways - BASE_EXCISION_
#                      REPAIR, NUCLEOTIDE_EXCISION_REPAIR, MISMATCH_REPAIR,
#                      HOMOLOGOUS_RECOMBINATION, NON_HOMOLOGOUS_END_JOINING,
#                      FANCONI_ANEMIA_PATHWAY - kept as 6 sub-colours in ONE
#                      panel (not pooled), per Viola's correction above.
#                      These 6 KEGG pathways share substantial machinery
#                      (POLD1-4, PCNA, LIG1, RPA1-4, FEN1, RAD50, MRE11,
#                      BLM, TOP3A/B, MUS81, RAD51C and more recur across
#                      several lists), so a gene in >=2 of the 6 is NOT
#                      silently assigned to just one pathway - it gets its
#                      own "2+ pathways" category (see assign_categories_12()
#                      below), the same convention Viola's own existing DDR
#                      concordance scatter already uses (white = "assigned
#                      to two or more pathways"). This fix also applies to
#                      every other multi-category panel below (GSVA shared
#                      programme's 3 Hallmark sets do overlap by 13 genes -
#                      an earlier version of this script silently
#                      mis-assigned those via first-match-wins; corrected
#                      here).
#   - GSVA shared     : HALLMARK_UNFOLDED_PROTEIN_RESPONSE +
#     programme         HALLMARK_PROTEIN_SECRETION + HALLMARK_MYC_TARGETS_V1,
#                      kept as 3 sub-colours in ONE panel (not pooled) to
#                      match the granularity already shown in the existing
#                      gsva_vis1_shared_programme_dotplot
#   - DUB family      : GOMF_DEUBIQUITINASE_ACTIVITY (GO:0101005), the same
#                      dub_list_official set already used in scripts 05/06 -
#                      pulled fresh here (not re-sourcing script 05) so this
#                      script stays standalone, matching the existing
#                      convention of each numbered script loading its own
#                      data/gene sets (see e.g. 05 Section J's note on why
#                      it keeps its own copy of the SETUP load)
#
# Per-category output (ONE volcano per category, per Viola's AskUserQuestion
# choice "one volcano per category"):
#   - full-proteome + zoom volcano (grey background, category in colour,
#     dashed significance lines, ggrepel labels) - same visual grammar as
#     06's lineage_volcano_F(), generalised here as categorized_volcano_12()
#     (verbatim port of that function, renamed since this script doesn't
#     source 06)
#   - a concordance-zoom panel (FA log2FC vs sporadic log2FC, Spearman rho)
#     for that category's genes, same style as 05's
#     plot_concordance_zoom_H() / deltadelta_concordance_zoom_* triptych,
#     but built on RAW tumor-vs-adj.nt logFC per cohort (FA_T_vs_FA_N /
#     SP_T_vs_SP_N), not the interaction/DeltaDelta term those use - this is
#     a direct "do both cohorts move the same way" check, not an
#     FA-specific-vs-shared decomposition (per Viola's AskUserQuestion
#     choice "yes, build the concordance scatter")
#
# OUTPUT (into out_dir12)
#   volcano_<category>_<contrast>_nature.pdf    x 8  (4 categories x 2 cohorts)
#   volcano_<category>_<contrast>_table.csv     x 8  (full per-protein stats + category membership)
#   concordance_zoom_<category>_nature.pdf      x 4
#   concordance_zoom_<category>_table.csv       x 4  (merged FA/SP logFC, category genes only)
#   concordance_zoom_quad_nature.pdf                 (all 4 panels, one composite row)
#   concordance_zoom_stats_summary.csv               (N / Spearman rho / p per category - quotable in text)
# Every panel is ALSO stash_plot()'d individually so 07_render_figures_
# nature.R's normal per-id Nature rendering works for any panel on its own;
# add the new ids to that script's figure-size table before running it
# there (sizes below match the NATURE_* targets used by save_nature_figure()
# in this script).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(here)
  library(msigdbr)
})

# stash_plot()/load_stashed_plot()/save_checkpoint()/load_checkpoint(), and the
# RAW_DATA_DIR / PROJECT_DATA_DIR / OUT_DIR path variables used throughout this
# script, all come from 00_setup_and_helpers.R - run that first, in this same
# folder (it also works if you just define those three yourself; see its header).
# NOTE: pub_scale_nature.R (NATURE_* size constants, nature_text_theme(),
# save_nature_figure()) is NOT included in this repo - it is a personal-
# machine helper file, not part of the tracked analysis. This script still
# calls those functions; point this source() at your own copy, or swap them
# for plain theme_bw()/ggsave() as the other figure_3-*.R scripts here do.
# source("pub_scale_nature.R")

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

base_dir12 <- OUT_DIR
sp_dir12   <- file.path(base_dir12, "single_proteins")
out_dir12  <- file.path(base_dir12, "shared_tumor_response_categorized")
dir.create(out_dir12, recursive = TRUE, showWarnings = FALSE)
options(pub_scale.cache_dir = file.path(base_dir12, "figure_cache"))

PVAL_CUTOFF_12 <- 0.05
LFC_CUTOFF_12  <- 1
# Label + fill used whenever a panel has >1 named category and a gene
# belongs to more than one of them - see assign_categories_12() in Section 4.
MULTI_LABEL_12 <- "≥ 2 pathways"
MULTI_COLOR_12 <- "white"

# =============================================================================
# SECTION 1: load the two tumor-vs-adj.nt contrasts
# =============================================================================

contrast_tabs12 <- list(
  FA_T_vs_FA_N = read_csv(file.path(sp_dir12, "FA_T_vs_FA_N_annotated.csv"), show_col_types = FALSE),
  SP_T_vs_SP_N = read_csv(file.path(sp_dir12, "SP_T_vs_SP_N_annotated.csv"), show_col_types = FALSE)
)
CONTRAST_TITLES_12 <- c(
  FA_T_vs_FA_N = "FA SCC vs FA adj.nt",
  SP_T_vs_SP_N = "Sporadic SCC vs Sporadic adj.nt"
)

# =============================================================================
# SECTION 2: official gene sets, pulled live via msigdbr()
# Same lookup pattern as scripts 04/05/06/11 (sym_col/cat_col column-name
# detection handles msigdbr's v2023 -> v2024 gs_cat/gs_collection rename).
# =============================================================================

m_all_12   <- msigdbr::msigdbr(species = "Homo sapiens")
cat_col_12 <- intersect(c("gs_collection", "gs_cat"), colnames(m_all_12))[1]
sym_col_12 <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all_12))[1]

get_hallmark_12 <- function(set_name) {
  genes <- m_all_12 %>% filter(gs_name == set_name) %>% pull(.data[[sym_col_12]]) %>% unique() %>% sort()
  if (length(genes) == 0) stop("MSigDB set not found in this msigdbr install: ", set_name)
  genes
}

E2F_TARGETS_12       <- get_hallmark_12("HALLMARK_E2F_TARGETS")
G2M_CHECKPOINT_12    <- get_hallmark_12("HALLMARK_G2M_CHECKPOINT")
UPR_12               <- get_hallmark_12("HALLMARK_UNFOLDED_PROTEIN_RESPONSE")
PROTEIN_SECRETION_12 <- get_hallmark_12("HALLMARK_PROTEIN_SECRETION")
MYC_TARGETS_V1_12    <- get_hallmark_12("HALLMARK_MYC_TARGETS_V1")

# KEGG DDR sub-pathways (replaces the earlier pooled HALLMARK_DNA_REPAIR -
# see header). These 6 are hardcoded literal gene vectors, NOT pulled live
# via get_hallmark_12()/msigdbr(), unlike the Hallmark and GOMF sets above -
# confirmed necessary by Viola's own check (2026-11-08) of her installed
# msigdbr: msigdbr(species="Homo sapiens") %>% filter(grepl("FANCONI",
# gs_name)) %>% distinct(gs_name) returned NEITHER "KEGG_FANCONI_ANEMIA_
# PATHWAY" NOR any "KEGG_LEGACY_..." variant - only
# "KEGG_MEDICUS_REFERENCE_FANCONI_ANEMIA_PATHWAY" (plus GOCC/HP/MATHEW/PID/
# REACTOME/WP sets under other collections). KEGG_MEDICUS is a newer, separate
# KEGG reference-pathway curation, not a renamed copy of the classic hsa03460
# pathway map - substituting it would silently swap in a different gene set,
# not just a different vintage of the same one. Since msigdbr's KEGG naming
# is evidently unstable across installs/versions (KEGG's 2023 licensing
# split into LEGACY vs MEDICUS collections), these 6 sets are hardcoded here
# as the exact, already-verified gene lists documented and counted in
# /home/claude/genesets/kegg_ddr_sets.py (5 of 6 from MSigDB's KEGG_LEGACY
# mirror pages, counts verified against each page's own stated total;
# KEGG_FANCONI_ANEMIA_PATHWAY from KEGG's own REST API, hsa03460 GENE block,
# since MSigDB's mirror page for that one returned a client error on every
# attempt). This guarantees identical gene sets between this script and the
# Python preview regardless of gene-set-name drift in any msigdbr version.
KEGG_BER_12 <- c(
  "PARP2","PARP3","HMGB1P1","POLD3","PARP1","PARP4","FEN1","SMUG1","NEIL2","APEX2",
  "POLL","HMGB1","APEX1","LIG1","LIG3","MPG","MUTYH","NTHL1","OGG1","PCNA",
  "POLE3","POLB","POLD1","POLD2","POLE","POLE2","NEIL3","POLE4","POLD4","HMGB1P40",
  "TDG","UNG","XRCC1","NEIL1","MBD4"
)
KEGG_NER_12 <- c(
  "CDK7","CETN2","POLD3","ERCC8","DDB1","DDB2","ERCC1","ERCC2","ERCC3","ERCC4",
  "ERCC5","ERCC6","GTF2H1","GTF2H2","GTF2H3","GTF2H4","RPA4","LIG1","GTF2H5","MNAT1",
  "PCNA","POLE3","POLD1","POLD2","POLE","POLE2","POLE4","POLD4","RAD23A","RAD23B",
  "RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","XPA","XPC",
  "CUL4B","CUL4A","CCNH","RBX1"
)
KEGG_MMR_12 <- c(
  "POLD3","MLH3","MSH6","RPA4","LIG1","MLH1","MSH2","MSH3","PCNA","PMS2",
  "POLD1","POLD2","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2",
  "RPA3","SSBP1","EXO1"
)
KEGG_HR_12 <- c(
  "RAD50","POLD3","EME1","RAD54B","RPA4","MRE11","NBN","POLD1","POLD2","POLD4",
  "RAD51","RAD51C","RAD51B","RAD51D","RAD52","RPA1","RPA2","RPA3","BLM","SSBP1",
  "BRCA2","TOP3A","XRCC2","XRCC3","SEM1","MUS81","RAD54L","TOP3B"
)
KEGG_NHEJ_12 <- c(
  "RAD50","DNTT","FEN1","XRCC6","POLL","POLM","LIG4","MRE11","PRKDC","DCLRE1C",
  "XRCC4","XRCC5","NHEJ1"
)
# From KEGG's own REST API (hsa03460 GENE block), not MSigDB - see comment
# block above. Includes interacting/downstream factors beyond the core
# FANC-letter genes (e.g. MLH1, PMS2, ATR, ATRIP, the translesion
# polymerases POLH/POLK/POLI/POLN/REV1/REV3L) - this is KEGG's own
# definition of the pathway map, used as-is.
KEGG_FA_12 <- c(
  "CENPS-CORT","POLI","RMI2","EME1","EME2","CENPX","ERCC1","ERCC4","FANCA","FANCC",
  "FANCD2","FANCE","FANCB","FANCF","FANCG","FAN1","UBE2T","RPA4","HES1","POLN",
  "CENPS","MLH1","POLK","REV1","PMS2","POLH","ATR","SLX1A","FANCL","FANCI",
  "WDR48","FANCM","RAD51","RAD51C","REV3L","RPA1","RPA2","RPA3","BLM","BRCA1",
  "BRCA2","TOP3A","USP1","SLX1B","PALB2","RMI1","MUS81","FAAP100","BRIP1","ATRIP",
  "SLX4","TOP3B","FAAP24","TELO2"
)

# Same official GOMF_DEUBIQUITINASE_ACTIVITY (GO:0101005) set as
# dub_list_official in scripts 05/06 - pulled fresh here, see header note.
dub_list_official_12 <- m_all_12 %>%
  filter(gs_name == "GOMF_DEUBIQUITINASE_ACTIVITY") %>%
  pull(.data[[sym_col_12]]) %>% unique() %>% sort()
if (length(dub_list_official_12) == 0) {
  stop("GOMF_DEUBIQUITINASE_ACTIVITY not found in this msigdbr install - ",
       "check the msigdbr version (this matches the dub_list_official lookup ",
       "already used in scripts 05/06).")
}

# Sanity check against the earlier-reported detected count for this set
# (65 of 121 detected, already quoted to Viola in the DUB-upregulation-
# proportion plot discussion) - a loud warning, not a hard stop, since a
# newer msigdbr release could legitimately shift this slightly.
n_dub_detected_12 <- sum(unique(c(contrast_tabs12$FA_T_vs_FA_N$protein, contrast_tabs12$SP_T_vs_SP_N$protein))
                          %in% dub_list_official_12)
message(sprintf("GOMF_DEUBIQUITINASE_ACTIVITY: %d official genes, %d detected in this cohort (expected ~65).",
                 length(dub_list_official_12), n_dub_detected_12))

# =============================================================================
# SECTION 3: category -> colour definitions
# One colour per category (pooled), EXCEPT the GSVA shared programme, which
# keeps 3 sub-colours to match gsva_vis1_shared_programme_dotplot's
# granularity. Colours are a fixed, colourblind-safe (Okabe-Ito) set, chosen
# to not collide with the existing lineage-volcano colours
# (LINEAGE_CAT_COLORS_E: #D55E00/#009E73/#0072B2) or the pipeline's
# cohort/tissue colours (#800080/#A0A0A4/#CB4154/#DCC9A3), so a reader
# comparing this figure against the existing lineage/DDR/cohort figures
# never sees the same hue mean two different things.
# =============================================================================

PANELS_12 <- list(
  proliferation = list(
    title = "Cell-cycle / proliferation",
    categories = list(`Proliferation (E2F + G2M targets, Hallmark)` = sort(union(E2F_TARGETS_12, G2M_CHECKPOINT_12))),
    colors = c(`Proliferation (E2F + G2M targets, Hallmark)` = "#0072B2")
  ),
  ddr = list(
    title = "DNA damage response",
    categories = list(
      `Base excision repair (KEGG)`         = KEGG_BER_12,
      `Nucleotide excision repair (KEGG)`   = KEGG_NER_12,
      `Mismatch repair (KEGG)`              = KEGG_MMR_12,
      `Homologous recombination (KEGG)`     = KEGG_HR_12,
      `Non-homologous end joining (KEGG)`   = KEGG_NHEJ_12,
      `Fanconi anemia pathway (KEGG)`       = KEGG_FA_12
    ),
    colors = c(
      `Base excision repair (KEGG)`       = "#E69F00",
      `Nucleotide excision repair (KEGG)` = "#56B4E9",
      `Mismatch repair (KEGG)`            = "#009E73",
      `Homologous recombination (KEGG)`   = "#CC79A7",
      `Non-homologous end joining (KEGG)` = "#0072B2",
      `Fanconi anemia pathway (KEGG)`     = "#D55E00"
    )
  ),
  gsva_shared = list(
    title = "GSVA shared tumor programme (UPR / secretion / MYC)",
    categories = list(
      `Unfolded protein response (Hallmark)` = UPR_12,
      `Protein secretion (Hallmark)`         = PROTEIN_SECRETION_12,
      `MYC targets V1 (Hallmark)`            = MYC_TARGETS_V1_12
    ),
    colors = c(
      `Unfolded protein response (Hallmark)` = "#E69F00",
      `Protein secretion (Hallmark)`         = "#009E73",
      `MYC targets V1 (Hallmark)`            = "#56B4E9"
    )
  ),
  dub = list(
    title = "Deubiquitinase family",
    categories = list(`Deubiquitinases (GO:0101005, official)` = dub_list_official_12),
    colors = c(`Deubiquitinases (GO:0101005, official)` = "#CC79A7")
  )
)

# =============================================================================
# SECTION 4: categorized volcano - adapted from 06's lineage_volcano_F()
# (renamed/generalised since this script doesn't source 06), with one fix:
# lineage_volcano_F()'s own gene2cat <- stack(categories) step assigns a
# gene to EVERY category it appears in, so a left_join() on it silently
# duplicates that protein's row once per extra category membership -
# harmless for LINEAGE_CATEGORIES_E (basal/spinous/cornified genes don't
# overlap) but wrong here, where the 6 KEGG DDR pathways overlap heavily
# (see header) and the 3 GSVA-shared Hallmark sets overlap by 13 genes.
# assign_categories_12() below resolves every gene to exactly one row:
# its single category if it's only in one list, or MULTI_LABEL_12 if it's
# in >=2 - the same "2+ pathways" convention Viola's own existing DDR
# concordance scatter already uses (also used by concordance_zoom_12() in
# Section 5, so both panel types treat overlap identically).
# =============================================================================

assign_categories_12 <- function(categories, multi_label = MULTI_LABEL_12) {
  gene2cat_long <- stack(categories) %>%
    transmute(protein = as.character(values), category = as.character(ind)) %>%
    distinct(protein, category)
  multi_genes <- gene2cat_long %>% count(protein) %>% filter(n > 1) %>% pull(protein)
  gene2cat_long %>%
    mutate(category = if_else(protein %in% multi_genes, multi_label, category)) %>%
    distinct(protein, .keep_all = TRUE)
}

categorized_volcano_12 <- function(contrast_name, title, fname, categories, cat_colors,
                                    legend_name = "Category",
                                    pval_cutoff = PVAL_CUTOFF_12, logfc_cutoff = LFC_CUTOFF_12) {
  df <- contrast_tabs12[[contrast_name]] %>%
    filter(!is.na(logFC), !is.na(adj.P.Val)) %>%
    mutate(neglog10adjP = -log10(pmax(adj.P.Val, 1e-30)))

  gene2cat <- assign_categories_12(categories)
  df <- df %>% left_join(gene2cat, by = "protein")
  bg <- df %>% filter(is.na(category))
  fg <- df %>% filter(!is.na(category))
  plot_colors <- cat_colors
  if (length(categories) > 1) plot_colors[MULTI_LABEL_12] <- MULTI_COLOR_12

  x_lo <- min(fg$logFC, -logfc_cutoff); x_hi <- max(fg$logFC, logfc_cutoff)
  x_span <- max(x_hi - x_lo, 1)
  zxlim <- c(x_lo - 0.25 * x_span, x_hi + 0.25 * x_span)
  y_hi <- max(fg$neglog10adjP, -log10(pval_cutoff))
  zylim <- c(-0.05 * y_hi, y_hi * 1.35)

  base_layers <- function(show_labels) {
    list(
      geom_point(data = bg, aes(logFC, neglog10adjP), color = "grey85", size = 0.4, alpha = 0.6),
      geom_point(data = fg, aes(logFC, neglog10adjP, fill = category), shape = 21, size = 2, color = "black", stroke = 0.25),
      if (show_labels) geom_text_repel(data = fg, aes(logFC, neglog10adjP, label = protein),
                       size = NATURE_LABEL_MM * 1.05, max.overlaps = Inf, box.padding = 0.5,
                       point.padding = 0.25, min.segment.length = 0, force = 4, force_pull = 0.5,
                       max.iter = 20000, max.time = 2, segment.size = 0.2, segment.alpha = 0.6, seed = 42),
      geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "grey50"),
      geom_hline(yintercept = -log10(pval_cutoff), linetype = "dashed", color = "grey50"),
      scale_fill_manual(values = plot_colors, na.translate = FALSE, name = legend_name)
    )
  }

  p_main <- ggplot() + base_layers(show_labels = FALSE) +
    annotate("rect", xmin = zxlim[1], xmax = zxlim[2], ymin = zylim[1], ymax = zylim[2],
             fill = NA, color = "grey40", linetype = "dashed", linewidth = 0.3) +
    labs(title = "Full proteome", x = "logFC (tumor vs adj.nt)", y = "-log10(adj. P value)") +
    theme_bw() + theme(legend.position = "none")

  p_zoom <- ggplot() + base_layers(show_labels = TRUE) +
    coord_cartesian(xlim = zxlim, ylim = zylim) +
    labs(title = "Zoom: category members", x = "logFC (tumor vs adj.nt)", y = NULL) +
    theme_bw() + theme(legend.position = "bottom")

  p <- (p_main | p_zoom) + plot_annotation(title = title, theme = theme(plot.title = element_text(hjust = 0.5)))
  save_nature_figure(p, file.path(out_dir12, paste0(fname, "_nature.pdf")),
                      target_width_mm = NATURE_DOUBLE_COL_MM, target_height_mm = 110)
  stash_plot(p, fname)
  write_csv(
    df %>% select(protein, logFC, adj.P.Val, neglog10adjP, category) %>%
      arrange(desc(!is.na(category)), adj.P.Val),
    file.path(out_dir12, paste0(fname, "_table.csv"))
  )
  invisible(p)
}

for (panel_key in names(PANELS_12)) {
  panel <- PANELS_12[[panel_key]]
  for (contrast_name in names(contrast_tabs12)) {
    categorized_volcano_12(
      contrast_name = contrast_name,
      title = paste0(CONTRAST_TITLES_12[[contrast_name]], " \u2013 ", panel$title),
      fname = paste0("volcano_", panel_key, "_", contrast_name),
      categories = panel$categories,
      cat_colors = panel$colors,
      legend_name = if (panel_key == "gsva_shared") "Hallmark set" else "Category"
    )
  }
}

# =============================================================================
# SECTION 5: concordance zoom - FA log2FC vs sporadic log2FC, per category.
# Same style/stats as 05's plot_concordance_zoom_H(), but on RAW
# tumor-vs-adj.nt logFC per cohort (not the interaction/DeltaDelta term) -
# this merges contrast_tabs12's two tables directly rather than reusing 05's
# interaction_ranked_H.
# =============================================================================

concordance_merged_12 <- contrast_tabs12$FA_T_vs_FA_N %>%
  select(protein, logfc_fa = logFC, padj_fa = adj.P.Val) %>%
  inner_join(
    contrast_tabs12$SP_T_vs_SP_N %>% select(protein, logfc_sp = logFC, padj_sp = adj.P.Val),
    by = "protein"
  )

concordance_zoom_12 <- function(panel_key) {
  panel <- PANELS_12[[panel_key]]
  gene2cat <- assign_categories_12(panel$categories)
  df <- concordance_merged_12 %>%
    inner_join(gene2cat, by = "protein") %>%
    filter(!is.na(logfc_fa), !is.na(logfc_sp))

  sr <- cor.test(df$logfc_fa, df$logfc_sp, method = "spearman", exact = FALSE)
  rho <- unname(sr$estimate); p_val <- sr$p.value
  p_text <- if (p_val < 1e-300) "< 1e-300" else format(p_val, digits = 3, scientific = TRUE)
  stat_text <- paste0("Spearman \u03c1 = ", round(rho, 3), "\np ", p_text, "\nN = ", nrow(df))

  lim_range <- range(c(df$logfc_fa, df$logfc_sp), na.rm = TRUE)
  pad <- 0.08 * diff(lim_range)
  lims <- c(lim_range[1] - pad, lim_range[2] + pad)

  plot_colors <- panel$colors
  if (length(panel$categories) > 1) plot_colors[MULTI_LABEL_12] <- MULTI_COLOR_12
  multi_color <- length(plot_colors) > 1
  p <- ggplot(df, aes(x = logfc_fa, y = logfc_sp)) +
    geom_point(aes(fill = as.character(category)), shape = 21, size = 1.8, color = "black", stroke = 0.2, alpha = 0.85) +
    geom_abline(slope = 1, linetype = "dashed", color = "grey40") +
    annotate("label", x = lims[1], y = lims[2], label = stat_text,
             hjust = 0, vjust = 1, size = 3, label.size = 0.2) +
    coord_cartesian(xlim = lims, ylim = lims) +
    scale_fill_manual(values = plot_colors, name = NULL, guide = if (multi_color) "legend" else "none") +
    theme_classic(base_size = 11) +
    theme(legend.position = if (multi_color) "bottom" else "none") +
    labs(title = panel$title, x = "FA log2FC", y = "Sporadic log2FC")

  write_csv(df, file.path(out_dir12, paste0("concordance_zoom_", panel_key, "_table.csv")))
  list(plot = p, stats = list(rho = rho, p_value = p_val, n = nrow(df)))
}

concordance_results_12 <- lapply(names(PANELS_12), concordance_zoom_12)
names(concordance_results_12) <- names(PANELS_12)

for (panel_key in names(concordance_results_12)) {
  p <- concordance_results_12[[panel_key]]$plot
  save_nature_figure(p, file.path(out_dir12, paste0("concordance_zoom_", panel_key, "_nature.pdf")),
                      target_width_mm = NATURE_SINGLE_COL_MM * 0.65, target_height_mm = 75)
  stash_plot(p, paste0("concordance_zoom_", panel_key))
}

# Composite row, same device as 05's concordance_zoom_triptych.pdf (patchwork
# needs direct ggsave(), not stash_plot()/render_from_cache()'s `+` restyle -
# see 05's own note on this).
p_concordance_quad_12 <- wrap_plots(lapply(concordance_results_12, `[[`, "plot"), nrow = 1) +
  plot_annotation(title = "Concordance of tumor response across shared programmes (FA vs sporadic)")
ggsave(file.path(out_dir12, "concordance_zoom_quad_nature.pdf"), p_concordance_quad_12,
       device = grDevices::cairo_pdf, width = 15.5, height = 4.3)

# Summary table of the Spearman stats behind every panel - handy for quoting
# exact numbers in the figure legend/results text.
concordance_stats_summary_12 <- bind_rows(lapply(names(concordance_results_12), function(k) {
  s <- concordance_results_12[[k]]$stats
  tibble(category = PANELS_12[[k]]$title, n = s$n, rho = s$rho, p_value = s$p_value)
}))
write_csv(concordance_stats_summary_12, file.path(out_dir12, "concordance_zoom_stats_summary.csv"))

message(
  "12_shared_tumor_response_categorized_volcanoes.R complete. ",
  length(PANELS_12) * 2, " categorized volcanoes + ", length(PANELS_12),
  " concordance-zoom panels + 1 composite written to ", out_dir12
)

# =============================================================================
# NOTE FOR 07_render_figures_nature.R
# -----------------------------------------------------------------------------
# This script already writes final-sized PDFs directly (save_nature_figure()/
# ggsave() above), so running it alone is sufficient to get the figures. It
# ALSO stash_plot()'s every panel under these ids, in case you want to
# re-render any single one later through 07's normal per-id pipeline:
#   volcano_proliferation_FA_T_vs_FA_N, volcano_proliferation_SP_T_vs_SP_N,
#   volcano_ddr_FA_T_vs_FA_N, volcano_ddr_SP_T_vs_SP_N,
#   volcano_gsva_shared_FA_T_vs_FA_N, volcano_gsva_shared_SP_T_vs_SP_N,
#   volcano_dub_FA_T_vs_FA_N, volcano_dub_SP_T_vs_SP_N
#     -> c(w = NATURE_DOUBLE_COL_MM, h = 110)  each
#   concordance_zoom_proliferation, concordance_zoom_ddr,
#   concordance_zoom_gsva_shared, concordance_zoom_dub
#     -> c(w = NATURE_SINGLE_COL_MM * 0.65, h = 75)  each
# Add these to 07's figure-size table (same c(w=, h=) pattern as the existing
# deltadelta_concordance_zoom_* entries) if you want them available there too.
# =============================================================================
