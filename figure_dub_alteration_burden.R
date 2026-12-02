# =============================================================================
# figure_dub_alteration_burden.R
# -----------------------------------------------------------------------------
# Introduction figure: deubiquitinases are not recurrently altered in cancer
# genomes, unlike canonical oncogenes.
#   (A) Pan-cancer (32 TCGA PanCancer Atlas studies): per-gene percentage of
#       tumors with a mutation or a high-level amplification, for all
#       protein-coding genes, canonical oncogenes, and DUBs
#   (B) The same, restricted to squamous cell carcinoma (HNSC + LUSC + CESC)
#   (C, D) The same two cohorts with the mutation burden normalised for
#       coding length (observed / expected) - the panels that make the
#       DUB-versus-background comparison interpretable
# Panels A/B are also written on their own (fig_dub_burden_AB_raw.pdf), as
# are C/D, so either pair can go in the thesis alone.
#
# STATUS: RECONSTRUCTION, not a verified port. The analysis is documented in
# the project note DUB_mutational_burden_cBioPortal.md (2026-11-02) - inputs,
# gene lists and resulting medians and p values are all recorded there - but
# the original plotting/analysis code was never saved. This script rebuilds
# the analysis from that note's documented inputs. Numbers should match the
# note; check them against it on the first run, and in particular:
#   - The note took coding length from Ensembl GRCh37 CANONICAL transcripts
#     (Genome Nexus importer, Ensembl 92). This script takes the LONGEST CDS
#     per gene symbol from Ensembl GRCh37 via biomaRt, which is a different
#     rule and will shift the obs/exp values slightly. Set DUB_LENGTH_CSV to
#     the original length table if it still exists - that reproduces the
#     note exactly and removes the biomaRt dependency.
#   - The note's frequencies came from cBioPortal study-view UI exports;
#     this script calls the same endpoints the study view itself uses
#     (/api/mutated-genes/fetch, /api/cna-genes/fetch). cBioPortal data is
#     versioned, so a later portal release can move the numbers.
#
# CHANGE FROM THE EARLIER FIGURE: all Mann-Whitney tests here are TWO-SIDED.
# The earlier version used a one-sided test (alternative: DUBs < oncogenes).
# The effects are large enough that two-sided changes nothing material
# (pan-cancer p goes from 5.4e-5 to about 1.1e-4, SCC from 9.2e-10 to about
# 1.8e-9) and a one-sided test on a partly circular comparator - the
# oncogene lists were themselves selected for recurrent mutation - is not
# worth defending.
#
# Standalone: does NOT need 00_setup_and_helpers.R.
# Needs network access on first run (cBioPortal, GitHub, Ensembl); every
# fetch is cached as a CSV in OUT_DIR_INTRO, so later runs are offline.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork); library(jsonlite); library(httr)
  library(msigdbr)
})

OUT_DIR_INTRO <- Sys.getenv(
  "USP28_INTRO_OUT_DIR",
  file.path(path.expand("~"), "thesis_output", "introduction", "dub_alteration_burden")
)
dir.create(OUT_DIR_INTRO, recursive = TRUE, showWarnings = FALSE)

# Optional: path to the original per-gene coding-length table (columns
# hugoGeneSymbol, cds_length). If set and readable, biomaRt is skipped.
DUB_LENGTH_CSV <- Sys.getenv("DUB_LENGTH_CSV", "")

CBIO <- "https://www.cbioportal.org"

theme_nature <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
}

COL_ALL <- "#D9D9D9"   # all protein-coding genes
COL_ONC <- "#C47F7F"   # canonical oncogenes
COL_DUB <- "#8FA6DB"   # deubiquitinases

# =============================================================================
# 1. Gene sets
# =============================================================================

# --- DUBs: MSigDB GOMF_DEUBIQUITINASE_ACTIVITY (GO:0101005), same set as
#     figure 3-19 / script 05.
m_all   <- msigdbr::msigdbr(species = "Homo sapiens")
sym_col <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(m_all))[1]
dubs_all <- m_all %>%
  filter(gs_name == "GOMF_DEUBIQUITINASE_ACTIVITY") %>%
  pull(.data[[sym_col]]) %>% unique() %>% sort()

# USP17L* is a multicopy tandem array that exome capture cannot map uniquely;
# it supplied 13 of the 14 zero-mutation DUBs and is excluded from the main
# comparison (documented decision in the project note).
dubs <- setdiff(dubs_all, grep("^USP17L", dubs_all, value = TRUE))

# --- Pan-cancer oncogenes: the 54 Mut-driver oncogenes of
#     Vogelstein et al. 2013, Science 339:1546, Table S2A, as distributed in
#     KarchinLab/2020plus. The 10 amplification-only oncogenes of Table S2B
#     are NOT included. Fetched live, with the same list hardcoded as a
#     fallback so the script still runs without GitHub.
ONC_PANCANCER_FALLBACK <- c(
  "ABL1","AKT1","ALK","AR","BCL2","BRAF","CARD11","CBL","CRLF2","CSF1R",
  "CTNNB1","DNMT1","DNMT3A","EGFR","ERBB2","EZH2","FGFR2","FGFR3","FLT3",
  "FOXL2","GATA2","GNA11","GNAQ","GNAS","H3F3A","HIST1H3B","HRAS","IDH1",
  "IDH2","JAK1","JAK2","JAK3","KIT","KLF4","KRAS","MAP2K1","MED12","MET",
  "MPL","MYD88","NFE2L2","NRAS","PDGFRA","PIK3CA","PPP2R1A","PTPN11","RET",
  "SETBP1","SF3B1","SMO","SPOP","SRSF2","TSHR","U2AF1"
)
onc_pan <- tryCatch({
  x <- readLines("https://raw.githubusercontent.com/KarchinLab/2020plus/master/data/gene_lists/oncogenes.txt",
                 warn = FALSE)
  x <- trimws(x); x <- x[nzchar(x)]
  if (length(x) != 54) stop("unexpected length") else x
}, error = function(e) {
  message("Could not fetch the Vogelstein list (", conditionMessage(e),
          ") - using the hardcoded copy.")
  ONC_PANCANCER_FALLBACK
})
# cBioPortal uses the current HGNC symbols for these two histones.
onc_pan <- recode(onc_pan, "H3F3A" = "H3-3A", "HIST1H3B" = "H3C2")

# --- SCC oncogenes (27). Hardcoded, as the KEGG panels in figure_3-17 are,
#     because the list is a curated union across four papers rather than one
#     downloadable resource. Provenance (project note, 2026-11-02):
#     Mutation-activated - Bailey et al. 2018, Cell 173:371, Table S1; genes
#     called oncogene / possible oncogene by 20/20+ in HNSC, LUSC or CESC.
#     Genes Bailey calls TSG in any tissue or in PANCAN were dropped (EP300,
#     KEAP1). MYH9 is a reported HNSCC tumour suppressor elsewhere, but
#     Bailey has no conflicting call, so it stays.
ONC_SCC_MUT <- c("AKT1","ERBB2","ERBB3","FGFR2","FGFR3","HRAS","KLF5","KRAS",
                 "MAPK1","MYH9","NFE2L2","PIK3CA","POLRMT","RAC1","RHOA")
#     Amplification-activated - protein-coding oncogenes named as recurrently
#     or focally amplified in TCGA HNSC 2015 (Nature 517:576), TCGA CESC 2017
#     (Nature 543:378) and Campbell et al. 2018 pan-SCC (Cell Rep 23:194).
#     Non-coding (TERC, PVT1, BCAR4) and immune-checkpoint ligands (CD274,
#     PDCD1LG2) excluded. The TCGA LUSC 2012 paper was not accessible; its
#     classic amplicons (SOX2, TP63, EGFR, FGFR1, CCND1) are already covered.
ONC_SCC_AMP <- c("SOX2","TP63","PIK3CA","ACTL6A","EGFR","ERBB2","FGFR1",
                 "CCND1","E2F1","MYC","YAP1","BIRC2","BIRC3","MECOM","KLF5")
onc_scc <- sort(union(ONC_SCC_MUT, ONC_SCC_AMP))   # 27 genes

stopifnot(length(onc_pan) == 54, length(onc_scc) == 27)
message("Gene sets: ", length(dubs), " DUBs (", length(dubs_all),
        " before dropping USP17L*), ", length(onc_pan), " pan-cancer oncogenes, ",
        length(onc_scc), " SCC oncogenes.")

# =============================================================================
# 2. cBioPortal: per-gene mutation and amplification frequencies
# -----------------------------------------------------------------------------
# These are the two endpoints the cBioPortal study view itself calls to build
# its "Mutated Genes" and "CNA Genes" tables, so the numbers are the same ones
# the UI export gives. Each gene carries its own numberOfProfiledCases, which
# is used as that gene's denominator.
# =============================================================================

cbio_post <- function(path, study_ids) {
  r <- httr::POST(
    paste0(CBIO, path),
    httr::content_type_json(),
    body = as.character(jsonlite::toJSON(list(studyIds = study_ids,
                                              sampleIdentifiers = list()),
                                         auto_unbox = FALSE)),
    encode = "raw"
  )
  httr::stop_for_status(r)
  jsonlite::fromJSON(httr::content(r, as = "text", encoding = "UTF-8"),
                     flatten = TRUE)
}

fetch_cohort <- function(cohort_name, study_ids) {
  cache <- file.path(OUT_DIR_INTRO, paste0("cbioportal_", cohort_name, ".csv"))
  if (file.exists(cache)) {
    message("Using cached ", basename(cache), " - delete it to refetch.")
    return(read_csv(cache, show_col_types = FALSE))
  }
  message("Fetching ", cohort_name, " from cBioPortal (", length(study_ids), " studies) ...")
  mut <- cbio_post("/api/mutated-genes/fetch", study_ids) %>%
    transmute(hugoGeneSymbol,
              mut_altered  = numberOfAlteredCases,
              mut_events   = totalCount,
              mut_profiled = numberOfProfiledCases)
  cna <- cbio_post("/api/cna-genes/fetch", study_ids) %>%
    filter(alteration == 2) %>%                      # GISTIC +2, high-level amplification
    transmute(hugoGeneSymbol,
              amp_altered  = numberOfAlteredCases,
              amp_profiled = numberOfProfiledCases)
  out <- full_join(mut, cna, by = "hugoGeneSymbol")
  write_csv(out, cache)
  out
}

STUDIES_PAN <- paste0(
  c("acc","blca","brca","cesc","chol","coadread","dlbc","esca","gbm","hnsc",
    "kich","kirc","kirp","laml","lgg","lihc","luad","lusc","meso","ov","paad",
    "pcpg","prad","sarc","skcm","stad","tgct","thca","thym","ucec","ucs","uvm"),
  "_tcga_pan_can_atlas_2018")
# ESCC is not included in the SCC cohort (open point in the project note).
STUDIES_SCC <- paste0(c("hnsc","lusc","cesc"), "_tcga_pan_can_atlas_2018")

raw_pan <- fetch_cohort("pancancer", STUDIES_PAN)
raw_scc <- fetch_cohort("scc",       STUDIES_SCC)

# =============================================================================
# 3. Coding length
# =============================================================================

# Three sources, in order of preference. This function NEVER stops the
# script: without coding lengths, panels A and B are still built and panels
# C and D are skipped.
#
#   1. DUB_LENGTH_CSV - the original length table, if it still exists.
#      This is the only option that reproduces the project note exactly.
#   2. TxDb.Hsapiens.UCSC.hg19.knownGene + org.Hs.eg.db. hg19 IS GRCh37, the
#      assembly the note used, and both are ordinary Bioconductor data
#      packages: once installed, no live service is involved. Preferred over
#      biomaRt for exactly that reason - Ensembl's GRCh37 BioMart is
#      frequently unavailable (it was down when this script was written), and
#      biomaRt fails with it.
#        if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#        BiocManager::install(c("TxDb.Hsapiens.UCSC.hg19.knownGene", "org.Hs.eg.db", "GenomicFeatures"))
#   3. biomaRt against Ensembl GRCh37, as a last resort.
#
# All three take the LONGEST CDS per gene symbol. The note used canonical
# transcripts, so obs/exp will differ slightly from it under 2 and 3.
get_lengths <- function() {
  cache <- file.path(OUT_DIR_INTRO, "coding_lengths.csv")
  if (nzchar(DUB_LENGTH_CSV) && file.exists(DUB_LENGTH_CSV)) {
    message("Coding lengths: using the supplied table ", DUB_LENGTH_CSV)
    return(read_csv(DUB_LENGTH_CSV, show_col_types = FALSE))
  }
  if (file.exists(cache)) {
    message("Coding lengths: using cached coding_lengths.csv - delete it to rebuild.")
    return(read_csv(cache, show_col_types = FALSE))
  }

  have_txdb <- requireNamespace("TxDb.Hsapiens.UCSC.hg19.knownGene", quietly = TRUE) &&
               requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
               requireNamespace("GenomicFeatures", quietly = TRUE) &&
               requireNamespace("AnnotationDbi", quietly = TRUE)

  out <- NULL
  if (have_txdb) {
    message("Coding lengths: computing from TxDb.Hsapiens.UCSC.hg19.knownGene (GRCh37) ...")
    out <- tryCatch({
      txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene::TxDb.Hsapiens.UCSC.hg19.knownGene
      tl <- GenomicFeatures::transcriptLengths(txdb, with.cds_len = TRUE)
      tl <- tl[!is.na(tl$cds_len) & tl$cds_len > 0 & !is.na(tl$gene_id), ]
      sym <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                                   keys = unique(as.character(tl$gene_id)),
                                   keytype = "ENTREZID", column = "SYMBOL")
      tibble(gene_id = as.character(tl$gene_id), cds_len = as.numeric(tl$cds_len)) %>%
        mutate(hugoGeneSymbol = unname(sym[gene_id])) %>%
        filter(!is.na(hugoGeneSymbol), nzchar(hugoGeneSymbol)) %>%
        group_by(hugoGeneSymbol) %>%
        summarise(cds_length = max(cds_len), .groups = "drop")
    }, error = function(e) {
      message("  TxDb route failed: ", conditionMessage(e)); NULL
    })
  }

  if (is.null(out) && requireNamespace("biomaRt", quietly = TRUE)) {
    message("Coding lengths: querying Ensembl GRCh37 via biomaRt (slow, often unavailable) ...")
    out <- tryCatch({
      mart <- biomaRt::useEnsembl(biomart = "genes",
                                  dataset = "hsapiens_gene_ensembl", GRCh = 37)
      bm <- biomaRt::getBM(
        attributes = c("hgnc_symbol", "cds_length", "transcript_biotype"),
        filters = "transcript_biotype", values = "protein_coding", mart = mart)
      bm %>%
        filter(!is.na(cds_length), nzchar(hgnc_symbol)) %>%
        group_by(hugoGeneSymbol = hgnc_symbol) %>%
        summarise(cds_length = max(cds_length), .groups = "drop")
    }, error = function(e) {
      message("  biomaRt route failed: ", conditionMessage(e)); NULL
    })
  }

  if (is.null(out)) {
    message("\n*** No coding lengths available - panels C and D will be SKIPPED. ***\n",
            "    To build them, either set DUB_LENGTH_CSV to the original length table, or:\n",
            "      if (!requireNamespace(\"BiocManager\", quietly = TRUE)) install.packages(\"BiocManager\")\n",
            "      BiocManager::install(c(\"TxDb.Hsapiens.UCSC.hg19.knownGene\", \"org.Hs.eg.db\", \"GenomicFeatures\"))\n")
    return(NULL)
  }
  write_csv(out, cache)
  out
}

lengths_tbl  <- get_lengths()
has_lengths  <- !is.null(lengths_tbl) && nrow(lengths_tbl) > 0
if (has_lengths) message("Coding length available for ", nrow(lengths_tbl), " gene symbols.")

# =============================================================================
# 4. Per-gene table
# -----------------------------------------------------------------------------
# Background = every protein-coding gene with a coding length. A gene absent
# from a cBioPortal export is not missing data, it simply has no reported
# event, so it is counted as zero.
#
# The combined metric is % mutated + % amplified. It is an UPPER BOUND: the
# study-view tables give no per-sample overlap, so a tumor that is both
# mutated and amplified for a gene is counted twice. Say so in the legend.
# =============================================================================

build_table <- function(raw, onc_set, cohort) {
  n_mut_prof <- stats::median(raw$mut_profiled, na.rm = TRUE)
  n_amp_prof <- stats::median(raw$amp_profiled, na.rm = TRUE)

  # The gene universe is every symbol cBioPortal reports for this cohort,
  # NOT the coding-length table - so panels A and B do not depend on having
  # lengths at all. With 10,443 (pan-cancer) and 1,290 (SCC) tumors almost
  # every protein-coding gene carries at least one event, so this is the same
  # background the project note describes.
  # With lengths available this is an INNER join, which restricts the
  # background to protein-coding genes (the note's 18,797). Without them the
  # universe is every symbol cBioPortal reports, which is larger (~23,000)
  # because it includes non-coding and deprecated symbols - the background
  # median shifts down slightly as a result. Install the coding-length
  # packages to get the protein-coding background back.
  universe <- tibble(hugoGeneSymbol = sort(unique(raw$hugoGeneSymbol)))
  if (has_lengths) universe <- inner_join(universe, lengths_tbl, by = "hugoGeneSymbol")
  else             universe <- mutate(universe, cds_length = NA_real_)

  tbl <- universe %>%
    left_join(raw, by = "hugoGeneSymbol") %>%
    mutate(
      mut_altered  = coalesce(mut_altered, 0L),
      mut_events   = coalesce(mut_events, 0L),
      amp_altered  = coalesce(amp_altered, 0L),
      mut_profiled = coalesce(mut_profiled, n_mut_prof),
      amp_profiled = coalesce(amp_profiled, n_amp_prof),
      pct_mut = mut_altered / mut_profiled * 100,
      pct_amp = amp_altered / amp_profiled * 100,
      pct_mut_or_amp = pct_mut + pct_amp
    )

  # Expected mutation events under a null in which events fall in proportion
  # to coding length: E_i = (total events) x L_i / sum(L).
  if (has_lengths) {
    keep       <- !is.na(tbl$cds_length)
    tot_events <- sum(tbl$mut_events[keep])
    tot_len    <- sum(as.numeric(tbl$cds_length[keep]))
    tbl <- tbl %>%
      mutate(expected = tot_events * as.numeric(cds_length) / tot_len,
             obs_exp  = mut_events / expected)
  } else {
    tbl <- tbl %>% mutate(expected = NA_real_, obs_exp = NA_real_)
  }

  tbl %>%
    mutate(
      cohort = cohort,
      group = case_when(
        hugoGeneSymbol %in% dubs    ~ "DUBs",
        hugoGeneSymbol %in% onc_set ~ "Oncogenes",
        TRUE                        ~ "All genes"
      ),
      # a gene can be both an oncogene and a DUB in principle; none is here
      group = factor(group, levels = c("All genes", "Oncogenes", "DUBs"))
    )
}

tab_pan <- build_table(raw_pan, onc_pan, "Pan-cancer")
tab_scc <- build_table(raw_scc, onc_scc, "Squamous cell carcinoma")
tab_all <- bind_rows(tab_pan, tab_scc)
write_csv(tab_all, file.path(OUT_DIR_INTRO, "per_gene_alteration_table.csv"))

# "All genes" is the genome-wide background and deliberately INCLUDES the
# oncogenes and DUBs - it is the background every gene is drawn from, not a
# third disjoint group. 54 and 100 genes out of ~19,000 cannot move it.

# =============================================================================
# 5. Statistics - all two-sided
# =============================================================================

mw <- function(tbl, value_col, g1, g2) {
  x <- tbl[[value_col]][tbl$group == g1]
  y <- tbl[[value_col]][tbl$group == g2]
  tt <- suppressWarnings(stats::wilcox.test(x, y, alternative = "two.sided", exact = FALSE))
  tibble(cohort = tbl$cohort[1], metric = value_col,
         group1 = g1, n1 = length(x), median1 = stats::median(x, na.rm = TRUE),
         group2 = g2, n2 = length(y), median2 = stats::median(y, na.rm = TRUE),
         p_two_sided = tt$p.value)
}

stats_tbl <- bind_rows(
  mw(tab_pan, "pct_mut_or_amp", "DUBs", "Oncogenes"),
  mw(tab_pan, "pct_mut_or_amp", "DUBs", "All genes"),
  mw(tab_scc, "pct_mut_or_amp", "DUBs", "Oncogenes"),
  mw(tab_scc, "pct_mut_or_amp", "DUBs", "All genes"),
  if (has_lengths) mw(tab_pan, "obs_exp", "DUBs", "Oncogenes"),
  if (has_lengths) mw(tab_pan, "obs_exp", "DUBs", "All genes"),
  if (has_lengths) mw(tab_scc, "obs_exp", "DUBs", "Oncogenes"),
  if (has_lengths) mw(tab_scc, "obs_exp", "DUBs", "All genes")
)
write_csv(stats_tbl, file.path(OUT_DIR_INTRO, "mannwhitney_two_sided.csv"))
print(as.data.frame(stats_tbl))

get_p <- function(cohort, metric, g2) {
  v <- stats_tbl$p_two_sided[stats_tbl$cohort == cohort &
                             stats_tbl$metric == metric &
                             stats_tbl$group2 == g2]
  if (length(v) != 1) NA_real_ else v
}

# plotmath label, e.g. italic(P)==1.1%*%10^-4
p_label <- function(p) {
  if (is.na(p)) return("italic(P)==NA")
  if (p < 1e-300) return("italic(P)<10^-300")
  e <- floor(log10(p)); m <- p / 10^e
  if (e >= -2) return(sprintf("italic(P)==%s", formatC(p, format = "g", digits = 2)))
  sprintf("italic(P)==%.1f%%*%%10^%d", m, e)
}

# =============================================================================
# 6. Panels
# =============================================================================

# Zeros cannot be drawn on a log axis. They are floored at half of one tumor,
# which is below everything observable and leaves the Mann-Whitney ranks
# unchanged (the test is rank-based and all zeros are already tied).
floor_zero <- function(x, n_cases, is_percent) {
  f <- if (is_percent) 0.5 / n_cases * 100 else {
    pos <- x[is.finite(x) & x > 0]
    if (length(pos)) min(pos) / 2 else 1e-6
  }
  pmax(x, f)
}

# x positions are given as numbers, not group names: a discrete scale takes
# both, but mixing them across annotate() calls is a common source of
# silently dropped annotations.
GX <- c("All genes" = 1, "Oncogenes" = 2, "DUBs" = 3)

# ggplot's default log labeller switches between "1e+00" and "1.0" depending
# on the range, so two panels side by side end up with different notation.
# These are plain decade labels, identical in every panel.
log_breaks_dec <- function(lo, hi) {
  e <- seq(floor(log10(lo)), ceiling(log10(hi)))
  10^e
}
log_labels_plain <- function(x) {
  ifelse(is.na(x), "", formatC(as.numeric(x), format = "fg", digits = 8, drop0trailing = TRUE))
}

# common_rng = c(bottom, top) of the DATA across every panel that shares an
# axis, so the two cohorts are drawn on exactly the same scale.
violin_panel <- function(tbl, value_col, title, subtitle, ylab, p_value,
                         bracket_groups = c("Oncogenes", "DUBs"),
                         second_p = NA, second_groups = NULL,
                         common_rng = NULL) {
  n_cases <- stats::median(tbl$mut_profiled, na.rm = TRUE)
  is_percent <- grepl("^pct_", value_col)
  d <- tbl %>%
    mutate(value = floor_zero(.data[[value_col]], n_cases, is_percent)) %>%
    filter(is.finite(value), value > 0)

  # group sizes come from the full table, so a group cannot lose its label
  counts <- tbl %>% count(group, .drop = FALSE) %>%
    mutate(lab = paste0(group, "\nn = ", formatC(n, big.mark = ",", format = "d")))
  lab_vec <- setNames(counts$lab, as.character(counts$group))

  rng <- if (is.null(common_rng)) range(d$value, na.rm = TRUE) else common_rng
  bottom <- rng[1]; top <- rng[2]
  y1  <- top * 2.2
  y2  <- top * 7.0
  y_hi <- if (!is.na(second_p) && !is.null(second_groups)) y2 * 2.0 else y1 * 2.0

  p <- ggplot(d, aes(x = group, y = value)) +
    geom_violin(aes(fill = group, colour = group), width = 0.85,
                linewidth = 0.4, trim = TRUE, scale = "width") +
    # individual DUBs are shown; 19,000 background genes are not
    geom_jitter(data = dplyr::filter(d, group == "DUBs"),
                width = 0.17, height = 0, size = 0.9, alpha = 0.55,
                colour = "#4A63A8") +
    stat_summary(fun = median, geom = "crossbar", width = 0.42,
                 linewidth = 0.5, colour = "black", fatten = 0) +
    stat_summary(fun = median, geom = "point", shape = 3, size = 3,
                 stroke = 1.1, colour = "black") +
    annotate("segment", x = GX[[bracket_groups[1]]], xend = GX[[bracket_groups[2]]],
             y = y1, yend = y1, linewidth = 0.4) +
    annotate("text", x = mean(c(GX[[bracket_groups[1]]], GX[[bracket_groups[2]]])),
             y = y1 * 1.25, label = p_label(p_value), parse = TRUE, size = 3.4) +
    scale_fill_manual(values = c("All genes" = COL_ALL, "Oncogenes" = COL_ONC,
                                 "DUBs" = COL_DUB), guide = "none") +
    scale_colour_manual(values = c("All genes" = "#8C8C8C", "Oncogenes" = "#9E5C5C",
                                   "DUBs" = "#4A63A8"), guide = "none") +
    scale_x_discrete(labels = lab_vec) +
    scale_y_log10(breaks = log_breaks_dec(bottom, y_hi), labels = log_labels_plain) +
    coord_cartesian(ylim = c(bottom / 1.6, y_hi)) +
    labs(title = title, subtitle = subtitle, x = NULL, y = ylab) +
    theme_nature(12) +
    theme(plot.title = element_text(hjust = 0.5, face = "plain"),
          plot.subtitle = element_text(hjust = 0.5, colour = "grey35", size = 9))

  if (!is.na(second_p) && !is.null(second_groups)) {
    p <- p +
      annotate("segment", x = GX[[second_groups[1]]], xend = GX[[second_groups[2]]],
               y = y2, yend = y2, linewidth = 0.4) +
      annotate("text", x = mean(c(GX[[second_groups[1]]], GX[[second_groups[2]]])),
               y = y2 * 1.25, label = p_label(second_p), parse = TRUE, size = 3.4)
  }
  p
}

n_pan <- formatC(stats::median(raw_pan$mut_profiled, na.rm = TRUE), big.mark = ",", format = "d")
n_scc <- formatC(stats::median(raw_scc$mut_profiled, na.rm = TRUE), big.mark = ",", format = "d")

# One shared y range for the two cohorts, so the panels can be compared by eye.
shared_rng <- function(value_col, is_percent) {
  v <- c(floor_zero(tab_pan[[value_col]], stats::median(tab_pan$mut_profiled, na.rm = TRUE), is_percent),
         floor_zero(tab_scc[[value_col]], stats::median(tab_scc$mut_profiled, na.rm = TRUE), is_percent))
  v <- v[is.finite(v) & v > 0]
  range(v)
}
rng_pct <- shared_rng("pct_mut_or_amp", TRUE)

pA <- violin_panel(tab_pan, "pct_mut_or_amp", "Pan-cancer",
                   paste0("(n = ", n_pan, " tumors)"),
                   "Tumors with mutation\nor amplification (%)",
                   get_p("Pan-cancer", "pct_mut_or_amp", "Oncogenes"),
                   common_rng = rng_pct)
pB <- violin_panel(tab_scc, "pct_mut_or_amp", "Squamous cell carcinoma",
                   paste0("(n = ", n_scc, " tumors)"),
                   NULL,
                   get_p("Squamous cell carcinoma", "pct_mut_or_amp", "Oncogenes"),
                   common_rng = rng_pct)

# Panel C carries BOTH brackets. In the raw metric the DUB-versus-background
# comparison is confounded by gene length (DUBs, especially the large USPs,
# are long), which is exactly what this normalisation removes - so here the
# comparison with all genes is worth showing, and there it is not.
fig_AB <- pA | pB
ggsave(file.path(OUT_DIR_INTRO, "fig_dub_burden_AB_raw.pdf"), fig_AB,
       device = grDevices::cairo_pdf, width = 180, height = 95, units = "mm")

if (has_lengths) {
  rng_oe <- shared_rng("obs_exp", FALSE)
  pC1 <- violin_panel(tab_pan, "obs_exp", "Pan-cancer", "length-normalised",
                      "Mutations observed / expected",
                      get_p("Pan-cancer", "obs_exp", "Oncogenes"),
                      second_p = get_p("Pan-cancer", "obs_exp", "All genes"),
                      second_groups = c("All genes", "DUBs"),
                      common_rng = rng_oe)
  pC2 <- violin_panel(tab_scc, "obs_exp", "Squamous cell carcinoma", "length-normalised",
                      NULL,
                      get_p("Squamous cell carcinoma", "obs_exp", "Oncogenes"),
                      second_p = get_p("Squamous cell carcinoma", "obs_exp", "All genes"),
                      second_groups = c("All genes", "DUBs"),
                      common_rng = rng_oe)
  fig_C   <- pC1 | pC2
  fig_all <- (pA | pB) / (pC1 | pC2) + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 14))
  ggsave(file.path(OUT_DIR_INTRO, "fig_dub_burden_C_length_normalised.pdf"), fig_C,
         device = grDevices::cairo_pdf, width = 180, height = 95, units = "mm")
  ggsave(file.path(OUT_DIR_INTRO, "fig_dub_burden_full.pdf"), fig_all,
         device = grDevices::cairo_pdf, width = 180, height = 185, units = "mm")
} else {
  message("Panels C/D skipped (no coding lengths) - only fig_dub_burden_AB_raw.pdf written.")
}

# Median summary for the legend / thesis text
summary_tbl <- tab_all %>%
  group_by(cohort, group) %>%
  summarise(n_genes = n(),
            median_pct_mut_or_amp = stats::median(pct_mut_or_amp, na.rm = TRUE),
            q25 = stats::quantile(pct_mut_or_amp, .25, na.rm = TRUE),
            q75 = stats::quantile(pct_mut_or_amp, .75, na.rm = TRUE),
            median_obs_exp = if (has_lengths) stats::median(obs_exp, na.rm = TRUE) else NA_real_,
            pct_genes_over_5 = mean(pct_mut_or_amp >= 5, na.rm = TRUE) * 100,
            .groups = "drop")
write_csv(summary_tbl, file.path(OUT_DIR_INTRO, "group_medians.csv"))
print(as.data.frame(summary_tbl))

message("DONE - figure_dub_alteration_burden.R complete. Output in ", OUT_DIR_INTRO, ".")

# =============================================================================
# REPRODUCIBILITY: package versions and session info
# =============================================================================
.session_info_dir <- file.path(OUT_DIR_INTRO, "session_info")
dir.create(.session_info_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  file.path(.session_info_dir, "sessionInfo_figure_dub_alteration_burden.txt")
)
message("Session info (R + package versions) written to ",
        file.path(.session_info_dir, "sessionInfo_figure_dub_alteration_burden.txt"))
