# =============================================================================
# figure_3-27_rnaseq_az1_gsea.R
# -----------------------------------------------------------------------------
# Thesis Figure 3-27: "USP28 inhibition leads to upregulated stress and
# inflammatory signaling with reduced proliferation in SCC cells on a
# transcriptional level".
#
#   A  Focused MSigDB Hallmark heatmap (14 sets, 4 blocks): NES of AZ1 vs
#      untreated, pooled over all five lines and per line
#   B  Focused GO:BP heatmap (16 terms, same 4 blocks)
#   C  fgsea enrichment plot of RIEGE_DELTANP63_DIRECT_TARGETS_UP (136 genes)
#      in the UM-SCC-01 lineage (UM, UMko, UMtg pooled)
#
#
# DATA / PATHS
# -----------------------------------------------------------------------------
# Inputs are the two Novogene count tables (gene_count.xls = biological
# replicate 1; gene_count_2.xls = biological replicate 2, two technical
# replicates per sample). Set the working directory to the folder that holds
# them. Outputs (CSV tables, the three panels as PDF, package_versions and
# sessionInfo) go to the subfolder thesis_fig_3-27.
#
# msigdbr needs the MSigDB data of the installed package version;
# the versions used are written to msigdb_versions_used.txt.
#
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(msigdbr)
  library(data.table)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

# ---- package versions (printed here, saved at the end) -------------------------
PKGS <- c("DESeq2", "fgsea", "msigdbr", "data.table", "dplyr", "tibble", "ggplot2")
PKG_VERSIONS <- data.frame(package = c("R", PKGS),
                           version = c(as.character(getRversion()),
                                       vapply(PKGS, function(p) as.character(packageVersion(p)), character(1))),
                           row.names = NULL)
print(PKG_VERSIONS)

# ---- FILES ---------------------------------------------------------------------
# Run the script with the working directory set to the folder that holds the two
# count tables (gene_count.xls, gene_count_2.xls). All results are written to the
# subfolder thesis_fig_3-27 of the working directory.
RNA_DIR     <- "."
RNA_OUT_DIR <- "thesis_fig_3-27"
dir.create(RNA_OUT_DIR, showWarnings = FALSE, recursive = TRUE)

FIG_WIDTH_MM <- 160   # full text width of the thesis page; adjust to your layout

set.seed(1)

# ---- plotting helpers ---------------------------------------------------------
theme_nature <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.title         = element_text(colour = "black"),
      axis.text          = element_text(colour = "black"),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold"),
      plot.title         = element_text(face = "bold", size = base_size + 1),
      legend.title       = element_text(face = "bold"),
      legend.background  = element_blank(),
      legend.key         = element_blank()
    )
}

save_panel <- function(p, id, height_mm) {
  ggsave(file.path(RNA_OUT_DIR, paste0(id, ".pdf")), p,
         width = FIG_WIDTH_MM, height = height_mm, units = "mm")
}

# =============================================================================
# 1. Raw counts, sample-label corrections, technical replicates
# =============================================================================
# Two sample-label swaps were identified from FANCA expression (low in CCH,
# high in CCHtg) and genome-wide clustering and are corrected before analysis.
SWAP_CCH_REP1        <- TRUE   # sequencing run 1: CCH_0 <-> CCHtg_0 and CCH_AZ <-> CCHtg_AZ
SWAP_UMTG_CCHTG_REP2 <- TRUE   # sequencing run 2: UMtg_0 <-> CCHtg_0 (both technical replicates)

rep1 <- read.delim(file.path(RNA_DIR, "gene_count.xls"),   check.names = FALSE)  # 10 samples
seq2 <- read.delim(file.path(RNA_DIR, "gene_count_2.xls"), check.names = FALSE)  # 20 columns

id2name <- setNames(rep1$gene_name, rep1$gene_id)   # Ensembl ID -> HGNC symbol

rep1_samples <- c("UM_0", "UMko_0", "UMtg_0", "CCH_0", "CCHtg_0",
                  "UM_AZ", "UMko_AZ", "UMtg_AZ", "CCH_AZ", "CCHtg_AZ")

if (SWAP_CCH_REP1) {
  tmp0 <- rep1$CCH_0; rep1$CCH_0 <- rep1$CCHtg_0; rep1$CCHtg_0 <- tmp0
  tmpA <- rep1$CCH_AZ; rep1$CCH_AZ <- rep1$CCHtg_AZ; rep1$CCHtg_AZ <- tmpA
}
if (SWAP_UMTG_CCHTG_REP2) {
  for (rep in c("rep1", "rep2")) {
    c1 <- paste0("UMtg_0_", rep); c2 <- paste0("CCHtg_0_", rep)
    tmp <- seq2[[c1]]; seq2[[c1]] <- seq2[[c2]]; seq2[[c2]] <- tmp
  }
}

# technical replicates of run 2 are summed into one column per condition
collapse_tech_reps <- function(df, conditions) {
  out <- data.frame(gene_id = df$gene_id)
  for (cond in conditions) {
    c1 <- paste0(cond, "_rep1"); c2 <- paste0(cond, "_rep2")
    stopifnot(all(c(c1, c2) %in% colnames(df)))
    out[[cond]] <- round(df[[c1]] + df[[c2]])
  }
  out
}
seq2_collapsed <- collapse_tech_reps(seq2, rep1_samples)

# the two files list the same genes in a different row order: align by gene_id
stopifnot(setequal(rep1$gene_id, seq2_collapsed$gene_id))
seq2_aligned <- seq2_collapsed[match(rep1$gene_id, seq2_collapsed$gene_id), ]
stopifnot(all(rep1$gene_id == seq2_aligned$gene_id))

counts <- cbind(
  setNames(rep1[, rep1_samples],         paste0(rep1_samples, "_bio1")),
  setNames(seq2_aligned[, rep1_samples], paste0(rep1_samples, "_bio2"))
)
rownames(counts) <- rep1$gene_id
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

# =============================================================================
# 2. Sample table
# =============================================================================
sample_names <- colnames(counts)
coldata <- data.frame(
  sample    = sample_names,
  cell_line = sub("_(0|AZ)_bio[12]$", "", sample_names),
  treatment = ifelse(grepl("_AZ_", sample_names), "AZ", "untreated"),
  row.names = sample_names
)
coldata$group     <- factor(paste(coldata$cell_line, coldata$treatment, sep = "_"))
coldata$cell_line <- factor(coldata$cell_line, levels = c("UM", "UMko", "UMtg", "CCH", "CCHtg"))
coldata$treatment <- factor(coldata$treatment, levels = c("untreated", "AZ"))

# =============================================================================
# 3. DESeq2: AZ1 vs untreated, per line and pooled
# =============================================================================
# Genes are kept if >= 10 reads were counted in >= 4 of the 20 samples.
keep <- rowSums(counts >= 10) >= 4

# (a) one factor "group" = cell line x treatment, no intercept -> per-line contrasts
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ 0 + group)
dds <- dds[keep, ]
dds <- DESeq(dds)

mod_mat <- model.matrix(design(dds), coldata)
grp_col <- function(g) colMeans(mod_mat[coldata$group == g, , drop = FALSE])

# Wald test, AZ1 vs untreated, one cell line (positive stat = higher with AZ1).
# independentFiltering = FALSE as in the original script (does not change the
# Wald statistic that is used for ranking).
az_contrast <- function(line) {
  cvec <- grp_col(paste0(line, "_AZ")) - grp_col(paste0(line, "_untreated"))
  results(dds, contrast = cvec, alpha = 0.05, independentFiltering = FALSE)
}

as_de_table <- function(res) {
  out <- as.data.frame(res) |> rownames_to_column("gene_id")
  out$gene_name <- unname(id2name[out$gene_id])
  out[order(out$padj), ]
}

lines5 <- c("UM", "UMko", "UMtg", "CCH", "CCHtg")
de_line <- lapply(setNames(lines5, lines5), function(l) as_de_table(az_contrast(l)))
for (l in lines5) write.csv(de_line[[l]], file.path(RNA_OUT_DIR, paste0("DE_", l, "_AZ_vs_0.csv")), row.names = FALSE)

# (b) pooled over all five lines: additive model, the treatment coefficient is
#     the AZ1 effect shared by all lines
dds_add <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                                  design = ~ cell_line + treatment)
dds_add <- dds_add[keep, ]
dds_add <- DESeq(dds_add)
de_pooled <- as_de_table(results(dds_add, name = "treatment_AZ_vs_untreated",
                                 alpha = 0.05, independentFiltering = FALSE))
write.csv(de_pooled, file.path(RNA_OUT_DIR, "DE_shared_AZ_effect_pooled.csv"), row.names = FALSE)

# (c) pooled over the three UM-SCC-01 lines only (used for panel C);
#     genes kept if >= 10 reads in >= 3 of the 12 samples
um_lines <- c("UM", "UMko", "UMtg")
sel      <- coldata$cell_line %in% um_lines
cd_um    <- droplevels(coldata[sel, ])
dds_um   <- DESeqDataSetFromMatrix(countData = counts[, sel], colData = cd_um,
                                   design = ~ cell_line + treatment)
dds_um   <- dds_um[rowSums(counts(dds_um) >= 10) >= 3, ]
dds_um   <- DESeq(dds_um)
de_um_pooled <- as_de_table(results(dds_um, name = "treatment_AZ_vs_untreated",
                                    alpha = 0.05, independentFiltering = FALSE))
write.csv(de_um_pooled, file.path(RNA_OUT_DIR, "DE_UMlineage_AZ_effect_pooled.csv"), row.names = FALSE)

# =============================================================================
# 4. Gene sets (MSigDB via msigdbr) and fgsea
# =============================================================================
get_msig <- function(coll, sub = NULL) {
  # msigdbr >= 10 uses collection / subcollection, older releases category / subcategory
  df <- tryCatch(
    if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = coll)
    else msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub),
    error = function(e) NULL)
  if (is.null(df)) {
    df <- if (is.null(sub)) msigdbr(species = "Homo sapiens", category = coll)
          else msigdbr(species = "Homo sapiens", category = coll, subcategory = sub)
  }
  df
}
hallmark_df <- get_msig("H")
gobp_df     <- get_msig("C5", "GO:BP")
c2cgp_df    <- get_msig("C2", "CGP")
db_sets <- list(hallmark = split(hallmark_df$gene_symbol, hallmark_df$gs_name),
                gobp     = split(gobp_df$gene_symbol,     gobp_df$gs_name))

np63_name <- "RIEGE_DELTANP63_DIRECT_TARGETS_UP"
stopifnot(np63_name %in% c2cgp_df$gs_name)
np63_set <- setNames(list(unique(c2cgp_df$gene_symbol[c2cgp_df$gs_name == np63_name])), np63_name)

# versions to quote in the methods (the MSigDB release itself: news(package = "msigdbr"))
writeLines(c(paste("R:", R.version.string),
             paste("DESeq2 version:", as.character(packageVersion("DESeq2"))),
             paste("msigdbr version:", as.character(packageVersion("msigdbr"))),
             paste("fgsea version:", as.character(packageVersion("fgsea"))),
             paste("Hallmark sets:", length(db_sets$hallmark)),
             paste("GO:BP sets:", length(db_sets$gobp)),
             paste(np63_name, "genes:", length(np63_set[[1]])),
             paste("Date:", Sys.Date())),
           file.path(RNA_OUT_DIR, "msigdb_versions_used.txt"))

# ranking: Wald statistic, positive = higher with AZ1; if a symbol occurs more
# than once, the entry with the larger |stat| is kept
db_rank <- function(res_df) {
  res_df <- res_df[!is.na(res_df$stat) & !is.na(res_df$gene_name), ]
  res_df <- res_df[order(-abs(res_df$stat)), ]
  res_df <- res_df[!duplicated(res_df$gene_name), ]
  sort(setNames(res_df$stat, res_df$gene_name), decreasing = TRUE)
}
db_ranks <- c(lapply(de_line, db_rank), list(Pooled = db_rank(de_pooled)))

# Hallmark and GO:BP: gene sets of 15-500 genes; BH adjustment within one
# collection x comparison
fg_db <- lapply(names(db_sets), function(coll) {
  set.seed(1)
  out <- do.call(rbind, lapply(names(db_ranks), function(g) {
    fg <- as.data.frame(fgsea(pathways = db_sets[[coll]], stats = db_ranks[[g]],
                              minSize = 15, maxSize = 500))
    fg$group <- g
    fg[, c("pathway", "size", "ES", "NES", "pval", "padj", "group")]
  }))
  write.csv(out, file.path(RNA_OUT_DIR, paste0("fgsea_db_", coll, "_AZ_perline_pooled.csv")), row.names = FALSE)
  out
})
names(fg_db) <- names(db_sets)

# =============================================================================
# 5. GO:BP selection rule (text: "176 non-redundant terms")
# =============================================================================
# pooled padj < 0.05 AND same NES sign in >= 4 of the 5 lines, then redundancy
# removed with fgsea::collapsePathways on the pooled ranking. The 16 terms in
# panel B (go_focus_blocks below) were picked by hand from this list.
go      <- fg_db$gobp
go_wide <- reshape(go[, c("pathway", "group", "NES")], idvar = "pathway",
                   timevar = "group", direction = "wide")
pool    <- go[go$group == "Pooled" & !is.na(go$padj) & go$padj < 0.05, ]
agree   <- vapply(seq_len(nrow(pool)), function(i) {
  v <- unlist(go_wide[go_wide$pathway == pool$pathway[i], paste0("NES.", lines5)])
  sum(sign(v) == sign(pool$NES[i]), na.rm = TRUE) >= 4
}, logical(1))
pool <- pool[agree, ]
main_pw <- tryCatch(
  collapsePathways(data.table::as.data.table(pool[order(pool$pval), ]),
                   db_sets$gobp, db_ranks$Pooled)$mainPathways,
  error = function(e) {
    message("collapsePathways failed (", conditionMessage(e), ") - using uncollapsed sets")
    pool$pathway
  })
pool <- pool[pool$pathway %in% main_pw, ]
message("GO:BP terms, pooled padj<0.05, same direction in >=4/5 lines, collapsed: ", nrow(pool))
write.csv(pool[order(pool$NES), ],
          file.path(RNA_OUT_DIR, "fgsea_db_gobp_consistent_collapsed_pooled.csv"), row.names = FALSE)

# =============================================================================
# 6. Panels A and B: focused NES heatmaps
# =============================================================================
db_line_labels <- c(UM = "UM-SCC-01", UMko = "UM-SCC-01-ko", UMtg = "UM-SCC-01-ko+tg",
                    CCH = "CCH-SCC-FA1", CCHtg = "CCH-SCC-FA1+tg", Pooled = "Pooled")

pretty_db <- function(x) {
  x <- sub("^HALLMARK_|^GOBP_", "", x)
  x <- tolower(gsub("_", " ", x))
  paste0(toupper(substring(x, 1, 1)), substring(x, 2))
}

# rows in a fixed, hypothesis-driven order (blocks, not sorted by NES);
# stars = BH-adjusted p (* < 0.05, ** < 0.01, *** < 0.001)
plot_nes_heatmap_focus <- function(fg_long, blocks, title, db_label) {
  pw <- unlist(blocks, use.names = FALSE)
  miss <- setdiff(pw, unique(fg_long$pathway))
  if (length(miss)) message("Not found / not tested (skipped): ", paste(miss, collapse = ", "))
  pw  <- intersect(pw, unique(fg_long$pathway))
  blk <- rep(names(blocks), lengths(blocks))[match(pw, unlist(blocks, use.names = FALSE))]
  d <- fg_long[fg_long$pathway %in% pw, ]
  grp_levels <- c("Pooled", "UM", "UMko", "UMtg", "CCH", "CCHtg")
  d$group <- factor(d$group, levels = grp_levels, labels = unname(db_line_labels[grp_levels]))
  d$block <- factor(blk[match(d$pathway, pw)], levels = names(blocks))
  d$label <- factor(pretty_db(d$pathway), levels = rev(pretty_db(pw)))   # first listed row on top
  d$stars <- as.character(cut(d$padj, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "")))
  lim <- max(abs(d$NES), na.rm = TRUE)
  ggplot(d, aes(x = group, y = label, fill = NES)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = stars), size = 3, vjust = 0.75) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-lim, lim), name = "NES\n(+ higher with AZ1)", na.value = "grey90") +
    labs(title = title,
         subtitle = paste0("* padj<0.05, ** <0.01, *** <0.001 (BH, fgsea; ", db_label, ")"),
         x = NULL, y = NULL) +
    theme_nature(base_size = 10) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(),
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"))
}

# ---- Panel A: 14 Hallmark sets, 4 blocks -------------------------------------
focus_blocks <- list(
  "Proliferation / MYC" = c("HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2",
                            "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
                            "HALLMARK_MITOTIC_SPINDLE"),
  "Stress / death"      = c("HALLMARK_P53_PATHWAY", "HALLMARK_APOPTOSIS", "HALLMARK_DNA_REPAIR"),
  "Interferon / inflammation" = c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                                  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE"),
  "Metabolism"          = c("HALLMARK_CHOLESTEROL_HOMEOSTASIS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
)
p_A <- plot_nes_heatmap_focus(fg_db$hallmark, focus_blocks,
                              "Focused Hallmark pathways: AZ1 vs vehicle, per cell line and pooled",
                              db_label = "MSigDB Hallmark")
save_panel(p_A, "fig3-27A_dbheat_hallmark_focus_AZ", height_mm = 120)

# ---- Panel B: 16 GO:BP terms, same 4 blocks ------------------------------------
# hand-picked from the consistent + collapsed list (section 5) so that each term
# belongs to the Hallmark block it is placed under
go_focus_blocks <- list(
  "Proliferation / growth" = c("GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS", "GOBP_RRNA_METABOLIC_PROCESS",
                               "GOBP_DNA_REPLICATION", "GOBP_CELL_CYCLE_G1_S_PHASE_TRANSITION",
                               "GOBP_SISTER_CHROMATID_SEGREGATION", "GOBP_MITOTIC_NUCLEAR_DIVISION"),
  "Stress / death"         = c("GOBP_DOUBLE_STRAND_BREAK_REPAIR", "GOBP_NEGATIVE_REGULATION_OF_FERROPTOSIS",
                               "GOBP_MACROAUTOPHAGY", "GOBP_REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS"),
  "Interferon / inflammation" = c("GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY", "GOBP_DEFENSE_RESPONSE_TO_VIRUS",
                                  "GOBP_REGULATION_OF_RESPONSE_TO_CYTOKINE_STIMULUS"),
  "Metabolism"             = c("GOBP_STEROL_BIOSYNTHETIC_PROCESS", "GOBP_STEROID_METABOLIC_PROCESS",
                               "GOBP_FATTY_ACID_METABOLIC_PROCESS")
)
p_B <- plot_nes_heatmap_focus(fg_db$gobp, go_focus_blocks,
                              "Focused GO:BP terms (same blocks as Hallmark): AZ1 vs vehicle",
                              db_label = "GO:BP")
save_panel(p_B, "fig3-27B_dbheat_GOBP_focus_AZ", height_mm = 150)

# =============================================================================
# 7. Panel C: DeltaNp63 target set, UM-SCC-01 lines only
# =============================================================================
# CCH-SCC-FA1 is not analysed here because the cells do not express DeltaNp63
# (thesis text: "not shown"). One gene set is tested per comparison, therefore
# padj equals the nominal p-value and is reported as p.
um_ranks <- c(lapply(de_line[um_lines], db_rank), list("UM-lineage pooled" = db_rank(de_um_pooled)))

set.seed(1)
np63_fg <- do.call(rbind, lapply(names(um_ranks), function(g) {
  fg <- as.data.frame(fgsea(pathways = np63_set, stats = um_ranks[[g]],
                            minSize = 5, maxSize = 1000, eps = 0))
  fg$group <- g
  fg[, c("pathway", "size", "ES", "NES", "pval", "padj", "group")]
}))
write.csv(np63_fg, file.path(RNA_OUT_DIR, "fgsea_DeltaNp63_targets_UM_lines.csv"), row.names = FALSE)
print(np63_fg)

# Ranking runs from most increased (left) to most decreased (right) with AZ1.
r  <- np63_fg[np63_fg$group == "UM-lineage pooled", ]
p_C <- plotEnrichment(np63_set[[1]], um_ranks[["UM-lineage pooled"]]) +
  annotate("text", x = -Inf, y = -Inf, label = "\u2190 increased with AZ1",
           hjust = -0.05, vjust = -0.8, size = 3) +
  annotate("text", x = Inf, y = -Inf, label = "decreased with AZ1 \u2192",
           hjust = 1.05, vjust = -0.8, size = 3) +
  labs(title = paste0(gsub("_", " ", np63_name), " - UM-lineage pooled, AZ1 vs vehicle"),
       subtitle = sprintf("NES = %.2f, p = %s (%d genes in set)", r$NES,
                          formatC(r$pval, format = "g", digits = 2), r$size),
       x = "Rank in AZ1-vs-vehicle Wald statistic", y = "Enrichment score (ES)") +
  theme_nature(base_size = 10)
save_panel(p_C, "fig3-27C_np63_enrich_UM_lineage_pooled", height_mm = 84)

# the three UM lines separately (same plot, not shown in the thesis figure)
for (g in um_lines) {
  rg <- np63_fg[np63_fg$group == g, ]
  pg <- plotEnrichment(np63_set[[1]], um_ranks[[g]]) +
    labs(title = paste0(gsub("_", " ", np63_name), " - ", g, ", AZ1 vs vehicle"),
         subtitle = sprintf("NES = %.2f, p = %s (%d genes in set)", rg$NES,
                            formatC(rg$pval, format = "g", digits = 2), rg$size),
         x = "Rank in AZ1-vs-vehicle Wald statistic", y = "Enrichment score (ES)") +
    theme_nature(base_size = 10)
  save_panel(pg, paste0("np63_enrich_", g), height_mm = 84)
}

# ---- reproducibility: package versions and full session information -----------
write.csv(PKG_VERSIONS, file.path(RNA_OUT_DIR, "package_versions_fig3-27.csv"), row.names = FALSE)
writeLines(c(paste("Date:", Sys.time()), paste("Seed: set.seed(1)"), "",
             capture.output(sessionInfo())),
           file.path(RNA_OUT_DIR, "sessionInfo_fig3-27.txt"))
print(sessionInfo())
cat("\nDone. Tables and panels are in the folder", RNA_OUT_DIR, "\n")
