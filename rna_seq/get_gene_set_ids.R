# =============================================================================
# get_gene_set_ids.R
# Retrieves every database gene set used in the RNA-seq (Fig. 3-27) and mass
# spec (chapter 3 proteomics) analyses via msigdbr, with all identifiers:
#   MSigDB systematic name (Mxxxxx), GO ID / Reactome ID / KEGG ID (exact
#   source), collection, brief description, PubMed ID of the source paper,
#   gene count, MSigDB URL.
# Output (in OUT_DIR):
#   gene_set_identifiers_RNAseq.csv
#   gene_set_identifiers_massspec.csv
#   gene_set_identifiers_GO_terms.csv  GO ID, official GO term, ontology, definition (needs GO.db)
#   gene_set_identifiers_missing.csv   sets that were NOT found in this release
#   gene_set_identifiers_msigdbr_info.txt   msigdbr version + date
# =============================================================================
suppressPackageStartupMessages({ library(msigdbr); library(dplyr); library(tidyr) })

OUT_DIR <- "."          # results are written to the working directory

# ---- 1. gene sets used ------------------------------------------------------
rna_sets <- c(
  paste0("HALLMARK_", c("MYC_TARGETS_V1","MYC_TARGETS_V2","E2F_TARGETS","G2M_CHECKPOINT",
    "MITOTIC_SPINDLE","P53_PATHWAY","APOPTOSIS","DNA_REPAIR","INTERFERON_ALPHA_RESPONSE",
    "INTERFERON_GAMMA_RESPONSE","TNFA_SIGNALING_VIA_NFKB","INFLAMMATORY_RESPONSE",
    "CHOLESTEROL_HOMEOSTASIS","OXIDATIVE_PHOSPHORYLATION")),
  paste0("GOBP_", c("RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS","RRNA_METABOLIC_PROCESS","DNA_REPLICATION",
    "CELL_CYCLE_G1_S_PHASE_TRANSITION","SISTER_CHROMATID_SEGREGATION","MITOTIC_NUCLEAR_DIVISION",
    "DOUBLE_STRAND_BREAK_REPAIR","NEGATIVE_REGULATION_OF_FERROPTOSIS","MACROAUTOPHAGY",
    "REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS","TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY",
    "DEFENSE_RESPONSE_TO_VIRUS","REGULATION_OF_RESPONSE_TO_CYTOKINE_STIMULUS",
    "STEROL_BIOSYNTHETIC_PROCESS","STEROID_METABOLIC_PROCESS","FATTY_ACID_METABOLIC_PROCESS",
    "RIBOSOME_BIOGENESIS","RESPONSE_TO_TYPE_I_INTERFERON","MITOTIC_CELL_CYCLE")),
  "RIEGE_DELTANP63_DIRECT_TARGETS_UP"
)

adh_structural <- c("GOBP_ADHERENS_JUNCTION_ASSEMBLY","GOBP_ADHERENS_JUNCTION_ORGANIZATION",
  "GOBP_BICELLULAR_TIGHT_JUNCTION_ASSEMBLY","GOBP_CALCIUM_DEPENDENT_CELL_CELL_ADHESION",
  "GOBP_CELL_CELL_ADHESION_MEDIATED_BY_CADHERIN","GOBP_CELL_CELL_ADHESION_MEDIATED_BY_INTEGRIN",
  "GOBP_CELL_CELL_JUNCTION_ASSEMBLY","GOBP_CELL_CELL_JUNCTION_MAINTENANCE",
  "GOBP_CELL_CELL_JUNCTION_ORGANIZATION","GOBP_CELL_JUNCTION_ASSEMBLY","GOBP_CELL_JUNCTION_DISASSEMBLY",
  "GOBP_CELL_JUNCTION_MAINTENANCE","GOBP_CELL_SUBSTRATE_ADHESION","GOBP_DESMOSOME_ORGANIZATION",
  "GOBP_EPITHELIAL_CELL_CELL_ADHESION","GOBP_HETEROPHILIC_CELL_CELL_ADHESION",
  "GOBP_HETEROTYPIC_CELL_CELL_ADHESION","GOBP_HOMOPHILIC_CELL_CELL_ADHESION",
  "GOBP_HOMOTYPIC_CELL_CELL_ADHESION","GOBP_NEGATIVE_REGULATION_OF_CELL_JUNCTION_ASSEMBLY",
  "GOBP_NEGATIVE_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_NEGATIVE_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_NEGATIVE_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_POSITIVE_REGULATION_OF_CELL_JUNCTION_ASSEMBLY","GOBP_POSITIVE_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_PROTEIN_LOCALIZATION_TO_CELL_CELL_JUNCTION","GOBP_PROTEIN_LOCALIZATION_TO_CELL_JUNCTION",
  "GOBP_REGULATION_OF_BICELLULAR_TIGHT_JUNCTION_ASSEMBLY",
  "GOBP_REGULATION_OF_CELL_CELL_ADHESION_MEDIATED_BY_CADHERIN",
  "GOBP_REGULATION_OF_CELL_CELL_ADHESION_MEDIATED_BY_INTEGRIN",
  "GOBP_REGULATION_OF_CELL_JUNCTION_ASSEMBLY","GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
  "GOBP_REGULATION_OF_HETEROTYPIC_CELL_CELL_ADHESION","GOBP_REGULATION_OF_HOMOTYPIC_CELL_CELL_ADHESION",
  "GOBP_REGULATION_OF_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING",
  "GOBP_SUBSTRATE_ADHESION_DEPENDENT_CELL_SPREADING","GOBP_TIGHT_JUNCTION_ORGANIZATION",
  "GOCC_ADHERENS_JUNCTION","GOCC_CATENIN_COMPLEX","GOCC_CELL_CELL_JUNCTION","GOCC_DESMOSOME",
  "GOCC_TIGHT_JUNCTION","HALLMARK_APICAL_JUNCTION")

ms_sets <- unique(c(
  paste0("HALLMARK_", c("E2F_TARGETS","G2M_CHECKPOINT","UNFOLDED_PROTEIN_RESPONSE","PROTEIN_SECRETION",
    "MYC_TARGETS_V1","MYC_TARGETS_V2","WNT_BETA_CATENIN_SIGNALING","KRAS_SIGNALING_DN",
    "EPITHELIAL_MESENCHYMAL_TRANSITION","APICAL_JUNCTION","ANGIOGENESIS","TNFA_SIGNALING_VIA_NFKB",
    "INFLAMMATORY_RESPONSE","IL6_JAK_STAT3_SIGNALING","COMPLEMENT","ALLOGRAFT_REJECTION",
    "INTERFERON_ALPHA_RESPONSE","INTERFERON_GAMMA_RESPONSE")),
  "KEGG_BASE_EXCISION_REPAIR","KEGG_NUCLEOTIDE_EXCISION_REPAIR","KEGG_MISMATCH_REPAIR",
  "KEGG_HOMOLOGOUS_RECOMBINATION","KEGG_NON_HOMOLOGOUS_END_JOINING","KEGG_FANCONI_ANEMIA_PATHWAY",
  "KEGG_PROTEASOME",
  "GOMF_DEUBIQUITINASE_ACTIVITY",
  "GOBP_PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS",
  "GOBP_PROTEIN_K48_LINKED_DEUBIQUITINATION",
  "GOBP_LEUKOCYTE_CELL_CELL_ADHESION",
  "GOBP_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL",
  "GOBP_NEGATIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION",
  "GOBP_POSITIVE_REGULATION_OF_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL",
  "GOBP_REGULATION_OF_LEUKOCYTE_ADHESION_TO_VASCULAR_ENDOTHELIAL_CELL",
  "REACTOME_DEUBIQUITINATION",
  adh_structural))

# ---- 2. pull from msigdbr -----------------------------------------------------
m <- msigdbr(species = "Homo sapiens")          # all human collections
cat("msigdbr", as.character(packageVersion("msigdbr")), "| columns:\n  ",
    paste(colnames(m), collapse = ", "), "\n")

# KEGG: newer MSigDB releases split KEGG into KEGG_LEGACY / KEGG_MEDICUS. If the
# classic names are missing, show what KEGG-like names exist for each DDR pathway.
pick <- function(sets) {
  want <- c("gs_id","gs_name","gs_collection","gs_subcollection","gs_collection_name",
            "gs_description","gs_pmid","gs_exact_source","gs_url","gs_geneset_size",
            # older msigdbr versions
            "gs_cat","gs_subcat")
  m %>% filter(gs_name %in% sets) %>%
    group_by(gs_name) %>% mutate(n_genes_in_msigdbr = n_distinct(gene_symbol)) %>% ungroup() %>%
    select(any_of(want), n_genes_in_msigdbr) %>% distinct() %>%
    rename(any_of(c(msigdb_systematic_name = "gs_id", exact_source_id = "gs_exact_source",
                    source_pubmed_id = "gs_pmid"))) %>%
    arrange(gs_name)
}

rna <- pick(rna_sets); ms <- pick(ms_sets)
write.csv(rna, file.path(OUT_DIR, "gene_set_identifiers_RNAseq.csv"),   row.names = FALSE)
write.csv(ms,  file.path(OUT_DIR, "gene_set_identifiers_massspec.csv"), row.names = FALSE)

# ---- 3. report what was not found ----------------------------------------------
missing <- bind_rows(
  tibble(analysis = "RNAseq",   gs_name = setdiff(rna_sets, rna$gs_name)),
  tibble(analysis = "massspec", gs_name = setdiff(ms_sets,  ms$gs_name)))
if (nrow(missing)) {
  # closest name matches in this release, to see renamed sets (e.g. KEGG_LEGACY, KEGG_MEDICUS)
  all_names <- unique(m$gs_name)
  missing$closest_in_release <- vapply(missing$gs_name, function(x) {
    key <- sub("^(HALLMARK|GOBP|GOCC|GOMF|KEGG|REACTOME)_", "", x)
    hits <- head(all_names[grepl(key, all_names, fixed = TRUE)], 5)
    paste(hits, collapse = "; ")
  }, character(1))
}
write.csv(missing, file.path(OUT_DIR, "gene_set_identifiers_missing.csv"), row.names = FALSE)

writeLines(c(paste("msigdbr version:", as.character(packageVersion("msigdbr"))),
             paste("run date:", Sys.Date()),
             paste("RNA-seq sets requested / found:", length(rna_sets), "/", nrow(rna)),
             paste("mass spec sets requested / found:", length(ms_sets), "/", nrow(ms))),
           file.path(OUT_DIR, "gene_set_identifiers_msigdbr_info.txt"))

# ---- 4. GO terms: GO ID -> official term name, ontology and definition -------------
# Uses GO.db (Bioconductor). Install once: BiocManager::install("GO.db")
# Also adds every GO:BP term from the RNA-seq "consistent, collapsed" list (176 terms)
# if that csv is found (set RNA_GO_CSV to your deseq2 output folder).
RNA_GO_CSV <- "fgsea_db_gobp_consistent_collapsed_pooled.csv"   # edit path if needed

go_ids_from <- function(df) {
  id <- df$exact_source_id
  if (is.null(id)) id <- rep(NA_character_, nrow(df))
  ifelse(grepl("^GO:[0-9]{7}$", id), id, NA_character_)
}
go_tab <- bind_rows(
  mutate(rna, analysis = "RNAseq",   go_id = go_ids_from(rna)),
  mutate(ms,  analysis = "massspec", go_id = go_ids_from(ms))) %>%
  filter(grepl("^GO(BP|CC|MF)_", gs_name)) %>%
  select(analysis, gs_name, go_id, msigdb_systematic_name = any_of("msigdb_systematic_name"))

if (file.exists(RNA_GO_CSV)) {
  extra <- read.csv(RNA_GO_CSV)$pathway
  extra_tab <- m %>% filter(gs_name %in% extra) %>%
    distinct(gs_name, gs_id, gs_exact_source) %>%
    transmute(analysis = "RNAseq_collapsed_GOBP", gs_name,
              go_id = gs_exact_source, msigdb_systematic_name = gs_id)
  go_tab <- bind_rows(go_tab, extra_tab)
}

if (requireNamespace("GO.db", quietly = TRUE)) {
  suppressPackageStartupMessages(library(GO.db))
  ann <- AnnotationDbi::select(GO.db, keys = unique(na.omit(go_tab$go_id)),
                               columns = c("TERM","ONTOLOGY","DEFINITION"), keytype = "GOID")
  go_tab <- left_join(go_tab, ann, by = c("go_id" = "GOID"))
} else {
  message("GO.db not installed: GO term names/definitions skipped. ",
          "Run BiocManager::install('GO.db') and re-run.")
}
write.csv(go_tab, file.path(OUT_DIR, "gene_set_identifiers_GO_terms.csv"), row.names = FALSE)
cat("GO terms written:", sum(!is.na(go_tab$go_id)), "with a GO ID\n")

cat("\nRNA-seq:  ", nrow(rna), "of", length(rna_sets), "sets found\n")
cat("Mass spec:", nrow(ms),  "of", length(ms_sets),  "sets found\n")
if (nrow(missing)) { cat("\nNot found in this release:\n"); print(as.data.frame(missing)) }
cat("\nFiles written to the working directory\n")

# ---- reproducibility: package versions and session information ------------------
PKGS <- c("msigdbr", "dplyr", "tidyr", "GO.db")
PKG_VERSIONS <- data.frame(package = c("R", PKGS),
                           version = c(as.character(getRversion()),
                                       vapply(PKGS, function(p) if (requireNamespace(p, quietly = TRUE))
                                                as.character(packageVersion(p)) else NA_character_, character(1))),
                           row.names = NULL)
print(PKG_VERSIONS)
write.csv(PKG_VERSIONS, file.path(OUT_DIR, "gene_set_identifiers_package_versions.csv"), row.names = FALSE)
writeLines(c(paste("Date:", Sys.time()), "", capture.output(sessionInfo())),
           file.path(OUT_DIR, "gene_set_identifiers_sessionInfo.txt"))
