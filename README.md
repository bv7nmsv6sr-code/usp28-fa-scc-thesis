# Thesis analysis code — USP28 in FA-SCC and sporadic SCC

R code behind the figures in Viola Lalomia's PhD thesis. One folder per analysis. Each figure script reproduces exactly the figure the thesis shows, and nothing else.

**No patient data is included.** The raw inputs are not part of this repository. They were transferred on completion of this work and are held by the groups of R. Kalb and M. Diefenbacher, from whom they are available on request. No machine path is hardcoded here; three environment variables set the locations, each with a `here()`-relative fallback:

| Variable | Fallback | Holds |
|---|---|---|
| `USP28_RAW_DATA_DIR` | `data_raw/` | raw instrument and export files |
| `USP28_PROJECT_DATA_DIR` | `data/` | cohort tables, annotations, gene lists |
| `USP28_OUT_DIR` | `analysis_output/` | everything the scripts write |

## Folders

| Folder | Figures | What it does | Input |
|---|---|---|---|
| `mass_spec` | 3-15 to 3-19, 3-22 | FFPE proteome. limma on a paired cohort × tissue design, GSVA on Hallmark sets, preranked fgsea | DIA-NN/FragPipe report, cohort table |
| `rna_seq` | 3-27 | AZ1 versus untreated. DESeq2 Wald test, fgsea on Hallmark, GO:BP and the ΔNp63 target set | Novogene count tables |
| `IHC` | 3-25 | USP28 and ΔNp63 positive nuclear fraction. Linear mixed model over paired patients (lme4, lmerTest), cohort × tissue interaction | QuPath cell-detection export |
| `IF` | 3-5C | Basal γH2AX intensity per nucleus. Replicate means as the unit of analysis, genotype contrasts by emmeans | Operetta / Harmony per-cell export |
| `introduction` | 1-8 | Alteration burden of deubiquitinases against oncogenes. Two-sided Mann-Whitney on per-gene alteration frequencies | cBioPortal pan-cancer and SCC exports |

## Running it

**Mass spectrometry** runs in three tiers:

1. `00_setup_and_helpers.R` — paths, helpers, and the canonical limma model. Run once.
2. `01`, `02`, `05`, `06`, `08`, `12` — the analysis scripts. Each caches its panels.
3. `figure_3-15` … `figure_3-22` — assembly only. These load cached panels; they do not recompute.

`figure_3-18` writes `gsva_scores_allsamples.csv`, which `figure_3-15` and `figure_3-17` both read, so run it first.

`03_FA_N_vs_SP_N.R` and `04_FA_T_vs_SP_T.R` are not in this repository, and `08` reads their outputs.

**RNA-seq, IHC, IF and the introduction figure are standalone.** Each script runs on its own and does not use `00_setup_and_helpers.R`.

## Reproducibility

Every script ends by writing its own `sessionInfo()` — R version and every loaded package version — to `<OUT_DIR>/session_info/`. Compare those against your environment if a re-run does not reproduce the thesis numbers.

Gene set identifiers for every figure are listed in `gene_set_identifiers_massspec.csv`, `gene_set_identifiers_RNAseq.csv` and `gene_set_identifiers_GO_terms.csv`. The MSigDB release is 2026.1.Hs with msigdbr 26.1.0.

