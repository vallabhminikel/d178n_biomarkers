# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Analysis code, source data and display items for a manuscript on diagnostic/prognostic biomarkers (TMT proteomics, CSF UCHL1/NfL by ELLA, EP-QuIC) in D178N prion disease. Everything is a single R script: `src/d178n_biomarker_figures.R`. There is no build system, test suite or linter.

## Running

- Run from the repo root (the script uses relative paths; when `interactive()` it does `setwd('~/d/sci/src/d178n_biomarkers')`). Non-interactively: `Rscript src/d178n_biomarker_figures.R`.
- R packages: tidyverse, openxlsx, janitor, limma (Bioconductor), googlesheets4, beeswarm, pROC.
- Inputs are read from `data/` (`data/analytic/*.tsv`, `data/indiv_metadata.tsv`). **`data/` is not in the repo** (it holds identifiable sample IDs, i.e. `hexid`), and `plot_params.tsv` is written by a separate `d178n_export_data.R` that is also not here. So the script cannot be fully run from a fresh clone.
- Outputs, all in `display_items/` (committed): `figure-1..4.png`, `table_1.tsv`, `table_2.tsv`, `table_s1.tsv`, `table_s2.tsv`, `supplement.xlsx`, `data-sNN.tsv`, `supplement_contents.tsv`. `docs/` holds the CSF prep protocol PDF.

## Script structure

Sections are marked with `## NAME ####` headers: FUNCTIONS, SUPPLEMENT (helpers), DATA, ANALYSIS (TMT normalization + limma), Figures 1–4, then EP-QuIC tables (Table 1/2, S1, S2).

- **TMT pipeline**: peptide-level `sumauc` is floored at the minimum non-zero value, divided by the DBRIDGE bridge channel within each plex (`r2b`), then collapsed to gene level by geometric mean (`normed`). limma differential abundance runs on that.
- **Metadata join**: assay tables carry only `hexid` + `disp_years_on`; `add_meta()` joins to `indiv_metadata.tsv` on both and asserts no rows are lost. `ellas.tsv` is long format (fluid × analyte); it is split into `uchl1_ella`, `nfl_ella`, `plasma_nfl`.
- **Groups/colors** come from `plot_params.tsv` (`meta`, `submeta`); subgroup (cis-129M vs 129V) is only meaningful for symptomatic D178N (`D178Nsymp`).

## Supplement numbering convention

Every supplement source-data table goes through `write_supp_table(tbl, title)`, which auto-numbers it `sNN` in call order, adds an xlsx sheet and writes `display_items/data-sNN.tsv`. `save_supplement()` (called at the end) adds the contents sheet and writes the workbook. Consequences:

- All `data-s*.tsv` files are deleted and regenerated each run, so **adding or reordering a `write_supp_table()` call renumbers everything after it**. Titles reference figure panels (e.g. "Figure 3A"); keep them in sync.
- `write_supp_table` stops if a table has `hexid`, `label`, `indiv` or `human_id` columns. Preserve this de-identification: outputs must contain no sample identifiers. Tables are sorted so row order carries no identity, and de-identified sample numbers/IDs come from `anon_index(x, table_key)`, an HMAC-SHA256 rank keyed by a secret salt in `ignore/salt.txt` (git-ignored; the script stops if it is missing; create it as described above `anon_index`) and a distinct `table_key` per table, so tables cannot be linked to each other or to the private ID key. Never commit the salt or put it in the script. Longitudinal timing is obfuscated for non-converters (`disp_years_on`).
- Panel letters use a global counter (`fig_no`, `panel`, `panel_label()`); some helpers (e.g. the two-panel longitudinal plot) consume two panel slots.

## EP-QuIC

A sample (one `hexid` + `disp_years_on`) is positive if ≥2 replicates are positive, indeterminate if 1, negative if 0; sensitivities are reported with Wilson 95% CIs. For the DM024 substrate, a well is positive if fold change over its own initial read exceeds `epquic_call_threshold`.
