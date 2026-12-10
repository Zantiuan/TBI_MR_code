# Code for: Plasma-proteome Mendelian randomisation of severe traumatic brain injury

Analysis code for the manuscript *"Plasma proteome-wide Mendelian randomisation identifies
candidate proteins associated with severe traumatic brain injury: triangulation, multi-omics
validation, and druggability assessment"* (TBI MR study).

All analysis is fully reproducible from public data. This repository contains the complete
R/Python pipeline, the key numerical results, and the manuscript figures.

## Repository layout

```
TBI_MR_code/
├── README.md                  # this file
├── scripts/                   # analysis pipeline (run in order, see workflow below)
├── results/                   # key numerical outputs (TSV)
├── figures/                   # manuscript figures (PNG / vector PDF)
├── data/                      # drop downloaded raw data here (NOT included; see data/README.md)
└── environment/
    └── r_packages.txt         # R version and package versions used
```

## Requirements

- **R ≥ 4.3** with the packages listed in `environment/r_packages.txt`
  (TwoSampleMR 0.6.8, MRPRESSO 1.0, coloc 5.2.3, data.table, ggplot2, patchwork,
  ComplexHeatmap, clusterProfiler, limma, ieugwasr, jsonlite, etc.)
- **Python 3** with `Pillow` and `numpy` — only needed to rebuild the 2×2 summary
  figure (`scripts/stitch_panels.py`).
- Command-line tools used by the FinnGen outcome builder: `zcat` and `awk`
  (GNU/Git-Bash on Windows).

## Credentials policy

**No credentials are included in this repository, and none should ever be committed.**

- The OpenGWAS **JWT token** must NOT be placed in the repository. Obtain a free token
  from <https://www.opengwas.io> (sign in → Profile → Tokens) and keep it in a local,
  git-ignored file (e., `.Renviron` outside the repo or a system environment variable).
- `.gitignore` already excludes `.Renviron`, `.env`, `*.RData`, `*.Rhistory`, `*.rds`,
  and downloaded raw data. Do not weaken these rules.

## Data sources (all public)

| Data | Source | Place in `data/` as |
|---|---|---|
| Discovery proteome GWAS (prot-a-*) | OpenGWAS | `mr_all_prot_a` inputs via TwoSampleMR / ieugwasr |
| Cross-platform proteome panel (prot-b-*) | OpenGWAS | same as above |
| FinnGen severe TBI outcome (finn-b-TRAUMBRAIN_NONCONCUS) | FinnGen full summary statistics / OpenGWAS `/gwasinfo` endpoint | `finn_tbi_outcome.txt.gz` |
| GAIN TBI 6-month GOSE outcome | Zenodo record 5826420 | `gain_outcome.txt.gz` |
| Bulk RNA-seq (GSE104687) | GEO | `GSE104687_*` |
| Single-nucleus RNA-seq (GSE209552) | GEO | `GSE209552_*` |
| LD reference | 1000 Genomes EUR (server-side via OpenGWAS) | handled internally |

Expected raw files are documented in `data/README.md`.

## Analysis workflow

Run from the repository root (`cd TBI_MR_code`), in this order:

1. **Extract exposure SNPs** — `Rscript scripts/02_extract_ivs.R`
2. **Build FinnGen outcome** (needs the full FinnGen VCF filtered locally):
   `Rscript scripts/05c_build_finn_outcome.R` (streaming `zcat | awk` filter),
   optionally `Rscript scripts/05d_build_outcome.R`
3. **Discovery-stage MR (prot-a, n = 3,282 proteins)** —
   `Rscript scripts/03_mr_discovery.R` (resume with `03_resume_mr.R` if interrupted)
4. **Candidate selection (tiered strategy)** — `Rscript scripts/03b_select_candidates.R`
   → 15 exploratory candidate proteins
5. **Colocalization** — `Rscript scripts/04_coloc.R`
6. **Triangulation (FinnGen vs GAIN)** —
   `Rscript scripts/05b_fetch_finngen_tbi.R`, `Rscript scripts/05_triangulation_gain.R`
   (FinnGen-only variant: `05_finngen_triangulation.R`)
7. **Multi-omics validation** — `Rscript scripts/06_bulk_validation.R`,
   `Rscript scripts/07_singlecell_validation.R`
8. **Enrichment & druggability** — `Rscript scripts/08_enrichment_drug.R`,
   `Rscript scripts/11_chembl_druggability.R`, `Rscript scripts/12_sc_expression_context.R`
9. **Outlier & sensitivity analyses** — `Rscript scripts/10_presso_candidates.R`,
   `Rscript scripts/09_replication_prot_b.R`
10. **Figures** —
    `Rscript scripts/03_volcano_regen_300dpi.R` (volcano),
    `Rscript scripts/13_triangulation_figures.R` (triangulation; `13b_figures_only.R` for figures only),
    `Rscript scripts/04_summary_overview_figures.R` then
    `python scripts/stitch_panels.py` (2×2 summary overview, Figure 1)
11. **Summary of all results** — `Rscript scripts/summarize_results.R`

All scripts accept a configurable root directory: either run from the repository root,
or set `TBI_MR_ROOT=/path/to/repo`.

## Key outputs

- `results/mr_all_prot_a.tsv` — complete discovery-stage MR results (3,222 proteins)
- `results/candidate_proteins_prot_a.tsv` — the 15 candidate proteins with full sensitivity statistics
- `results/coloc_prot_a.tsv` — colocalization results
- `results/triangulation_finngen.tsv` — cross-cohort triangulation
- `results/presso_prot_a.tsv` — MR-PRESSO outlier analysis
- `results/drug_target_chembl.tsv` — ChEMBL drug-target associations
- `figures/summary_overview_2x2.png` — Figure 1 (2×2 overview)
- `figures/volcano_prot_a_300dpi.png`, `figures/funnel_candidates_prot_a.png`,
  `figures/forest_triangulation.png` — Figures 1A, 2, 3

## Notes

- Intermediate diagnostic scripts (debug/test/QC one-offs) were intentionally excluded
  from this release; the pipeline above is the complete reproducible chain.
- `.rds` intermediate caches are regenerated by the scripts and are not tracked.
- Raw GWAS/expression data are **not** redistributed here; download them from the
  sources listed above (see `data/README.md`).

## License

Code is released under CC-BY 4.0 (matching the manuscript's open-access publication).
