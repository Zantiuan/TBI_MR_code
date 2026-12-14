# Code for: Beyond Instrument Count — Information Content and Detectability Boundary of a Plasma-Proteome MR Scan in Non-Concussive TBI

Analysis code for the manuscript *"Beyond Instrument Count: Variance Explained and the Detectability Boundary of a Trans-Regulatory Plasma-Proteome Mendelian Randomization Scan in Non-Concussive Traumatic Brain Injury"*.

**Core finding.** No plasma protein reached proteome-wide FDR significance for non-concussive TBI. The study's contribution is methodological: it quantifies how much information trans-pQTL instrument sets actually carry (Σβx², R²) and derives the *detectability boundary* of a negative scan — the range of effect sizes the data can exclude at α = 0.05 — as a template for reporting negative proteome-wide MR studies. TBI serves as the applied test case.

All analysis is reproducible from public data. This repository contains the complete R/Python pipeline, the key numerical results, and the manuscript figures.

## Repository layout

```
TBI_MR_code/
├── README.md                       # this file
├── scripts/                         # analysis pipeline (run in order, see workflow)
├── results/                         # key numerical outputs (TSV)
├── figures/                         # manuscript figures (PNG / vector PDF)
├── data/                            # reference maps + dropped raw data (see data/README.md)
│   ├── protein_gene_map.tsv         # protein -> gene / chromosome / position map
│   └── (downloaded raw data not included)
└── environment/
    └── r_packages.txt               # R version and package versions used
```

## Requirements

- **R ≥ 4.3** with the packages listed in `environment/r_packages.txt`
  (TwoSampleMR 0.6.8, MRPRESSO 1.0, data.table, ggplot2, patchwork,
  clusterProfiler, limma, ieugwasr, jsonlite, etc.).
  Colocalization is **not** part of the final analysis (see "Analysis notes").
- **Python 3** with `Pillow` and `numpy` — only needed to rebuild the 2×2 overview
  figure (`scripts/stitch_panels.py`).
- Command-line tools used by the FinnGen outcome builder: `zcat` and `awk`
  (GNU/Git-Bash on Windows).

## Credentials policy

**No credentials are included in this repository, and none should ever be committed.**

- The OpenGWAS **JWT token** must NOT be placed in the repository. Obtain a free token
  from <https://www.opengwas.io> (sign in → Profile → Tokens) and keep it in a local,
  git-ignored file (e.g. `.Renviron` outside the repo or a system environment variable).
- `.gitignore` already excludes `.Renviron`, `.env`, `*.RData`, `*.Rhistory`, `*.rds`,
  and downloaded raw data. Do not weaken these rules.

## Data sources (all public)

| Data | Source | Place in `data/` as |
|---|---|---|
| Discovery proteome GWAS (prot-a-*) | OpenGWAS | pulled via TwoSampleMR / ieugwasr |
| Cross-platform proteome panel (prot-b-*) | OpenGWAS | same as above |
| FinnGen non-concussive TBI outcome (finn-b-TRAUMBRAIN_NONCONCUS) | FinnGen summary statistics / OpenGWAS `/gwasinfo` endpoint | `finn_tbi_outcome.txt.gz` |
| GAIN TBI 6-month GOSE outcome | Zenodo record 5826420 | `gain_outcome.txt.gz` |
| Bulk RNA-seq (GSE104687) | GEO | `GSE104687_*` |
| Single-nucleus RNA-seq (GSE209552) | GEO | `GSE209552_*` |
| Protein-to-gene map | included | `protein_gene_map.tsv` |
| LD reference | 1000 Genomes EUR (server-side via OpenGWAS) | handled internally |

Expected raw files are documented in `data/README.md`.

## Analysis workflow

Run from the repository root (`cd TBI_MR_code`), in this order:

1. **Extract exposure SNPs** — `Rscript scripts/02_extract_ivs.R`
2. **Build FinnGen outcome** (needs the full FinnGen VCF filtered locally):
   `Rscript scripts/05c_build_finn_outcome.R` (streaming `zcat | awk` filter),
   optionally `Rscript scripts/05d_build_outcome.R`
3. **Discovery-stage MR (prot-a, 3,222 proteins)** —
   `Rscript scripts/03_mr_discovery.R` (resume with `03_resume_mr.R` if interrupted)
4. **Candidate selection (post hoc exploratory list)** — `Rscript scripts/03b_select_candidates.R`
   → 28 proteins at p < 0.01, ISG15 excluded by MR-Egger intercept, top 15 retained
5. **Triangulation (FinnGen vs GAIN)** —
   `Rscript scripts/05b_fetch_finngen_tbi.R`, `Rscript scripts/05_triangulation_gain.R`
   (FinnGen-only variant: `05_finngen_triangulation.R`)
6. **Multi-omics context** — `Rscript scripts/06_bulk_validation.R`,
   `Rscript scripts/07_singlecell_validation.R`
7. **Enrichment & druggability** — `Rscript scripts/08_enrichment_drug.R`,
   `Rscript scripts/11_chembl_druggability.R`, `Rscript scripts/12_sc_expression_context.R`
8. **Sensitivity analyses** — `Rscript scripts/10_presso_candidates.R`,
   `Rscript scripts/09_replication_prot_b.R`
9. **Information content & detectability boundary** (main methodological contribution) —
   `Rscript scripts/14_information_boundary.R`. Regenerates
   `results/Supplementary_Table_S4_per_protein_F.csv` and `figures/Figure_information.png`,
   and prints every quantity quoted in the Results (F, Σβx², R², MAF, CI-upper-bound
   distribution, null-centred exclusion-bound distribution, cis coverage, candidate chain).
   See "Analysis notes" for the cis caveat.
10. **Figures** —
    `Rscript scripts/03_volcano_regen_300dpi.R` (volcano),
    `Rscript scripts/13_triangulation_figures.R` (triangulation; `13b_figures_only.R` for figures only),
    `Rscript scripts/04_summary_overview_figures.R` then
    `python scripts/stitch_panels.py` (2×2 summary overview, Figure 1)
10b. **cis-only sensitivity analysis** — `Rscript scripts/15_cis_only_sensitivity.R`.
    Reuses the retained instrument sets, `data/protein_gene_map.tsv` and the filtered
    FinnGen outcome (no re-download). Regenerates
    `results/Supplementary_Table_S5_cis_only.csv` (one lead cis SNP per protein, Wald ratio),
    `results/cis_only_multisnp_sensitivity.tsv`, `results/cis_only_candidate_crosscheck.tsv`
    and `results/cis_only_summary.txt`.
11. **Summary of all results** — `Rscript scripts/summarize_results.R`

All scripts accept a configurable root directory: either run from the repository root,
or set `TBI_MR_ROOT=/path/to/repo`.

## Key outputs

- `results/mr_all_prot_a.tsv` — complete discovery-stage MR results (3,222 proteins)
- `results/candidate_proteins_prot_a.tsv` — the 15 post hoc exploratory candidates with full sensitivity statistics
- `results/Supplementary_Table_S4_per_protein_F.csv` — per-protein F-statistic distributions (Supplementary Table S4)
- `results/triangulation_finngen.tsv` — cross-cohort triangulation
- `results/presso_prot_a.tsv` — MR-PRESSO outlier analysis
- `results/Supplementary_Table_S5_cis_only.csv` — lead cis-SNP Wald ratios (post hoc sensitivity, 629 proteins)
- `results/cis_only_multisnp_sensitivity.tsv` — multi-SNP cis IVW / MR-Egger (224 proteins)
- `results/mde_power_analysis.tsv` — theoretical MDE by MAF and instrument count
- `results/drug_target_chembl.tsv` — ChEMBL drug-target associations
- `figures/summary_overview_2x2.png` — Figure 1 (2×2 overview)
- `figures/Figure_information.png` — Figure 2 (Σβx² and 95% CI upper-bound distributions)
- `figures/volcano_prot_a_300dpi.png`, `figures/funnel_candidates_prot_a.png`,
  `figures/forest_triangulation.png` — volcano / funnel / triangulation
  (funnel and forest are Supplementary Figures S1/S2 in the final manuscript)

## Analysis notes

- **Instrument information.** R² is summed per SNP as R² = Σᵢ 2fᵢ(1−fᵢ)βᵢ²; because β² and MAF are strongly negatively correlated (r ≈ −0.94), plugging a single MAF (e.g. the median 0.08) into the formula over-estimates R² (≈0.39 vs. the correct median 0.208). Per-instrument F > 10 follows mechanically from the P < 1×10⁻⁵ selection threshold (minimum F = 19.45) and does not by itself establish adequate information. The reported detectability boundary is the empirical distribution of null-centred 95% exclusion bounds, exp(1.96 × SE_IVW) (median OR 1.092, IQR 1.080–1.105, 95th percentile 1.129, maximum 1.197), not the standard exp(β + 1.96 × SE) interval.
- **cis coverage note.** `scripts/14_information_boundary.R` contains the **corrected** post hoc cis audit: 670/3,222 proteins (20.8%) have ≥1 cis instrument at P < 1×10⁻⁵, 529 (16.4%) have ≥1 genome-wide-significant cis instrument (P < 5×10⁻⁸), and 242 (7.5%) have ≥2, within the retained (clumped) sets. An earlier one-off script contained an R scoping bug (`pmap[id==id]`) that reported 63/3,222 (2.0%); that figure was superseded, and the revised manuscript (rev18_V4) now reports the corrected values consistently in Results, Discussion, Limitations, cover letter, and response-to-reviewers. This is a post hoc count within the selected instrument sets, not an estimate across the full prot-a summary statistics.
- **Colocalization removed.** A clumped, trans-dominant instrument subset does not meet the input requirements of coloc; colocalization was therefore not performed and was removed from the final analysis, results, environment list, and manuscript.
- Intermediate diagnostic scripts (debug/test/QC one-offs) were intentionally excluded from this release; the pipeline above is the complete reproducible chain.
- `.rds` intermediate caches are regenerated by the scripts and are not tracked.
- Raw GWAS/expression data are **not** redistributed here; download them from the sources listed above (see `data/README.md`).

## License

Code is released under CC-BY 4.0 (matching the manuscript's open-access publication).
