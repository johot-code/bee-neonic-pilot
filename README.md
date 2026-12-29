# bee-neonic-pilot

A pre-specified, exploratory pilot: do gene-expression changes after neonicotinoid exposure in bumble bees point in the same direction in two independent public datasets?

**Author:** Ihotu Joy Odoh (publication name: Orih)
**Status:** exploratory pilot on public data. Not peer reviewed. No marker is validated.

## Question

This pilot is a first step toward early-warning indicators of pollinator stress. It asks whether genes that change after neonicotinoid exposure in one bumble bee dataset change in the same direction in a second dataset from a different species, life stage and compound. Agreement across datasets would make a gene a *candidate marker*. Lack of agreement counts against the idea.

## Data (public)

| | Dataset A | Dataset B |
|---|---|---|
| Study | Colgan et al. 2019, *Molecular Ecology* | Martín-Blázquez et al. 2023, *Scientific Reports* 13:9415 |
| Species | *Bombus terrestris audax* | *Bombus impatiens* |
| Material | queens and workers | larvae |
| Exposure | clothianidin or imidacloprid | imidacloprid, 0.7 and 7.0 ppb |
| BioProject | PRJNA508397 | PRJNA861317 |
| Used here | authors' supplementary raw count table | authors' published tables of significant genes (S2, S3) |

Raw reads of dataset B were not reprocessed. Its list of all tested genes is not published, so the background gene set for comparisons with B is approximate.

## Method in brief

1. **Plan first.** `ANALYSIS_PLAN.md` was committed before any data were analyzed. `ANALYSIS_PLAN_ADDENDUM_2026-12-19.md` fixed the cross-dataset tests before they were run. The commit history shows plan, then scripts, then results.
2. **Differential expression (A).** DESeq2 in R. Queens and workers analyzed separately, each treatment against control (4 vs 4 colonies). Genes needed at least 10 counts in at least 3 samples. Significant means adjusted p < 0.05.
3. **Reproduction check.** The pipeline had to reproduce the direction of the published results for dataset A before going on.
4. **Orthologs.** One-to-one reciprocal best hits between the two species (DIAMOND 2.2.9; RefSeq GCF_000214255.1 and GCF_000188095.3; e-value ≤ 1e-10, ≥ 50% coverage on both sides; longest protein per gene). 9,645 pairs. See `ORTHOLOG_METHOD.md`.
5. **Tests.** Four comparisons: worker and queen clothianidin, each against B at 0.7 and 7.0 ppb. Threshold 0.05 / 4 = 0.0125.
   - Test 1: among B's significant genes with an ortholog tested in A, the share with the same direction of change in A, against 0.5 (two-sided binomial).
   - Test 2: overlap of significant genes in A and B (Fisher exact test), with the number in the same direction reported alongside.
   - Candidate markers: significant in both datasets, same direction.

## Results (run December 27, 2026)

See `RESULTS_PHASE2_2026-12-27.md` for the dated note.

- **Reproduction.** In workers, 52 of the authors' 55 clothianidin-responsive genes were tested here, and all 52 changed in the same direction.
- **Workers.** Direction agreed with B for 67% of B's significant genes at 0.7 ppb and 72% at 7.0 ppb (Test 1 passed both). Test 2 did not pass.
- **Queens.** No agreement. At 7.0 ppb the share was lower than chance (43%).
- **Candidate markers:** 10 genes (workers, 0.7 ppb) and 17 genes (workers, 7.0 ppb). See `phase2_candidate_markers_annotated.csv`.

## Limits

- The datasets differ in species, life stage, compound and design. Agreement is consistent with a shared response but does not show one.
- The worker signal in A rests mostly on two of four treated colonies.
- DESeq2's automatic filtering left the queen comparison with a much smaller gene set (2,203 against 8,434 for workers).
- Checks run after seeing the results are labeled as such in the methods note and were not part of the plan.
- Candidate markers are not validated, and nothing here shows a mechanism or a population-level effect.

## Files

| Path | What it is |
|---|---|
| `ANALYSIS_PLAN.md`, `ANALYSIS_PLAN_ADDENDUM_2026-12-19.md` | Dated plan and addendum, written before analysis |
| `01_feasibility_check.R` | Go/no-go check on dataset A |
| `02_cross_dataset_comparison.R` | DESeq2 analysis of dataset A |
| `03_compare_with_published_B.py` | Cross-dataset tests against B's published tables |
| `orthologs_Bter_Bimp.csv`, `ORTHOLOG_METHOD.md` | Ortholog map and how it was made |
| `metadata_template.csv` | Sample metadata layout |
| `colgan2019_inputs/` | Inputs for dataset A |
| `dataset_B_published/` | Published tables S2 and S3 from dataset B |
| `results_worker_CLO/`, `results_queen_CLO/`, `results_worker_IMI/`, `results_queen_IMI/` | DESeq2 outputs for dataset A |
| `phase2_results/`, `phase2_summary_all.csv`, `phase2_candidate_markers_annotated.csv` | Cross-dataset results |
| `RESULTS_PHASE2_2026-12-27.md` | Dated results note |

## Reproducing

Software: R 4.6.2 with DESeq2 (Bioconductor), DIAMOND 2.2.9, Python 3.

```
python 03_compare_with_published_B.py A_de.csv B_table.xlsx orthologs_Bter_Bimp.csv outprefix 0.0125
```

`A_de.csv` is a `differential_expression_all_genes.csv` from one of the `results_*` folders. `B_table.xlsx` is one of the files in `dataset_B_published/`.

## Citation of the data

- Colgan TJ et al. 2019. Caste- and pesticide-specific effects of neonicotinoid pesticide exposure on gene expression in bumblebees. *Molecular Ecology*. BioProject PRJNA508397.
- Martín-Blázquez R et al. 2023. *Scientific Reports* 13:9415. BioProject PRJNA861317.
