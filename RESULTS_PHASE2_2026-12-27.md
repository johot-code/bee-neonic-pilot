# Phase 2 results: cross-dataset consistency check

Date of analysis: December 27, 2026
Author: Ihotu Joy Odoh (Orih)
Status: pilot, exploratory. Not peer reviewed. Not a validation of any marker.

## What was done

Phase 2 followed `ANALYSIS_PLAN.md` (Dec 17, 2026) and `ANALYSIS_PLAN_ADDENDUM_2026-12-19.md`. The comparison script (`03_compare_with_published_B.py`), the ortholog map (`orthologs_Bter_Bimp.csv`, method in `ORTHOLOG_METHOD.md`) and the published dataset B tables (`dataset_B_published/`) were committed to this repository before the comparison was run on real data (see the commit history).

- Dataset A: Colgan et al. 2019, *Bombus terrestris audax*, clothianidin vs control, workers and queens (4 vs 4 colonies each). Differential expression was re-run here with `01_feasibility_check.R` (DESeq2). Worker: 117 significant genes. Queen: 19 significant genes (19 up, 0 down).
- Dataset B: Martin-Blazquez et al. 2023, *Sci Rep* 13:9415, *Bombus impatiens* larvae, imidacloprid at 0.7 and 7.0 ppb. Only the authors' published tables of significant genes (Tables S2 and S3) were used. Raw reads were not reprocessed.
- Link between species: 9,645 reciprocal-best-hit one-to-one orthologs (DIAMOND).
- Four comparisons, all reported: worker and queen clothianidin, each against 0.7 and 7.0 ppb. Significance threshold for these tests: 0.05 / 4 = 0.0125, as set in the addendum.
- Test 1: among B's significant genes that have an ortholog tested in A, the share with the same sign of log2 fold change in A (two-sided binomial test against 0.5).
- Test 2: overlap of significant genes in A and B (Fisher exact test; the number with the same direction is reported beside it).

## Results (as printed by the script)

| A | B | Universe | A sig in universe | B sig in universe | Test 1: same direction | Test 1 p | Overlap (same direction) | Test 2 p |
|---|---|---|---|---|---|---|---|---|
| Worker | 0.7 ppb | 8,434 | 96 | 718 | 482 of 718 (0.671) | 2.59e-20 | 15 (10) | 0.0245 |
| Worker | 7.0 ppb | 8,434 | 96 | 1,207 | 870 of 1,207 (0.721) | 1.01e-54 | 21 (17) | 0.0397 |
| Queen | 0.7 ppb | 2,203 | 17 | 298 | 142 of 298 (0.477) | 0.451 | 3 (2) | 0.493 |
| Queen | 7.0 ppb | 2,203 | 17 | 450 | 194 of 450 (0.431) | 0.00398 | 4 (2) | 0.763 |

Against the 0.0125 threshold:
- Test 1 passed for both worker comparisons and for queen vs 7.0 ppb, but the queen result is in the opposite direction (fewer genes agree than the 0.5 null).
- Test 2 did not pass in any comparison. No claim is made about shared significant genes.
- Candidate markers (significant in both, same direction): worker 0.7 ppb 10 genes, worker 7.0 ppb 17 genes, queen 0.7 ppb 2 genes, queen 7.0 ppb 2 genes. They are listed in `phase2_candidate_markers_annotated.csv` and are candidates only.

## Descriptive checks (not in the plan)

These were run after seeing the results and do not replace the primary tests above.

- Expected agreement by chance. Test 1 assumes a 50:50 split of directions. Using the share of up-regulated genes in each dataset, chance-expected agreement was 0.500 (worker, 0.7 ppb), 0.500 (worker, 7.0 ppb), 0.568 (queen, 0.7 ppb) and 0.546 (queen, 7.0 ppb). Observed agreement was 0.671, 0.721, 0.477 and 0.431.
- Queen universe size. DESeq2 left the adjusted p-value empty for 7,360 of 9,732 queen genes (independent filtering), against 4 of 9,644 worker genes. The plan's rule (universe = orthologs with an adjusted p-value in A) therefore kept only 2,203 genes for the queen comparisons, against 8,434 for workers. The queen results describe a smaller, more highly expressed set of genes.

## Interpretation and limits

- Worker clothianidin and larval imidacloprid responses agree in direction for about two thirds to almost three quarters of B's significant genes, well above chance. Queens show no agreement.
- The two datasets differ in compound (clothianidin vs imidacloprid), species (*B. terrestris* vs *B. impatiens*), life stage (adults vs larvae) and design. Agreement is consistent with a shared response. Lack of agreement in queens cannot be attributed to any one of these differences.
- In dataset A the worker signal comes mostly from two of the four treated colonies (PCA, Phase 1).
- B's list of all tested genes is not published, so the Test 2 universe is approximate.
- Orthologs cover 786 of 869 (0.7 ppb) and 1,298 of 1,433 (7.0 ppb) of B's significant genes. Genes without a one-to-one ortholog are not compared.
- Several significant genes were close to the 0.05 cutoff. The candidate list should be treated as a hypothesis list.
- Nothing here validates a marker, shows a mechanism, or shows an effect on population decline.

## Not done

- No re-alignment of dataset B raw reads.
- No pathway or enrichment analysis.
- Detox/stress genes were not listed from a separate flagged set. B's own annotations of the candidate genes were read in `phase2_candidate_markers_annotated.csv`. No obvious detoxification cluster was seen; this was not tested statistically.
- Imidacloprid comparisons in dataset A (worker: 2 significant genes; queen: 0) were not compared, since there are too few genes to test.

## Possible next step (not yet done)

A sensitivity analysis for queens using every gene that has a fold change, rather than only genes with an adjusted p-value. If run, it will be written up in a new dated addendum and reported as post hoc. The four results above remain the primary record.

## Files

- `phase2_results/`: per-comparison summary, merged universe and candidate-marker tables
- `phase2_summary_all.csv`: the table above
- `phase2_candidate_markers_annotated.csv`: candidate markers with dataset B annotations
