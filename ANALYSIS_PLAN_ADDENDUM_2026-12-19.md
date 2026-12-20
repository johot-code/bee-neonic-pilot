# Addendum to ANALYSIS_PLAN.md: written December 19, 2026

This addendum is a separate dated file. The original plan (committed December 17, 2026) is unchanged.
It records what happened in Phase 1 and fixes the Phase 2 comparison before that comparison is run.

## 1. Phase 1 result (done, December 19, 2026)

- Dataset A: Colgan et al. 2019, *Bombus terrestris*, PRJNA508397. Counts from the paper's Supplementary Table S4 (exon-level HTSeq counts, summed to gene level).
- `01_feasibility_check.R` was run on four comparisons, each 4 exposed colonies vs 4 control colonies (workers and queens analysed separately):

| Comparison | Authors (Table S5) | This run (padj < 0.05) |
|---|---|---|
| Worker, clothianidin | 55 | 117 (74 up, 43 down) |
| Queen, clothianidin | 17 | 19 (19 up, 0 down) |
| Worker, imidacloprid | 1 | 2 |
| Queen, imidacloprid | 0 | 0 |

- Worker clothianidin, against the authors' table: 8,901 genes tested in both; Spearman correlation of log2 fold change 0.93; 52 of the authors' 55 significant genes were tested here, and all 52 changed in the same direction; 37 of those 52 were also significant here.
- Decision: go. The scripts run on real data and reproduce the direction of the published result.
- Limits to carry forward: the worker clothianidin signal comes mostly from two of four treated colonies (PCA); imidacloprid gives almost no signal in dataset A, as in the original paper.

## 2. Change to Phase 2 (dataset B)

- Dataset B is Martín-Blázquez et al. 2023, *Bombus impatiens* larvae, imidacloprid at 0.7 and 7.0 ppb, PRJNA861317.
- The original plan said to run script 01 on dataset B. That needs re-aligning about 38 Gbases of reads. The paper provides no counts table, only raw reads (SRR20446816 to SRR20446827).
- Instead, the published differential expression tables are used: Supplementary Tables S2 (0.7 ppb vs control, 869 genes) and S3 (7.0 ppb vs control, 1,433 genes). These list only the significant genes (FDR < 0.05), not every gene tested.
- Re-processing the raw reads stays an optional later step. It is not part of this pilot unless noted in a later addendum.

## 3. Phase 2 comparison, fixed before it is run

Gene matching: one-to-one orthologs between *B. terrestris* and *B. impatiens* only. The ortholog source and its date will be recorded with the files. Genes without a one-to-one match are dropped.

Comparisons: A worker clothianidin and A queen clothianidin (primary), each against B at 0.7 ppb and at 7.0 ppb. That makes four comparisons, all reported. A imidacloprid results are reported as secondary and descriptive.

Test 1, direction agreement: among B's significant genes that have a one-to-one ortholog tested in A, the share whose log2 fold change has the same sign in A. A two-sided binomial test against 0.5.

Test 2, overlap: the number of B's significant genes that are also significant in A (padj < 0.05) with the same direction. Fisher's exact test, with the universe set to one-to-one orthologs tested in A. B's own tested set is not published, so this universe is an approximation and is stated as one. With four comparisons, the significance threshold for these tests is 0.05 / 4.

Candidate markers: genes significant in both A and B, same direction. Reported with the words "candidate marker", never "validated". Detoxification and stress genes are listed separately as in the original plan.

Reporting rules: all four comparisons are reported, including null ones. Numbers are given exactly as the scripts print them. The species, compound, dose and life-stage differences are stated plainly as limits. No analysis choices are changed after seeing the results. If one must change, a new dated addendum says what and why.

## 4. Files for Phase 2

- `03_compare_with_published_B.R` (to be added and committed before it is run on real data).
- Ortholog table and its source (to be added).
