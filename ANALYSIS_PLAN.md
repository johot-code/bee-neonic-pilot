# Pilot analysis plan: cross-study neonicotinoid response markers in bumble bees

Author: Ihotu Joy Odoh (publication name: Orih)
Plan written: December 16, 2026. Analysis status at time of writing: **not yet started.**
Commit this file to the repository before running anything, so the plan is dated before the results.

## 1. Question

Do genes involved in detoxification and stress response change in the same direction after neonicotinoid exposure across independent bumble bee RNA-seq studies, different species and different compounds? Genes that do are candidate markers for the larger early-warning project. Genes that do not are an equally useful result.

## 2. Datasets

Verify every accession and the data-availability statement before downloading. Nothing below has been downloaded or checked yet.

| Role | Study | Species / exposure | Where the data is |
|---|---|---|---|
| Primary (A) | Colgan et al. 2019, *Molecular Ecology* | *Bombus terrestris* workers and queens, chronic clothianidin or imidacloprid | Accession to be found in the paper's data availability statement |
| Secondary (B) | Martin-Blazquez et al. 2023, *Scientific Reports* | *Bombus impatiens* larvae, imidacloprid at 0.7 and 7.0 ppb | NCBI BioProject PRJNA861317 (raw reads) |
| Fallback (C) | Dryad dataset, four North American bumble bee species, pesticide and pathogen exposure | Raw read counts and DESeq2/WGCNA scripts provided | Dryad doi:10.5061/dryad.rxwdbrvjv |

Use ONE comparison per run (control vs one exposure). If a study has several exposures, run each separately and record which one you chose and why before looking at results.

## 3. Phase 1: feasibility check (target: 3 to 5 days)

1. Confirm accessions, sample groups, replicate numbers and doses. Fill in `metadata_template.csv`.
2. Get a raw count matrix.
   - Fastest: use the Dryad counts (dataset C).
   - From raw reads in Galaxy: SRA download tool, then quality check and trimming (fastp), alignment (HISAT2 or STAR) to the reference genome for that species, then counting (featureCounts). Use the current NCBI reference assembly and annotation for *B. terrestris* and *B. impatiens*, and record the exact versions.
3. Run `01_feasibility_check.R` on one dataset.
4. **Reproduce one headline result** from the original paper (for example, the direction of change of a gene or gene family the authors highlight). Write down exactly what you compared.
5. Check that an ortholog table between the two species can be built (reciprocal best BLAST on proteins, or OrthoFinder or OrthoDB). Keep one-to-one pairs only.

**Go / no-go.**
- GO if: the data downloads, the counts look sensible (PCA separates or at least does not contradict the groups, library sizes are similar), and you can reproduce one published result.
- NO-GO if: the accession is unavailable, samples cannot be matched to groups, or the published result cannot be reproduced. Then switch to dataset C and note why in the log.

## 4. Phase 2: main analysis

1. Run `01_feasibility_check.R` for dataset A and dataset B separately. Use the same thresholds. Use the batch column (caste or colony) only if it exists in the metadata.
2. Build the one-to-one ortholog table (`orthologs.csv` with columns `gene_A`, `gene_B`).
3. Run `02_cross_dataset_comparison.R`.
4. Look at flagged detoxification and stress genes (cytochrome P450, GST, esterase, UGT, ABC transporters, heat shock, oxidative stress, nAChR) in both datasets and in the consistent set.

## 5. Rules for reporting

- Say "candidate marker", never "validated marker". Two datasets cannot validate anything.
- Report the numbers exactly as the scripts print them, including a weak or null result.
- Describe the comparison as a cross-study consistency check on published data. The original authors have already analysed these datasets. The contribution is the comparison, not the discovery of the response itself.
- State limits plainly: different species, compounds, doses and life stages; gene-level orthology is imperfect; the exposed conditions differ between studies.
- Keep the code, plan, metadata and sessionInfo in the repository with dated commits.

## 6. Timeline (adjust for the holidays)

| Dates | Work |
|---|---|
| Dec 17 to 21 | Phase 1: feasibility check and go/no-go |
| Dec 22 to Jan 9 | Dataset A and B runs; ortholog table |
| Jan 10 to 24 | Cross-dataset comparison; read the results critically |
| Jan 25 to Feb 5 | Short methods note; update the research plan summary with what was actually done |
| Feb 5 | Target date for independent letters (confirm with Ms. Boniszyn) |
| Feb 19 | Response deadline |

## 7. Files

- `01_feasibility_check.R`: QC, differential expression, PCA, volcano, heatmap, detox/stress flags.
- `02_cross_dataset_comparison.R`: ortholog-based comparison of two datasets.
- `metadata_template.csv`: sample sheet to fill in.

Both scripts were tested on simulated data only. They have not been run on real bee data, so check column names and the first outputs carefully on the first real run.
