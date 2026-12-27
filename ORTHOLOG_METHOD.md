# Ortholog table: B. terrestris (dataset A) to B. impatiens (dataset B)

Built on December 19, 2026, before any Phase 2 comparison was run.
File: `orthologs_Bter_Bimp.csv` (columns gene_A, gene_B, bitscores, pident). SHA-256 starts af3faee6908cd5aa.

Why this method: NCBI's gene ortholog table (gene_orthologs.gz) lists orthologs to Drosophila and Apis mellifera only, with no direct B. terrestris to B. impatiens pairs.

Method:
1. Proteins and annotation from NCBI RefSeq: B. terrestris GCF_000214255.1 (Bter_1.0, the assembly behind dataset A's gene IDs) and B. impatiens GCF_000188095.3 (BIMP_2.2, the genome used by the dataset B authors).
2. One protein per gene: the longest protein sequence of each NCBI GeneID (GeneID read from the GFF CDS lines).
3. diamond version 2.2.9, blastp both ways, e-value <= 1e-10, up to 5 hits per query.
4. Hits kept when query coverage and subject coverage are both at least 50%.
5. Each gene's best hit by bit score in the other species; a pair is kept only when each gene is the other's best hit (reciprocal best hit).
Result: 9,645 one-to-one pairs. Gene names are "LOC" plus the NCBI GeneID, matching the tables of both studies.
Limits: reciprocal best hit misses ortholog groups with duplications, and genes with no match are dropped. Genes in the published tables that have a named symbol and no LOC ID would not be matched (none were found in tables S2 and S3).
Coverage: 786 of 869 genes (0.7 ppb) and 1,298 of 1,433 genes (7.0 ppb) in the published dataset B tables have an ortholog; 8,436 of the 9,644 genes tested in the worker clothianidin run have one.

Implementation note for `03_compare_with_published_B.py`: Test 2 is a Fisher exact test of the overlap between genes significant in A (any direction) and genes significant in B, within the universe; the count of overlapping genes with the same direction is reported beside it, and the candidate markers are the overlapping genes with the same direction. Test 1 covers the direction question separately.
