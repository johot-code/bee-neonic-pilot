#!/usr/bin/env python3
"""
03_compare_with_published_B.py   (written December 19, 2026, before any run on real data)

Phase 2 comparison, as fixed in ANALYSIS_PLAN_ADDENDUM_2026-12-19.md.
Compares one dataset-A differential expression table (B. terrestris, produced by
01_feasibility_check.R) with one published dataset-B table (B. impatiens,
Martin-Blazquez et al. 2023, Table S2 or S3: significant genes only).

Usage:
  python 03_compare_with_published_B.py A_de.csv B_table.xlsx orthologs.csv outprefix [alpha]

A_de.csv    differential_expression_all_genes.csv  (columns gene_id, log2FoldChange, padj)
B_table     Excel file; header row is row 2: Gene ID, log2FoldChange, padj, Annotation
orthologs   orthologs.csv  (columns gene_A, gene_B), one-to-one pairs
alpha       significance threshold for the two tests (default 0.0125 = 0.05 / 4 comparisons)

What it computes (only these):
  Universe U      one-to-one orthologs whose A gene has a non-missing padj in table A.
                  (B's own tested set is not published; U is an approximation.)
  B_sig           all genes listed in table B (they are the significant ones, FDR < 0.05).
  Test 1          among B_sig genes in U: share whose log2FC has the same sign in A.
                  Two-sided exact binomial test against 0.5. Uses A's fold change whether
                  or not the gene is significant in A.
  Test 2          overlap of A_sig (padj < 0.05) and B_sig within U. Fisher's exact test
                  on the 2x2 table (A_sig yes/no x B_sig yes/no). The number of overlapping
                  genes with the same direction is reported next to it.
  Candidates      genes significant in both, same direction ("candidate markers").
All counts are printed as computed. Nothing else is tested.
"""
import sys
import pandas as pd
import numpy as np
from scipy import stats


def main(a_file, b_file, orth_file, prefix, alpha=0.0125):
    A = pd.read_csv(a_file)
    need = {"gene_id", "log2FoldChange", "padj"}
    if not need <= set(A.columns):
        sys.exit(f"table A is missing columns: {sorted(need - set(A.columns))}")
    B = pd.read_excel(b_file, header=1) if b_file.endswith(("xlsx", "xls")) else pd.read_csv(b_file)
    need = {"Gene ID", "log2FoldChange", "padj"}
    if not need <= set(B.columns):
        sys.exit(f"table B is missing columns: {sorted(need - set(B.columns))}")
    O = pd.read_csv(orth_file)
    if O.gene_A.duplicated().any() or O.gene_B.duplicated().any():
        sys.exit("orthologs are not one-to-one")

    A = A.rename(columns={"gene_id": "gene_A", "log2FoldChange": "lfc_A", "padj": "padj_A"})[["gene_A", "lfc_A", "padj_A"]]
    B = B.rename(columns={"Gene ID": "gene_B", "log2FoldChange": "lfc_B", "padj": "padj_B"})[["gene_B", "lfc_B", "padj_B"]]
    B["gene_B"] = B["gene_B"].astype(str)
    if (B["padj_B"] >= 0.05).any():
        print("note: table B lists genes with padj >= 0.05; only padj < 0.05 are used as B_sig")
    B = B[B["padj_B"] < 0.05]

    U = O.merge(A, on="gene_A")
    U = U[U["padj_A"].notna() & U["lfc_A"].notna()].copy()
    U = U.merge(B, on="gene_B", how="left")
    U["B_sig"] = U["lfc_B"].notna()
    U["A_sig"] = U["padj_A"] < 0.05
    n_U = len(U)
    print(f"universe (one-to-one orthologs tested in A): {n_U}")
    print(f"B significant genes in universe: {int(U.B_sig.sum())} of {len(B)} listed in table B")
    print(f"A significant genes in universe: {int(U.A_sig.sum())}")

    both = U[U.B_sig]
    same = np.sign(both.lfc_A) == np.sign(both.lfc_B)
    k, n = int(same.sum()), len(both)
    p1 = stats.binomtest(k, n, 0.5).pvalue if n else np.nan
    print(f"Test 1: same direction in A for {k} of {n} B-significant genes ({k/n:.3f}); binomial p = {p1:.3g}")

    tab = pd.crosstab(U.A_sig, U.B_sig).reindex(index=[True, False], columns=[True, False], fill_value=0)
    odds, p2 = stats.fisher_exact(tab.values)
    ov = U[U.A_sig & U.B_sig]
    ov_same = ov[np.sign(ov.lfc_A) == np.sign(ov.lfc_B)]
    print(f"Test 2: overlap A_sig and B_sig = {len(ov)}; same direction = {len(ov_same)}; "
          f"Fisher odds ratio = {odds:.3g}, p = {p2:.3g}")
    print(f"threshold for these tests: {alpha}; Test 1 {'<' if p1 < alpha else '>='} alpha; "
          f"Test 2 {'<' if p2 < alpha else '>='} alpha")

    ov_same.sort_values("padj_A").to_csv(f"{prefix}_candidate_markers.csv", index=False)
    U.to_csv(f"{prefix}_universe_merged.csv", index=False)
    pd.DataFrame([{
        "A_file": a_file, "B_file": b_file, "universe": n_U, "A_sig": int(U.A_sig.sum()),
        "B_sig_in_universe": int(U.B_sig.sum()), "test1_same_direction": k, "test1_n": n,
        "test1_p": p1, "overlap": len(ov), "overlap_same_direction": len(ov_same),
        "fisher_odds_ratio": odds, "fisher_p": p2, "alpha": alpha,
    }]).to_csv(f"{prefix}_summary.csv", index=False)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]) if len(sys.argv) > 5 else 0.0125)
