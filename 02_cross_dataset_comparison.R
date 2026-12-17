#!/usr/bin/env Rscript
# ============================================================================
# 02_cross_dataset_comparison.R
# Pilot analysis, step 2: do the genes that respond to a neonicotinoid in
# dataset A also respond (in the same direction) in dataset B?
#
# Run after 01_feasibility_check.R has been run once per dataset.
#   Rscript 02_cross_dataset_comparison.R de_A.csv de_B.csv orthologs.csv outdir
#
# INPUT FILES
#   de_A.csv, de_B.csv  the file "differential_expression_all_genes.csv" written
#                       by script 01 for each dataset
#   orthologs.csv       columns: gene_A, gene_B   (one-to-one orthologs between
#                       the two species/annotations; build with reciprocal best
#                       BLAST, OrthoDB or OrthoFinder, and keep ONE-TO-ONE only)
#
# QUESTION ANSWERED
#   Among one-to-one orthologs tested in both datasets: is the log2 fold change
#   correlated? Do significant genes overlap more than chance? Which genes
#   (especially flagged detox/stress genes) respond consistently?
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
arg_or <- function(i, default) if (length(args) >= i && nzchar(args[i])) args[i] else default

CFG <- list(
  de_a      = arg_or(1, "results_dataset1/differential_expression_all_genes.csv"),
  de_b      = arg_or(2, "results_dataset2/differential_expression_all_genes.csv"),
  orthologs = arg_or(3, "data/orthologs.csv"),
  out_dir   = arg_or(4, "results_comparison"),
  label_a   = "Dataset A",
  label_b   = "Dataset B",
  padj_cutoff = 0.05
)

dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

need <- function(df, cols, what) {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(what, " is missing columns: ", paste(miss, collapse = ", "))
}

a <- as.data.frame(fread(CFG$de_a)); need(a, c("gene_id", "log2FoldChange", "padj"), "de_A")
b <- as.data.frame(fread(CFG$de_b)); need(b, c("gene_id", "log2FoldChange", "padj"), "de_B")
o <- as.data.frame(fread(CFG$orthologs)); need(o, c("gene_A", "gene_B"), "orthologs")

# Keep strictly one-to-one pairs only; many-to-many pairs would double count.
o <- unique(o[, c("gene_A", "gene_B")])
dupA <- o$gene_A[duplicated(o$gene_A)]; dupB <- o$gene_B[duplicated(o$gene_B)]
n_before <- nrow(o)
o <- o[!(o$gene_A %in% dupA) & !(o$gene_B %in% dupB), ]
log_msg("Ortholog pairs:", n_before, "->", nrow(o), "after keeping one-to-one only")
if (nrow(o) < 100) warning("fewer than 100 one-to-one orthologs; results will be weak")

keep_a <- c("gene_id", "log2FoldChange", "padj", "significant", "description", "flag")
a <- a[, intersect(keep_a, names(a)), drop = FALSE]
b <- b[, intersect(keep_a, names(b)), drop = FALSE]
names(a) <- ifelse(names(a) == "gene_id", "gene_A", paste0(names(a), "_A"))
names(b) <- ifelse(names(b) == "gene_id", "gene_B", paste0(names(b), "_B"))

m <- merge(merge(o, a, by = "gene_A"), b, by = "gene_B")
m <- m[!is.na(m$padj_A) & !is.na(m$padj_B), ]
log_msg("Orthologs tested in BOTH datasets:", nrow(m))
if (nrow(m) < 50) stop("fewer than 50 orthologs tested in both datasets; check gene IDs match the DE tables")

m$sig_A <- m$padj_A < CFG$padj_cutoff
m$sig_B <- m$padj_B < CFG$padj_cutoff
m$consistent_direction <- sign(m$log2FoldChange_A) == sign(m$log2FoldChange_B)
m$consistent_sig <- m$sig_A & m$sig_B & m$consistent_direction

# ---- Statistics --------------------------------------------------------------
sp <- cor.test(m$log2FoldChange_A, m$log2FoldChange_B, method = "spearman", exact = FALSE)
tab <- table(factor(m$sig_A, levels = c(TRUE, FALSE)), factor(m$sig_B, levels = c(TRUE, FALSE)))
ft <- fisher.test(tab)
both_sig <- m[m$sig_A & m$sig_B, ]
agree_rate <- if (nrow(both_sig)) mean(both_sig$consistent_direction) else NA_real_
binom_p <- if (nrow(both_sig)) binom.test(sum(both_sig$consistent_direction), nrow(both_sig), 0.5)$p.value else NA_real_

summary_df <- data.frame(
  metric = c("orthologs_tested_in_both", "spearman_rho_log2FC", "spearman_p",
             "significant_in_A", "significant_in_B", "significant_in_both",
             "overlap_odds_ratio", "overlap_fisher_p",
             "same_direction_among_both_significant", "same_direction_binomial_p",
             "genes_significant_in_both_same_direction"),
  value = c(nrow(m), unname(sp$estimate), sp$p.value,
            sum(m$sig_A), sum(m$sig_B), nrow(both_sig),
            unname(ft$estimate), ft$p.value,
            agree_rate, binom_p, sum(m$consistent_sig))
)
fwrite(summary_df, file.path(CFG$out_dir, "comparison_summary.csv"))
print(summary_df, row.names = FALSE)

consistent <- m[m$consistent_sig, ]
consistent <- consistent[order(pmax(consistent$padj_A, consistent$padj_B)), ]
fwrite(consistent, file.path(CFG$out_dir, "consistent_candidate_markers.csv"))
fwrite(m, file.path(CFG$out_dir, "ortholog_merged_table.csv"))
log_msg("Candidate markers significant in both and same direction:", nrow(consistent))

# ---- Plot --------------------------------------------------------------------
m$class <- ifelse(m$consistent_sig, "significant in both, same direction",
                  ifelse(m$sig_A | m$sig_B, "significant in one", "not significant"))
p <- ggplot(m, aes(log2FoldChange_A, log2FoldChange_B, colour = class)) +
  geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(alpha = 0.6, size = 1) +
  scale_colour_manual(values = c("significant in both, same direction" = "#c0392b",
                                 "significant in one" = "#e6a23c",
                                 "not significant" = "grey70")) +
  labs(x = paste("log2 fold change,", CFG$label_a), y = paste("log2 fold change,", CFG$label_b),
       title = sprintf("Orthologs: Spearman rho = %.2f (n = %d)", sp$estimate, nrow(m)),
       colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(CFG$out_dir, "ortholog_logfc_scatter.png"), p, width = 7, height = 6, dpi = 200)

writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
log_msg("Done. Results in:", normalizePath(CFG$out_dir))
