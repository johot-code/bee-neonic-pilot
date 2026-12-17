#!/usr/bin/env Rscript
# ============================================================================
# 01_feasibility_check.R
# Pilot analysis, step 1: differential expression for ONE public bee RNA-seq
# dataset (exposed vs control), with QC and a flag for detoxification and
# stress-response genes.
#
# Run from RStudio (edit the CONFIG block) or from a terminal:
#   Rscript 01_feasibility_check.R counts.csv metadata.csv annotation.csv outdir [batch_column]
# (annotation.csv, outdir and batch_column are optional; write none in place of
#  annotation.csv to skip it but still give an outdir or batch column)
#
# INPUT FILES
#   counts.csv     first column = gene ID, remaining columns = one per sample,
#                  raw integer read counts (NOT TPM/FPKM)
#   metadata.csv   one row per sample. Needs columns: sample, condition
#                  Optional extra column for batch/caste/colony (see batch_col)
#   annotation.csv OPTIONAL. Columns: gene_id, description
#                  (used only to flag detox / stress genes by keyword)
#
# OUTPUT (in outdir): QC tables, PCA, volcano, heatmap, full DE table,
# flagged detox/stress genes, and sessionInfo for the record.
# ============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(data.table)
})

# ----------------------------- CONFIG --------------------------------------
args <- commandArgs(trailingOnly = TRUE)
arg_or <- function(i, default) if (length(args) >= i && nzchar(args[i])) args[i] else default

CFG <- list(
  counts_file   = arg_or(1, "data/counts.csv"),
  meta_file     = arg_or(2, "data/metadata.csv"),
  annot_file    = sub("^(none|-|NA)$", "", arg_or(3, "")),   # "" or none = no annotation file
  out_dir       = arg_or(4, "results_dataset1"),
  condition_col = "condition",            # column in metadata with the groups
  control_level = "control",              # label of the control group
  batch_col     = arg_or(5, ""),          # e.g. "caste" or "colony"; "" = none
  min_count     = 10,                     # gene kept if >= min_count reads ...
  min_samples   = 3,                      # ... in at least this many samples
  padj_cutoff   = 0.05,
  lfc_cutoff    = 0                       # extra |log2FC| filter for "significant"
)

# Keywords used to FLAG candidate detoxification / stress-response genes.
# Edit freely. Flagging is by text match on the description, so check by hand.
FLAG_PATTERNS <- c(
  P450            = "cytochrome P450|\\bCYP[0-9]",
  GST             = "glutathione S-transferase|\\bGST",
  Esterase        = "carboxylesterase|esterase",
  UGT             = "UDP-glucosyl|UDP-glucuronosyl|\\bUGT",
  ABC_transporter = "ABC transporter|multidrug resistance",
  Heat_shock      = "heat shock|\\bHsp[0-9]",
  Oxidative       = "superoxide dismutase|catalase|peroxiredoxin|thioredoxin|glutathione peroxidase",
  nAChR           = "nicotinic acetylcholine receptor|\\bnAChR"
)
# ---------------------------------------------------------------------------

dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

# ---- 1. Read and check inputs ----------------------------------------------
log_msg("Reading counts:", CFG$counts_file)
cnt <- as.data.frame(fread(CFG$counts_file), check.names = FALSE)
if (ncol(cnt) < 3) stop("counts file needs a gene ID column plus at least 2 sample columns")
rownames(cnt) <- make.unique(as.character(cnt[[1]]))
cnt <- cnt[, -1, drop = FALSE]
non_num <- names(cnt)[!vapply(cnt, is.numeric, logical(1))]
if (length(non_num)) stop("non-numeric count columns: ", paste(non_num, collapse = ", "))
cnt <- as.matrix(cnt)
if (any(is.na(cnt))) stop("counts contain NA values")
if (any(cnt < 0)) stop("counts contain negative values (are these raw counts?)")
if (any(abs(cnt - round(cnt)) > 1e-6)) {
  warning("counts are not integers (TPM/FPKM/normalised?). DESeq2 needs RAW counts. Rounding to continue.")
}
storage.mode(cnt) <- "double"
cnt <- round(cnt)
mode(cnt) <- "integer"

meta <- as.data.frame(fread(CFG$meta_file), check.names = FALSE)
for (col in c("sample", CFG$condition_col)) {
  if (!col %in% names(meta)) stop("metadata is missing column: ", col)
}
if (nzchar(CFG$batch_col) && !CFG$batch_col %in% names(meta)) {
  stop("batch_col '", CFG$batch_col, "' not found in metadata")
}
rownames(meta) <- as.character(meta$sample)

only_counts <- setdiff(colnames(cnt), rownames(meta))
only_meta   <- setdiff(rownames(meta), colnames(cnt))
if (length(only_counts) || length(only_meta)) {
  stop("sample names do not match.\n  In counts only: ", paste(only_counts, collapse = ", "),
       "\n  In metadata only: ", paste(only_meta, collapse = ", "))
}
meta <- meta[colnames(cnt), , drop = FALSE]

meta[[CFG$condition_col]] <- as.factor(meta[[CFG$condition_col]])
lv <- levels(meta[[CFG$condition_col]])
if (length(lv) != 2) {
  stop("condition column has ", length(lv), " levels (", paste(lv, collapse = ", "),
       "). Subset the metadata/counts to ONE comparison (control vs one exposure) and rerun.")
}
if (!CFG$control_level %in% lv) {
  stop("control_level '", CFG$control_level, "' not among levels: ", paste(lv, collapse = ", "))
}
meta[[CFG$condition_col]] <- relevel(meta[[CFG$condition_col]], ref = CFG$control_level)
treat_level <- setdiff(lv, CFG$control_level)
tab <- table(meta[[CFG$condition_col]])
log_msg("Groups:", paste(names(tab), tab, sep = "=", collapse = ", "))
if (any(tab < 2)) stop("each group needs at least 2 replicates")
if (nzchar(CFG$batch_col)) meta[[CFG$batch_col]] <- as.factor(meta[[CFG$batch_col]])

# ---- 2. Library QC -----------------------------------------------------------
lib <- data.frame(sample = colnames(cnt),
                  group = meta[[CFG$condition_col]],
                  total_reads = colSums(cnt),
                  genes_detected = colSums(cnt > 0))
fwrite(lib, file.path(CFG$out_dir, "qc_library_summary.csv"))
log_msg("Library sizes (reads): min", min(lib$total_reads), " max", max(lib$total_reads))
if (max(lib$total_reads) / max(min(lib$total_reads), 1) > 5) {
  warning("library sizes differ by more than 5-fold; inspect qc_library_summary.csv")
}

# ---- 3. Filter and fit -------------------------------------------------------
keep <- rowSums(cnt >= CFG$min_count) >= min(CFG$min_samples, min(tab))
log_msg("Genes kept after filtering:", sum(keep), "of", nrow(cnt))
if (sum(keep) < 50) stop("fewer than 50 genes pass the filter; check that the counts are correct")
cnt_f <- cnt[keep, , drop = FALSE]

design_f <- if (nzchar(CFG$batch_col)) {
  as.formula(paste("~", CFG$batch_col, "+", CFG$condition_col))
} else {
  as.formula(paste("~", CFG$condition_col))
}
dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = design_f)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c(CFG$condition_col, treat_level, CFG$control_level),
               alpha = CFG$padj_cutoff)
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
res_df$significant <- !is.na(res_df$padj) & res_df$padj < CFG$padj_cutoff &
  abs(res_df$log2FoldChange) >= CFG$lfc_cutoff
res_df$direction <- ifelse(!res_df$significant, "ns",
                           ifelse(res_df$log2FoldChange > 0, "up", "down"))

n_up <- sum(res_df$direction == "up"); n_down <- sum(res_df$direction == "down")
log_msg(sprintf("Significant genes (padj < %.2f): %d up, %d down (%s vs %s)",
                CFG$padj_cutoff, n_up, n_down, treat_level, CFG$control_level))

# ---- 4. Annotation flag ------------------------------------------------------
if (nzchar(CFG$annot_file)) {
  ann <- as.data.frame(fread(CFG$annot_file), check.names = FALSE)
  if (!all(c("gene_id", "description") %in% names(ann))) {
    stop("annotation file needs columns gene_id and description")
  }
  ann <- ann[!duplicated(ann$gene_id), c("gene_id", "description")]
  res_df <- merge(res_df, ann, by = "gene_id", all.x = TRUE, sort = FALSE)
  res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
  res_df$flag <- ""
  for (nm in names(FLAG_PATTERNS)) {
    hit <- grepl(FLAG_PATTERNS[[nm]], res_df$description, ignore.case = TRUE, perl = TRUE)
    res_df$flag[hit] <- ifelse(nzchar(res_df$flag[hit]),
                               paste(res_df$flag[hit], nm, sep = ";"), nm)
  }
  flagged <- res_df[nzchar(res_df$flag), ]
  fwrite(flagged, file.path(CFG$out_dir, "flagged_detox_stress_genes.csv"))
  log_msg("Flagged detox/stress genes tested:", nrow(flagged),
          "| significant:", sum(flagged$significant))
  if (nrow(flagged) > 0) {
    # Is the flagged set enriched among significant genes? (Fisher exact test)
    tested <- res_df[!is.na(res_df$padj), ]
    m <- table(factor(nzchar(tested$flag), levels = c(TRUE, FALSE)),
               factor(tested$significant, levels = c(TRUE, FALSE)))
    ft <- fisher.test(m)
    log_msg(sprintf("Fisher test, flagged genes among significant: OR=%.2f, p=%.3g",
                    ft$estimate, ft$p.value))
    fwrite(data.frame(odds_ratio = unname(ft$estimate), p_value = ft$p.value,
                      flagged_significant = m[1, 1], flagged_not_significant = m[1, 2],
                      other_significant = m[2, 1], other_not_significant = m[2, 2]),
           file.path(CFG$out_dir, "flagged_enrichment_test.csv"))
  }
}

fwrite(res_df, file.path(CFG$out_dir, "differential_expression_all_genes.csv"))
fwrite(as.data.frame(counts(dds, normalized = TRUE)), file.path(CFG$out_dir, "normalized_counts.csv"),
       row.names = TRUE)

# ---- 5. Plots ----------------------------------------------------------------
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = CFG$condition_col, returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
p1 <- ggplot(pca, aes(PC1, PC2, colour = group, label = name)) +
  geom_point(size = 3) + geom_text(vjust = -0.8, size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       colour = CFG$condition_col, title = "Sample PCA (variance-stabilised counts)") +
  theme_bw()
ggsave(file.path(CFG$out_dir, "pca.png"), p1, width = 6.5, height = 5, dpi = 200)

vd <- res_df[!is.na(res_df$padj), ]
p2 <- ggplot(vd, aes(log2FoldChange, -log10(padj), colour = direction)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_colour_manual(values = c(up = "#c0392b", down = "#2e6da4", ns = "grey70")) +
  geom_hline(yintercept = -log10(CFG$padj_cutoff), linetype = "dashed") +
  labs(x = "log2 fold change", y = "-log10 adjusted p",
       title = paste(treat_level, "vs", CFG$control_level)) +
  theme_bw()
ggsave(file.path(CFG$out_dir, "volcano.png"), p2, width = 6.5, height = 5, dpi = 200)

top <- head(res_df$gene_id[!is.na(res_df$padj)], 50)
if (length(top) >= 2) {
  mat <- assay(vsd)[top, , drop = FALSE]
  mat <- mat - rowMeans(mat)
  ann_col <- data.frame(group = meta[[CFG$condition_col]], row.names = rownames(meta))
  png(file.path(CFG$out_dir, "heatmap_top50.png"), width = 1400, height = 1600, res = 200)
  pheatmap(mat, annotation_col = ann_col, show_rownames = length(top) <= 60,
           fontsize_row = 6, main = "Top genes by adjusted p-value")
  dev.off()
}

# ---- 6. Record ---------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
log_msg("Done. Results in:", normalizePath(CFG$out_dir))
