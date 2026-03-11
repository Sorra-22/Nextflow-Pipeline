#!/usr/bin/env Rscript
# =============================================================================
# run_deseq2.R
# Differential expression analysis using DESeq2 + tximport (Salmon output)
#
# Usage (called by Nextflow DE_DESEQ2 process):
#   Rscript run_deseq2.R \
#       --samples     samplesheet.csv \
#       --quant_dirs  "sample1,sample2,sample3,..." \
#       [--gtf        annotation.gtf] \
#       --outdir      .
#
# Outputs:
#   deseq2_results.csv      - DE results (all contrasts vs reference)
#   normalized_counts.csv   - DESeq2 size-factor-normalised counts
#   pca.png                 - PCA of variance-stabilised data
#   volcano.png             - Volcano plot (first contrast)
#   sessionInfo.txt         - R session info for reproducibility
# =============================================================================

suppressPackageStartupMessages({
    library(optparse)
    library(tximport)
    library(DESeq2)
    library(ggplot2)
    library(ggrepel)
    library(RColorBrewer)
})

# ─── CLI args ─────────────────────────────────────────────────────────────────
option_list <- list(
    make_option("--samples",    type = "character", help = "Path to samplesheet CSV"),
    make_option("--quant_dirs", type = "character", help = "Comma-separated Salmon quant directory names"),
    make_option("--gtf",        type = "character", default = NULL,
                help = "Optional GTF for tx→gene mapping (enables gene-level DE)"),
    make_option("--outdir",     type = "character", default = ".",
                help = "Output directory [default: current dir]")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$samples) || is.null(opt$quant_dirs)) {
    stop("--samples and --quant_dirs are required", call. = FALSE)
}

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

message("[DESeq2] Reading samplesheet: ", opt$samples)
samples <- read.csv(opt$samples, stringsAsFactors = FALSE, strip.white = TRUE)

required_cols <- c("sample", "condition")
missing <- setdiff(required_cols, colnames(samples))
if (length(missing) > 0) {
    stop("Samplesheet missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
}

# ─── Locate quant.sf files ───────────────────────────────────────────────────
# Nextflow stages quant dirs into the work directory; names match sample names
quant_dirs <- strsplit(opt$quant_dirs, ",")[[1]]
quant_dirs <- trimws(quant_dirs)

# Build named vector: sample → path to quant.sf
quant_files <- setNames(
    file.path(quant_dirs, "quant.sf"),
    basename(quant_dirs)
)

# Restrict to samples present in the samplesheet (in order)
quant_files <- quant_files[samples$sample]

missing_files <- quant_files[!file.exists(quant_files)]
if (length(missing_files) > 0) {
    stop("quant.sf not found for: ", paste(names(missing_files), collapse = ", "), call. = FALSE)
}

message("[DESeq2] Found ", length(quant_files), " quant.sf files")

# ─── tximport ─────────────────────────────────────────────────────────────────
if (!is.null(opt$gtf) && file.exists(opt$gtf)) {
    message("[DESeq2] Building tx2gene mapping from GTF: ", opt$gtf)
    suppressPackageStartupMessages(library(GenomicFeatures))
    txdb     <- makeTxDbFromGFF(opt$gtf, format = "GTF")
    k        <- keys(txdb, keytype = "TXNAME")
    tx2gene  <- AnnotationDbi::select(txdb, keys = k,
                                      columns = "GENEID", keytype = "TXNAME")
    txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)
    message("[DESeq2] Gene-level summarisation complete")
} else {
    if (!is.null(opt$gtf)) {
        message("[DESeq2] WARNING: GTF not found at '", opt$gtf, "' — using transcript-level counts")
    } else {
        message("[DESeq2] No GTF provided — using transcript-level counts (txOut = TRUE)")
    }
    txi <- tximport(quant_files, type = "salmon", txOut = TRUE)
}

# ─── DESeq2 ──────────────────────────────────────────────────────────────────
message("[DESeq2] Building DESeqDataSet")

coldata <- data.frame(
    condition = factor(samples$condition),
    row.names = samples$sample
)

# Reference: first level alphabetically (override with relevel if needed)
ref_level          <- levels(coldata$condition)[1]
coldata$condition  <- relevel(coldata$condition, ref = ref_level)

dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~condition)

# Pre-filter: keep features with ≥ 10 reads across all samples
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]
message("[DESeq2] Kept ", nrow(dds), " features after pre-filtering")

message("[DESeq2] Running DESeq2 …")
dds <- DESeq(dds)

# ─── Normalised counts ────────────────────────────────────────────────────────
norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
write.csv(norm_counts,
          file = file.path(opt$outdir, "normalized_counts.csv"),
          quote = FALSE)
message("[DESeq2] Wrote normalized_counts.csv")

# ─── DE results (all contrasts vs reference) ─────────────────────────────────
other_levels <- setdiff(levels(coldata$condition), ref_level)

if (length(other_levels) == 0) {
    stop("Only one condition level found; cannot run differential expression.", call. = FALSE)
}

results_list <- lapply(other_levels, function(lvl) {
    res <- results(dds,
                   contrast = c("condition", lvl, ref_level),
                   alpha    = 0.05)
    res_df             <- as.data.frame(res)
    res_df$feature     <- rownames(res_df)
    res_df$comparison  <- paste0(lvl, "_vs_", ref_level)
    res_df[, c("feature", "comparison",
               "baseMean", "log2FoldChange", "lfcSE",
               "stat", "pvalue", "padj")]
})

results_df <- do.call(rbind, results_list)
write.csv(results_df,
          file  = file.path(opt$outdir, "deseq2_results.csv"),
          row.names = FALSE, quote = FALSE)
message("[DESeq2] Wrote deseq2_results.csv  (", nrow(results_df), " rows)")

# ─── PCA plot ─────────────────────────────────────────────────────────────────
message("[DESeq2] Generating PCA plot …")
vsd      <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(PC1, PC2, colour = condition, label = name)) +
    geom_point(size = 3) +
    geom_text_repel(size = 3, max.overlaps = 20) +
    xlab(paste0("PC1: ", pct_var[1], "% variance")) +
    ylab(paste0("PC2: ", pct_var[2], "% variance")) +
    scale_colour_brewer(palette = "Set1") +
    theme_bw(base_size = 12) +
    ggtitle("PCA of variance-stabilised counts")

ggsave(file.path(opt$outdir, "pca.png"),
       plot   = pca_plot,
       width  = 7,
       height = 5,
       dpi    = 150)
message("[DESeq2] Wrote pca.png")

# ─── Volcano plot (first contrast) ───────────────────────────────────────────
message("[DESeq2] Generating volcano plot …")
volcano_data <- results_list[[1]]
volcano_data$significance <- ifelse(
    !is.na(volcano_data$padj) &
        volcano_data$padj < 0.05 &
        abs(volcano_data$log2FoldChange) >= 1,
    "Significant (|LFC|≥1, FDR<0.05)",
    "Not significant"
)

top_labels <- head(
    volcano_data[
        !is.na(volcano_data$padj) &
            volcano_data$significance != "Not significant",
    ],
    20
)

volcano_plot <- ggplot(volcano_data,
                       aes(log2FoldChange, -log10(pvalue), colour = significance)) +
    geom_point(alpha = 0.4, size = 1) +
    geom_text_repel(data    = top_labels,
                    aes(label = feature),
                    size    = 2.5,
                    max.overlaps = 15) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = c("grey60", "firebrick")) +
    labs(
        title  = paste0("Volcano: ", other_levels[1], " vs ", ref_level),
        x      = expression(log[2]~"Fold Change"),
        y      = expression(-log[10]~"(p-value)"),
        colour = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")

ggsave(file.path(opt$outdir, "volcano.png"),
       plot   = volcano_plot,
       width  = 7,
       height = 5,
       dpi    = 150)
message("[DESeq2] Wrote volcano.png")

# ─── Session info ─────────────────────────────────────────────────────────────
sink(file.path(opt$outdir, "sessionInfo.txt"))
sessionInfo()
sink()
message("[DESeq2] Wrote sessionInfo.txt")

message("[DESeq2] Done.")
