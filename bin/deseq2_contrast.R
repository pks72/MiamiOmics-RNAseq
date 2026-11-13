#!/usr/bin/env Rscript
# Extract one Wald contrast from a fitted DESeq2 model: full results table, significant genes,
# log2 fold-change shrinkage, volcano and MA plots, and a one-line summary.

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "Per-contrast DESeq2 results, LFC shrinkage, volcano and MA plots.",
  option_list = list(
    make_option("--dds", help = "dds.rds written by deseq2_fit.R"),
    make_option("--id", help = "Contrast ID (used as file prefix)"),
    make_option("--variable", help = "Metadata column of the contrast"),
    make_option("--target", help = "Level in the numerator (positive log2FC = higher in target)"),
    make_option("--reference", help = "Level in the denominator"),
    make_option("--alpha", type = "double", default = 0.05, help = "FDR threshold [default %default]"),
    make_option("--lfc_threshold", type = "double", default = 1, help = "|log2FC| threshold for significance calls [default %default]"),
    make_option("--shrink", default = "apeglm", help = "LFC shrinkage: apeglm, ashr, normal or none [default %default]"),
    make_option("--n_labels", type = "integer", default = 10L, help = "Genes labelled on the volcano plot [default %default]"),
    make_option("--process_name", default = "DESEQ2_CONTRAST", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))
for (req in c("dds", "id", "variable", "target", "reference")) if (is_unset(opts[[req]])) die("--", req, " is required")

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

dds <- readRDS(opts$dds)
v <- opts$variable
if (!v %in% names(colData(dds))) die("variable '", v, "' not in the model")
res <- results(dds, contrast = c(v, opts$target, opts$reference), alpha = opts$alpha)

# ---- LFC shrinkage -------------------------------------------------------------------
# apeglm needs a model coefficient, so re-level the factor to the reference and refit the
# Wald test (dispersions and size factors are reused) when the coefficient is not present.
shrink_used <- "none"
lfc_shrunk <- res$log2FoldChange
if (opts$shrink != "none") {
  coef_of <- function(d, num, den) {
    want <- c(paste(v, num, "vs", den, sep = "_"), make.names(paste(v, num, "vs", den, sep = "_")))
    intersect(want, resultsNames(d))[1]
  }
  shr <- tryCatch({
    if (opts$shrink == "apeglm") {
      # Use the model's own coefficient when it exists (negated if the contrast is reversed), so the
      # shrunken LFC does not depend on which level the user calls "reference"; otherwise re-level.
      d2 <- dds
      sgn <- 1
      cf <- coef_of(d2, opts$target, opts$reference)
      if (is.na(cf) && !is.na(coef_of(d2, opts$reference, opts$target))) {
        cf <- coef_of(d2, opts$reference, opts$target)
        sgn <- -1
      }
      if (is.na(cf)) {
        d2[[v]] <- stats::relevel(d2[[v]], ref = opts$reference)
        d2 <- nbinomWaldTest(d2, quiet = TRUE)
        cf <- coef_of(d2, opts$target, opts$reference)
      }
      if (is.na(cf)) stop("coefficient not found after re-levelling")
      s <- lfcShrink(d2, coef = cf, type = "apeglm", quiet = TRUE)
      sgn * s[rownames(res), "log2FoldChange"]
    } else {
      lfcShrink(dds, contrast = c(v, opts$target, opts$reference), res = res, type = opts$shrink, quiet = TRUE)$log2FoldChange
    }
  }, error = function(e) { log_msg("Shrinkage '", opts$shrink, "' failed: ", conditionMessage(e), "; reporting unshrunken LFC"); NULL })
  if (!is.null(shr)) { lfc_shrunk <- shr; shrink_used <- opts$shrink }
}

# ---- Tables -------------------------------------------------------------------------
tab <- data.frame(
  gene_id = rownames(res),
  gene_name = mcols(dds)$gene_name[match(rownames(res), rownames(dds))] %||% rownames(res),
  baseMean = res$baseMean,
  log2FoldChange = res$log2FoldChange,
  lfcSE = res$lfcSE,
  stat = res$stat,
  pvalue = res$pvalue,
  padj = res$padj,
  log2FoldChange_shrunk = lfc_shrunk,
  stringsAsFactors = FALSE)
sig <- !is.na(tab$padj) & tab$padj < opts$alpha & abs(tab$log2FoldChange) >= opts$lfc_threshold
tab$direction <- ifelse(sig & tab$log2FoldChange > 0, "up", ifelse(sig & tab$log2FoldChange < 0, "down", "ns"))
tab <- tab[order(tab$pvalue, na.last = TRUE), ]
write_tsv(tab, paste0(opts$id, ".deseq2_results.tsv"))
write_tsv(tab[tab$direction != "ns", ], paste0(opts$id, ".deseq2_significant.tsv"))

summary_tab <- data.frame(
  contrast = opts$id, variable = v, target = opts$target, reference = opts$reference,
  n_tested = sum(!is.na(tab$pvalue)), n_padj = sum(!is.na(tab$padj) & tab$padj < opts$alpha),
  n_up = sum(tab$direction == "up"), n_down = sum(tab$direction == "down"),
  alpha = opts$alpha, lfc_threshold = opts$lfc_threshold, shrinkage = shrink_used)
write_tsv(summary_tab, paste0(opts$id, ".summary.tsv"))
log_msg(opts$id, ": ", summary_tab$n_up, " up, ", summary_tab$n_down, " down (padj < ", opts$alpha, ", |log2FC| >= ", opts$lfc_threshold, ")")

# ---- Plots --------------------------------------------------------------------------
cols <- c(up = "#b2182b", down = "#2166ac", ns = "grey70")
pd <- tab[!is.na(tab$pvalue), ]
pd$neglog10p <- -log10(pmax(pd$pvalue, .Machine$double.xmin))
lab <- head(pd[pd$direction != "ns", ][order(pd$padj[pd$direction != "ns"]), ], opts$n_labels)
text_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(data = lab, aes(label = gene_name), size = 3, max.overlaps = 50, show.legend = FALSE)
} else {
  geom_text(data = lab, aes(label = gene_name), size = 3, vjust = -0.6, show.legend = FALSE)
}
p <- ggplot(pd, aes(log2FoldChange, neglog10p, colour = direction)) +
  geom_point(size = 1, alpha = 0.7) + text_layer +
  geom_vline(xintercept = c(-1, 1) * opts$lfc_threshold, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = cols, drop = FALSE) +
  labs(title = sprintf("%s: %s vs %s", opts$id, opts$target, opts$reference),
       subtitle = sprintf("up %d, down %d (padj < %g, |log2FC| >= %g)", summary_tab$n_up, summary_tab$n_down, opts$alpha, opts$lfc_threshold),
       x = "log2 fold change", y = "-log10 p-value") +
  theme_bw(base_size = 11)
save_plot(p, paste0(opts$id, ".volcano"), 6.5, 5.5)

p <- ggplot(pd, aes(log10(baseMean + 1), log2FoldChange_shrunk, colour = direction)) +
  geom_point(size = 1, alpha = 0.7) + geom_hline(yintercept = 0, colour = "grey30") +
  scale_colour_manual(values = cols, drop = FALSE) +
  labs(title = sprintf("%s: MA plot", opts$id), subtitle = sprintf("LFC shrinkage: %s", shrink_used),
       x = "log10 mean normalized count", y = "log2 fold change") +
  theme_bw(base_size = 11)
save_plot(p, paste0(opts$id, ".ma"), 6.5, 5)

write_versions(opts$process_name, c("DESeq2", "ggplot2", "apeglm", "ashr", "ggrepel"))
