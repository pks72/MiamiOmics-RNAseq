#!/usr/bin/env Rscript
# Omnibus likelihood-ratio test: full design (from the fitted model) vs a reduced formula.
# Useful for "any difference across levels" questions (time courses, >2 groups).

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "DESeq2 likelihood-ratio test of the fitted design against a reduced formula.",
  option_list = list(
    make_option("--dds", help = "dds.rds written by deseq2_fit.R"),
    make_option("--reduced", default = "~ 1", help = "Reduced formula, nested in the full design [default '%default']"),
    make_option("--alpha", type = "double", default = 0.05, help = "FDR threshold [default %default]"),
    make_option("--process_name", default = "DESEQ2_LRT", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))
if (is_unset(opts$dds)) die("--dds is required")
suppressPackageStartupMessages(library(DESeq2))

dds <- readRDS(opts$dds)
reduced <- stats::as.formula(opts$reduced)
full_terms <- attr(stats::terms(design(dds)), "term.labels")
extra <- setdiff(attr(stats::terms(reduced), "term.labels"), full_terms)
if (length(extra)) die("reduced formula has terms not in the full design: ", paste(extra, collapse = ", "))

dds_lrt <- tryCatch(DESeq(dds, test = "LRT", reduced = reduced, quiet = TRUE), error = function(e) {
  # Same fallback as deseq2_fit.R: keep the size factors and gene-wise dispersions already in the model.
  log_msg("DESeq(test = 'LRT') failed (", conditionMessage(e), "); reusing the fitted dispersions")
  nbinomLRT(dds, reduced = reduced, quiet = TRUE)
})
res <- results(dds_lrt, alpha = opts$alpha)
out <- data.frame(gene_id = rownames(res), gene_name = mcols(dds)$gene_name[match(rownames(res), rownames(dds))],
                  baseMean = res$baseMean, LRT_stat = res$stat, pvalue = res$pvalue, padj = res$padj)
out <- out[order(out$pvalue, na.last = TRUE), ]
write_tsv(out, "lrt_results.tsv")
write_tsv(out[!is.na(out$padj) & out$padj < opts$alpha, ], "lrt_significant.tsv")
write_tsv(data.frame(test = "LRT", full_model = paste(deparse(design(dds)), collapse = ""), reduced_model = opts$reduced,
                     n_tested = sum(!is.na(out$pvalue)), n_padj = sum(!is.na(out$padj) & out$padj < opts$alpha), alpha = opts$alpha),
          "lrt_summary.tsv")
write_versions(opts$process_name, c("DESeq2"))
log_msg("LRT complete: ", sum(!is.na(out$padj) & out$padj < opts$alpha), " genes with padj < ", opts$alpha)
