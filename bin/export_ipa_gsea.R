#!/usr/bin/env Rscript
# Write analysis-ready exports for one contrast:
#   <id>.ipa_unfiltered.txt  all tested genes (QIAGEN IPA "Core Analysis" upload; set cut-offs in IPA)
#   <id>.ipa_filtered.txt    genes passing padj/|log2FC| cut-offs (for tools without cut-off settings)
#   <id>.rnk                 pre-ranked list for GSEA (Broad GSEA desktop, fgsea, WebGestalt)
# IPA tables carry both a gene symbol and the original gene ID so either can be mapped.

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "IPA-ready (filtered + unfiltered) and GSEA .rnk exports from a DESeq2 results table.",
  option_list = list(
    make_option("--results", help = "<id>.deseq2_results.tsv from deseq2_contrast.R"),
    make_option("--id", help = "Contrast ID (file prefix)"),
    make_option("--lfc_column", default = "log2FoldChange", help = "Fold-change column for IPA: log2FoldChange or log2FoldChange_shrunk [default %default]"),
    make_option("--alpha", type = "double", default = 0.05, help = "padj cut-off for the filtered IPA list [default %default]"),
    make_option("--lfc_threshold", type = "double", default = 1, help = "|log2FC| cut-off for the filtered IPA list [default %default]"),
    make_option("--rank_metric", default = "signed_logp", help = "signed_logp = sign(log2FC) * -log10(p); stat = Wald statistic; lfc_shrunk [default %default]"),
    make_option("--rank_id", default = "gene_name", help = "Identifier in the .rnk file: gene_name or gene_id [default %default]"),
    make_option("--process_name", default = "EXPORT_IPA_GSEA", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))
for (req in c("results", "id")) if (is_unset(opts[[req]])) die("--", req, " is required")

res <- read_table_auto(opts$results)
if (!opts$lfc_column %in% names(res)) die("column '", opts$lfc_column, "' not in ", opts$results)
if (!opts$rank_id %in% c("gene_name", "gene_id")) die("--rank_id must be gene_name or gene_id")
res <- res[!is.na(res$pvalue) & is.finite(res[[opts$lfc_column]]), ]

# One row per symbol (IPA rejects duplicate IDs): keep the most significant entry.
ipa <- data.frame(gene_symbol = res$gene_name, gene_id = res$gene_id, log2FC = res[[opts$lfc_column]],
                  pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE)
ipa <- ipa[order(ipa$pvalue), ]
n_dup <- sum(duplicated(ipa$gene_symbol))
ipa <- ipa[!duplicated(ipa$gene_symbol), ]
if (n_dup) log_msg("Removed ", n_dup, " duplicate symbols (kept lowest p-value)")
filt <- ipa[!is.na(ipa$padj) & ipa$padj < opts$alpha & abs(ipa$log2FC) >= opts$lfc_threshold, ]
write_tsv(ipa, paste0(opts$id, ".ipa_unfiltered.txt"))
write_tsv(filt, paste0(opts$id, ".ipa_filtered.txt"))

score <- rank_score(res, opts$rank_metric)
rnk <- data.frame(id = res[[opts$rank_id]], score = score, stringsAsFactors = FALSE)
rnk <- rnk[!is.na(rnk$id) & rnk$id != "" & is.finite(rnk$score), ]
rnk <- rnk[order(abs(rnk$score), decreasing = TRUE), ]
rnk <- rnk[!duplicated(rnk$id), ]
rnk <- rnk[order(rnk$score, decreasing = TRUE), ]
utils::write.table(rnk, paste0(opts$id, ".rnk"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write_tsv(data.frame(contrast = opts$id, ipa_unfiltered = nrow(ipa), ipa_filtered = nrow(filt), rnk_genes = nrow(rnk),
                     lfc_column = opts$lfc_column, rank_metric = opts$rank_metric, rank_id = opts$rank_id),
          paste0(opts$id, ".export_summary.tsv"))
write_versions(opts$process_name, character(0))
log_msg(opts$id, ": IPA unfiltered ", nrow(ipa), ", filtered ", nrow(filt), "; .rnk ", nrow(rnk), " genes")
