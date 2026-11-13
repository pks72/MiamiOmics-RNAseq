#!/usr/bin/env Rscript
# Assemble a single self-contained HTML summary (figures embedded as base64) from the
# DESeq2 / export / enrichment outputs staged in --input_dir. No pandoc or rmarkdown needed.

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "Build a self-contained HTML summary report of a MiamiOmics-RNAseq run.",
  option_list = list(
    make_option("--input_dir", default = ".", help = "Directory holding pipeline outputs [default %default]"),
    make_option("--output", default = "rnaseq_report.html", help = "HTML file to write [default %default]"),
    make_option("--title", default = "MiamiOmics-RNAseq summary report", help = "Report title"),
    make_option("--version", default = "", help = "Pipeline version string"),
    make_option("--process_name", default = "REPORT", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))

d <- opts$input_dir
f <- function(pattern) sort(list.files(d, pattern = pattern, full.names = TRUE))
esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); gsub(">", "&gt;", x) }

html_table <- function(df, max_rows = 30) {
  if (is.null(df) || !nrow(df)) return("<p><em>No rows.</em></p>")
  df <- utils::head(df, max_rows)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(x) ifelse(is.na(x), "NA", formatC(x, digits = 4, format = "g")))
  head_row <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
  body <- apply(df, 1, function(r) paste0("<tr>", paste0("<td>", esc(as.character(r)), "</td>", collapse = ""), "</tr>"))
  paste0("<table>", head_row, paste(body, collapse = ""), "</table>")
}
read_opt <- function(path) if (length(path) && file.exists(path[1])) read_table_auto(path[1]) else NULL
img <- function(path, width = "48%") {
  if (!length(path) || !file.exists(path)) return("")
  b64 <- jsonlite::base64_enc(readBin(path, "raw", file.info(path)$size))
  sprintf('<img src="data:image/png;base64,%s" style="width:%s" alt="%s">', gsub("\n", "", b64), width, esc(basename(path)))
}

sec <- character()
add <- function(...) sec <<- c(sec, paste0(...))

add("<h2>Run</h2>")
prm <- read_opt(f("^params\\.tsv$"))
if (!is.null(prm)) { names(prm)[1:2] <- c("parameter", "value"); add(html_table(prm, 200)) }

fit <- read_opt(f("^fit_summary\\.tsv$"))
add("<h2>Model and sample QC</h2>", html_table(fit))
add("<div>", img(f("^pca\\.png$")), " ", img(f("^sample_distance_heatmap\\.png$")), "</div>")

lrt <- read_opt(f("^lrt_summary\\.tsv$"))
if (!is.null(lrt)) add("<h2>Likelihood-ratio test</h2>", html_table(lrt), "<h3>Top genes</h3>", html_table(read_opt(f("^lrt_results\\.tsv$")), 15))

summ <- do.call(rbind, lapply(f("\\.summary\\.tsv$"), read_table_auto))
add("<h2>Differential expression</h2>", html_table(summ, 200))
exports <- do.call(rbind, lapply(f("\\.export_summary\\.tsv$"), read_table_auto))
if (!is.null(exports)) add("<h3>IPA / GSEA exports</h3>", html_table(exports, 200))

for (id in summ$contrast) {
  add(sprintf("<h3>%s</h3>", esc(id)))
  add("<div>", img(file.path(d, paste0(id, ".volcano.png"))), " ", img(file.path(d, paste0(id, ".ma.png"))), "</div>")
  top <- read_opt(file.path(d, paste0(id, ".deseq2_results.tsv")))
  if (!is.null(top)) add("<h4>Top 15 genes by p-value</h4>", html_table(top[, intersect(c("gene_id", "gene_name", "baseMean", "log2FoldChange", "log2FoldChange_shrunk", "pvalue", "padj", "direction"), names(top))], 15))
  st <- read_opt(file.path(d, paste0(id, ".enrichment_status.tsv")))
  if (!is.null(st)) add("<h4>Pathway analyses</h4>", html_table(st, 50))
  fg <- read_opt(file.path(d, paste0(id, ".fgsea.tsv")))
  if (!is.null(fg)) add("<h4>Top fgsea gene sets</h4>", html_table(fg[, intersect(c("pathway", "NES", "pval", "padj", "size"), names(fg))], 10))
  for (go in c("go_bp_up", "go_bp_down")) {
    g <- read_opt(file.path(d, paste0(id, ".", go, ".tsv")))
    if (!is.null(g) && nrow(g)) add(sprintf("<h4>Top %s terms</h4>", go), html_table(g[, intersect(c("ID", "Description", "GeneRatio", "p.adjust"), names(g))], 10))
  }
}

ver <- f("^software_versions\\.yml$")
if (length(ver)) add("<h2>Software versions</h2><pre>", esc(paste(readLines(ver[1]), collapse = "\n")), "</pre>")

css <- "body{font-family:Helvetica,Arial,sans-serif;max-width:1150px;margin:2em auto;color:#222}
table{border-collapse:collapse;margin:.5em 0;font-size:12px}td,th{border:1px solid #ccc;padding:3px 6px;text-align:left}
th{background:#f0f0f0}h2{border-bottom:2px solid #444;padding-bottom:3px;margin-top:1.6em}img{margin:4px}pre{background:#f7f7f7;padding:8px;font-size:12px}"
page <- c("<!DOCTYPE html><html><head><meta charset='utf-8'>", sprintf("<title>%s</title>", esc(opts$title)),
          "<style>", css, "</style></head><body>", sprintf("<h1>%s</h1>", esc(opts$title)),
          sprintf("<p>Pipeline version %s &middot; generated %s</p>", esc(opts$version), format(Sys.time(), "%Y-%m-%d %H:%M")),
          sec, "</body></html>")
writeLines(page, opts$output)
write_versions(opts$process_name, c("jsonlite"))
log_msg("Report written to ", opts$output)
