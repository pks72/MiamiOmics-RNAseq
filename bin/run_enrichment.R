#!/usr/bin/env Rscript
# Optional pathway analyses for one contrast. Every analysis is independent and skipped (not
# failed) when its package, database or network resource is unavailable; the outcome of each is
# recorded in <id>.enrichment_status.tsv so missing results are never silent.
#   fgsea     pre-ranked GSEA against a user GMT file (gene symbols or gene IDs)
#   GO ORA    clusterProfiler::enrichGO (BP) on up- and down-regulated genes vs all tested genes
#   KEGG ORA  clusterProfiler::enrichKEGG (needs internet access to KEGG)
#   Reactome  ReactomePA::enrichPathway (needs ReactomePA + reactome.db)

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "fgsea / GO / KEGG / Reactome enrichment for one DESeq2 contrast (each optional).",
  option_list = list(
    make_option("--results", help = "<id>.deseq2_results.tsv from deseq2_contrast.R"),
    make_option("--id", help = "Contrast ID (file prefix)"),
    make_option("--gmt", default = "", help = "GMT gene-set file for fgsea"),
    make_option("--orgdb", default = "", help = "OrgDb package for GO/KEGG/Reactome ID mapping (e.g. org.Hs.eg.db)"),
    make_option("--kegg_organism", default = "", help = "KEGG organism code (hsa, mmu, rno, ...)"),
    make_option("--reactome_organism", default = "", help = "Reactome organism (human, mouse, rat, ...)"),
    make_option("--rank_metric", default = "signed_logp", help = "Ranking for fgsea [default %default]"),
    make_option("--alpha", type = "double", default = 0.05, help = "padj cut-off defining DE genes for ORA [default %default]"),
    make_option("--lfc_threshold", type = "double", default = 1, help = "|log2FC| cut-off defining DE genes for ORA [default %default]"),
    make_option("--min_size", type = "integer", default = 10L, help = "Minimum gene-set size [default %default]"),
    make_option("--max_size", type = "integer", default = 500L, help = "Maximum gene-set size [default %default]"),
    make_option("--seed", type = "integer", default = 42L, help = "Random seed for fgsea [default %default]"),
    make_option("--process_name", default = "ENRICHMENT", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))
for (req in c("results", "id")) if (is_unset(opts[[req]])) die("--", req, " is required")

res <- read_table_auto(opts$results)
res <- res[!is.na(res$pvalue), ]
res$gene_id_nov <- strip_version(res$gene_id)
status <- data.frame(analysis = character(), status = character(), n_terms = integer(), n_sig = integer(), note = character())
record <- function(analysis, st, n = NA_integer_, n_sig = NA_integer_, note = "") {
  status[nrow(status) + 1, ] <<- list(analysis, st, n, n_sig, note)
  log_msg(analysis, ": ", st, if (nzchar(note)) paste0(" (", note, ")") else "")
}
collapse_list_cols <- function(df) {
  for (n in names(df)) if (is.list(df[[n]])) df[[n]] <- vapply(df[[n]], paste, character(1), collapse = "/")
  as.data.frame(df)
}
prefix <- opts$id

# ---- fgsea --------------------------------------------------------------------------
if (is_unset(opts$gmt)) {
  record("fgsea", "skipped", note = "no --gmt given")
} else if (!requireNamespace("fgsea", quietly = TRUE)) {
  record("fgsea", "skipped", note = "fgsea not installed")
} else tryCatch({
  lines <- strsplit(readLines(opts$gmt, warn = FALSE), "\t")
  sets <- stats::setNames(lapply(lines, function(x) unique(x[-(1:2)])), vapply(lines, `[`, character(1), 1))
  universe <- unique(unlist(sets))
  # Use whichever identifier (symbol or gene ID) overlaps the gene sets best.
  overlap <- c(gene_name = sum(unique(res$gene_name) %in% universe), gene_id_nov = sum(unique(res$gene_id_nov) %in% universe))
  id_col <- names(which.max(overlap))
  if (max(overlap) == 0) stop("no overlap between GMT identifiers and gene symbols/IDs")
  score <- rank_score(res, opts$rank_metric)
  keep <- is.finite(score) & !is.na(res[[id_col]])
  st <- score[keep]; names(st) <- res[[id_col]][keep]
  st <- st[order(abs(st), decreasing = TRUE)]; st <- st[!duplicated(names(st))]
  set.seed(opts$seed)  # with nproc = 1 the result depends only on the seed
  fg <- suppressWarnings(fgsea::fgsea(pathways = sets, stats = st, minSize = opts$min_size, maxSize = opts$max_size, nproc = 1))
  fg <- fg[order(fg$padj, -abs(fg$NES)), ]
  write_tsv(collapse_list_cols(fg), paste0(prefix, ".fgsea.tsv"))
  record("fgsea", "ok", nrow(fg), sum(fg$padj < opts$alpha, na.rm = TRUE), paste0("ids: ", id_col, ", ", length(st), " ranked genes"))
}, error = function(e) record("fgsea", "failed", note = conditionMessage(e)))

# ---- ORA (GO / KEGG / Reactome) --------------------------------------------------------
sig <- !is.na(res$padj) & res$padj < opts$alpha & abs(res$log2FoldChange) >= opts$lfc_threshold
gene_lists <- list(up = sig & res$log2FoldChange > 0, down = sig & res$log2FoldChange < 0)
have_cp <- requireNamespace("clusterProfiler", quietly = TRUE)
have_org <- !is_unset(opts$orgdb) && requireNamespace(opts$orgdb, quietly = TRUE)
ora_reason <- if (!have_cp) "clusterProfiler not installed" else if (is_unset(opts$orgdb)) "no --orgdb given" else if (!have_org) paste(opts$orgdb, "not installed") else ""

if (nzchar(ora_reason)) {
  for (a in c("GO_BP", "KEGG", "Reactome")) record(a, "skipped", note = ora_reason)
} else {
  db <- getExportedValue(opts$orgdb, opts$orgdb)
  use_ens <- mean(grepl("^ENS", res$gene_id)) > 0.5
  key_col <- if (use_ens) "gene_id_nov" else "gene_name"
  key_type <- if (use_ens) "ENSEMBL" else "SYMBOL"
  entrez <- suppressMessages(AnnotationDbi::mapIds(db, keys = unique(res[[key_col]]), keytype = key_type, column = "ENTREZID", multiVals = "first"))
  res$entrez <- unname(entrez[res[[key_col]]])
  run_ora <- function(analysis, fun, ids_col) {
    for (dir in names(gene_lists)) {
      tag <- paste0(analysis, "_", dir)
      genes <- unique(stats::na.omit(res[[ids_col]][gene_lists[[dir]]]))
      universe <- unique(stats::na.omit(res[[ids_col]]))
      if (length(genes) < 5) { record(tag, "skipped", note = paste(length(genes), "DE genes (< 5)")); next }
      tryCatch({
        er <- fun(genes, universe)
        df <- if (is.null(er)) data.frame() else as.data.frame(er)
        write_tsv(df, paste0(prefix, ".", tolower(tag), ".tsv"))
        record(tag, "ok", nrow(df), if (nrow(df)) sum(df$p.adjust < opts$alpha) else 0L, paste(length(genes), "genes"))
      }, error = function(e) record(tag, "failed", note = conditionMessage(e)))
    }
  }
  run_ora("GO_BP", function(g, u) clusterProfiler::enrichGO(g, universe = u, OrgDb = db, keyType = key_type, ont = "BP",
            pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = opts$min_size, maxGSSize = opts$max_size, readable = TRUE),
          key_col)
  if (is_unset(opts$kegg_organism)) record("KEGG", "skipped", note = "no --kegg_organism given") else
    run_ora("KEGG", function(g, u) clusterProfiler::enrichKEGG(g, organism = opts$kegg_organism, universe = u,
              pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = opts$min_size, maxGSSize = opts$max_size), "entrez")
  if (is_unset(opts$reactome_organism)) record("Reactome", "skipped", note = "no --reactome_organism given") else
    if (!requireNamespace("ReactomePA", quietly = TRUE)) record("Reactome", "skipped", note = "ReactomePA not installed") else
      run_ora("Reactome", function(g, u) ReactomePA::enrichPathway(g, organism = opts$reactome_organism, universe = u,
                pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = opts$min_size, maxGSSize = opts$max_size), "entrez")
}

status <- cbind(contrast = prefix, status)
write_tsv(status, paste0(prefix, ".enrichment_status.tsv"))
write_versions(opts$process_name, c("fgsea", "clusterProfiler", "ReactomePA", opts$orgdb[!is_unset(opts$orgdb)]))
