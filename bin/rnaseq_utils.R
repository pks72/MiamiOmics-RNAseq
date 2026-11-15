# Shared helpers for the MiamiOmics-RNAseq R steps. Sourced by the bin/*.R scripts
# (not executable on its own). Base R only, so every script can load it.

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) y else x

log_msg <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

die <- function(...) {
  message("ERROR: ", paste0(...))
  quit(save = "no", status = 1)
}

# Treat "", "null", "NULL", "false" from Nextflow as unset.
is_unset <- function(x) is.null(x) || length(x) == 0 || is.na(x) || x %in% c("", "null", "NULL", "none", "false")

# Read a delimited table; separator from extension (.csv -> comma, otherwise tab).
# Extra arguments (e.g. colClasses) are passed to read.delim.
read_table_auto <- function(path, ...) {
  if (!file.exists(path)) die("file not found: ", path)
  sep <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.delim(path, sep = sep, check.names = FALSE, comment.char = "#", quote = "\"",
                    stringsAsFactors = FALSE, na.strings = c("NA", ""), ...)
}

write_tsv <- function(df, path) {
  utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# Parse a counts matrix produced by this pipeline, nf-core/rnaseq (salmon.merged.gene_counts*.tsv,
# featureCounts) or any "gene ID + numeric sample columns" table.
# Returns list(counts = integer matrix, annotation = data.frame(gene_id, gene_name), format = chr).
parse_counts <- function(df) {
  fc_fixed <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
  fmt <- "generic"
  if (all(fc_fixed %in% names(df))) {
    fmt <- "featureCounts"
    names(df)[names(df) == "Geneid"] <- "gene_id"
    df <- df[, setdiff(names(df), fc_fixed[-1]), drop = FALSE]
    # featureCounts names columns after BAM paths; reduce to sample names.
    clean <- basename(names(df))
    clean <- sub("(\\.sorted)?(\\.Aligned(\\.sortedByCoord)?\\.out)?(\\.markdup)?(\\.sorted)?\\.bam$", "", clean)
    names(df) <- clean
  }
  id_col <- intersect(c("gene_id", "Geneid", "gene", "ID", "Name"), names(df))[1] %||% names(df)[1]
  name_col <- intersect(c("gene_name", "gene_symbol", "symbol", "SYMBOL"), names(df))[1]
  if ("gene_name" %in% names(df) && "gene_id" %in% names(df)) fmt <- if (fmt == "generic") "gene_id+gene_name (nf-core/rnaseq or this pipeline)" else fmt
  ids <- as.character(df[[id_col]])
  if (anyDuplicated(ids)) die("duplicate gene IDs in counts column '", id_col, "'")
  rest <- setdiff(names(df), c(id_col, name_col))
  is_num <- vapply(df[rest], is.numeric, logical(1))
  if (any(!is_num)) log_msg("Ignoring non-numeric counts columns: ", paste(rest[!is_num], collapse = ", "))
  sample_cols <- rest[is_num]
  if (length(sample_cols) < 2) die("counts matrix needs at least two numeric sample columns")
  m <- as.matrix(df[, sample_cols, drop = FALSE])
  rownames(m) <- ids
  if (anyNA(m)) die("counts matrix contains NA values")
  if (any(m < 0)) die("counts matrix contains negative values")
  n_frac <- sum(m != round(m))
  if (n_frac > 0) log_msg("Rounding ", n_frac, " non-integer counts (e.g. salmon estimated counts)")
  m <- round(m)
  storage.mode(m) <- "integer"
  ann <- data.frame(gene_id = ids,
                    gene_name = if (!is.na(name_col)) as.character(df[[name_col]]) else NA_character_,
                    stringsAsFactors = FALSE)
  list(counts = m, annotation = ann, format = fmt)
}

# Match metadata sample IDs to counts columns, tolerating R's '-' -> '.' renaming.
match_samples <- function(meta_ids, count_ids) {
  idx <- match(meta_ids, count_ids)
  miss <- is.na(idx)
  if (any(miss)) idx[miss] <- match(make.names(meta_ids[miss]), make.names(count_ids))
  idx
}

strip_version <- function(x) sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", x)

# Ranking score used for GSEA-style analyses.
rank_score <- function(res, metric = "signed_logp") {
  p <- pmax(res$pvalue, .Machine$double.xmin)
  switch(metric,
    signed_logp = sign(res$log2FoldChange) * -log10(p),
    stat        = res$stat,
    lfc_shrunk  = res$log2FoldChange_shrunk,
    die("unknown rank metric: ", metric))
}

write_versions <- function(process_name, pkgs, path = "versions.yml") {
  lines <- c(sprintf("\"%s\":", process_name),
             sprintf("    r-base: %s", paste(R.version$major, R.version$minor, sep = ".")))
  for (p in pkgs) {
    v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA)
    if (!is.na(v)) lines <- c(lines, sprintf("    %s: %s", tolower(p), v))
  }
  writeLines(lines, path)
}

save_plot <- function(plot, prefix, width = 6, height = 5) {
  ggplot2::ggsave(paste0(prefix, ".pdf"), plot, width = width, height = height)
  ggplot2::ggsave(paste0(prefix, ".png"), plot, width = width, height = height, dpi = 150)
}
