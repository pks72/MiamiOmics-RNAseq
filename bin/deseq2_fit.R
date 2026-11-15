#!/usr/bin/env Rscript
# Build and fit the DESeq2 model from a counts matrix + sample metadata, and write
# sample-level QC: normalized counts, VST matrix, PCA and a sample-distance heatmap.

suppressPackageStartupMessages(library(optparse))

opts <- parse_args(OptionParser(
  description = "Fit a DESeq2 model and write normalized counts, VST, PCA and sample-distance outputs.",
  option_list = list(
    make_option("--counts", help = "Counts matrix (TSV/CSV): gene ID column [+ gene_name] + one column per sample"),
    make_option("--metadata", help = "Sample metadata (TSV/CSV), one row per sample"),
    make_option("--contrasts", help = "Contrasts table (TSV/CSV) with columns id, variable, target, reference"),
    make_option("--sample_col", default = "sample", help = "Metadata column with sample IDs [default %default]"),
    make_option("--design", default = "~ condition", help = "DESeq2 design formula [default '%default']"),
    make_option("--min_count", type = "integer", default = 10L, help = "Minimum count per sample for a gene to count as expressed [default %default]"),
    make_option("--min_samples", type = "integer", default = 0L, help = "Genes kept if expressed in >= this many samples; 0 = smallest contrast group [default %default]"),
    make_option("--gene_annotation", default = "", help = "Optional TSV gene_id<TAB>gene_name (takes precedence)"),
    make_option("--orgdb", default = "", help = "Optional OrgDb package (e.g. org.Mm.eg.db) used to add symbols for Ensembl IDs"),
    make_option("--seed", type = "integer", default = 42L, help = "Random seed [default %default]"),
    make_option("--process_name", default = "DESEQ2_FIT", help = "Name written to versions.yml")
  )))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "rnaseq_utils.R"))
for (req in c("counts", "metadata", "contrasts")) if (is_unset(opts[[req]])) die("--", req, " is required")

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})
set.seed(opts$seed)

# ---- Inputs -------------------------------------------------------------------
parsed <- parse_counts(read_table_auto(opts$counts))
counts <- parsed$counts
log_msg("Counts: ", nrow(counts), " genes x ", ncol(counts), " samples (format: ", parsed$format, ")")

# Read sample IDs as text so IDs such as "001" keep their leading zeros and match the counts header.
meta <- read_table_auto(opts$metadata, colClasses = stats::setNames("character", opts$sample_col))
if (!opts$sample_col %in% names(meta)) die("metadata has no column '", opts$sample_col, "' (columns: ", paste(names(meta), collapse = ", "), ")")
meta[[opts$sample_col]] <- as.character(meta[[opts$sample_col]])
if (anyDuplicated(meta[[opts$sample_col]])) die("duplicate sample IDs in metadata")

idx <- match_samples(meta[[opts$sample_col]], colnames(counts))
if (anyNA(idx)) die("metadata samples missing from counts: ", paste(meta[[opts$sample_col]][is.na(idx)], collapse = ", "))
dropped <- setdiff(colnames(counts), colnames(counts)[idx])
if (length(dropped)) log_msg("Counts columns not in metadata (excluded): ", paste(dropped, collapse = ", "))
counts <- counts[, idx, drop = FALSE]
colnames(counts) <- meta[[opts$sample_col]]
rownames(meta) <- meta[[opts$sample_col]]

design <- tryCatch(stats::as.formula(opts$design), error = function(e) die("invalid design formula '", opts$design, "'"))
design_vars <- all.vars(design)
miss <- setdiff(design_vars, names(meta))
if (length(miss)) die("design variables not in metadata: ", paste(miss, collapse = ", "))
for (v in design_vars) {
  if (anyNA(meta[[v]])) die("metadata column '", v, "' has missing values")
  if (!is.numeric(meta[[v]])) meta[[v]] <- factor(meta[[v]], levels = unique(meta[[v]]))
}

contrasts <- read_table_auto(opts$contrasts)
need <- c("id", "variable", "target", "reference")
if (!all(need %in% names(contrasts))) die("contrasts file needs columns: ", paste(need, collapse = ", "))
if (anyDuplicated(contrasts$id)) die("duplicate contrast IDs")
for (i in seq_len(nrow(contrasts))) {
  cr <- contrasts[i, ]
  if (!cr$variable %in% design_vars) die("contrast '", cr$id, "': variable '", cr$variable, "' is not in the design ", opts$design)
  if (!is.factor(meta[[cr$variable]])) die("contrast '", cr$id, "': variable '", cr$variable, "' must be categorical")
  if (identical(as.character(cr$target), as.character(cr$reference))) die("contrast '", cr$id, "': target and reference are the same level")
  bad <- setdiff(c(cr$target, cr$reference), levels(meta[[cr$variable]]))
  if (length(bad)) die("contrast '", cr$id, "': level(s) not found in '", cr$variable, "': ", paste(bad, collapse = ", "))
}

mm <- stats::model.matrix(design, data = meta)
if (qr(mm)$rank < ncol(mm)) die("design ", opts$design, " is not full rank for these samples (confounded or empty factor combinations)")
if (nrow(mm) <= ncol(mm)) die("design ", opts$design, " has ", ncol(mm), " coefficients for ", nrow(mm),
                              " samples: no residual degrees of freedom to estimate dispersion (biological replicates are required)")

# ---- Gene annotation (symbols) --------------------------------------------------
ann <- parsed$annotation
source_used <- if (all(is.na(ann$gene_name))) "none" else "counts matrix"
if (!is_unset(opts$gene_annotation)) {
  ga <- read_table_auto(opts$gene_annotation)
  names(ga)[1:2] <- c("gene_id", "gene_name")
  ann$gene_name <- ga$gene_name[match(ann$gene_id, ga$gene_id)]
  source_used <- "--gene_annotation"
} else if (source_used == "none" && !is_unset(opts$orgdb)) {
  ok <- requireNamespace(opts$orgdb, quietly = TRUE)
  if (ok && any(grepl("^ENS", ann$gene_id))) {
    db <- getExportedValue(opts$orgdb, opts$orgdb)
    keys <- unique(strip_version(ann$gene_id))
    sym <- suppressMessages(AnnotationDbi::mapIds(db, keys = keys, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
    ann$gene_name <- unname(sym[strip_version(ann$gene_id)])
    source_used <- opts$orgdb
  } else if (!ok) log_msg("OrgDb ", opts$orgdb, " not installed; gene symbols fall back to gene IDs")
}
ann$gene_name[is.na(ann$gene_name) | ann$gene_name == ""] <- ann$gene_id[is.na(ann$gene_name) | ann$gene_name == ""]
log_msg("Gene symbols from: ", source_used)

# ---- Filter and fit ---------------------------------------------------------------
min_samples <- opts$min_samples
if (min_samples <= 0) {
  sizes <- unlist(lapply(unique(contrasts$variable), function(v) table(meta[[v]])))
  min_samples <- max(1L, min(sizes))
}
dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = design)
n_before <- nrow(dds)
dds <- dds[rowSums(counts(dds) >= opts$min_count) >= min_samples, ]
log_msg("Gene filter (count >= ", opts$min_count, " in >= ", min_samples, " samples): ", n_before, " -> ", nrow(dds))
if (nrow(dds) < 10) die("fewer than 10 genes pass the expression filter; lower --min_count/--min_samples")

fit_type <- "parametric"
dds <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) {
  # Very small or low-dispersion datasets cannot fit a dispersion trend; use gene-wise estimates.
  log_msg("Standard DESeq() failed (", conditionMessage(e), "); using gene-wise dispersion estimates")
  fit_type <<- "gene-wise (fallback)"
  d <- estimateSizeFactors(dds)
  d <- estimateDispersionsGeneEst(d)
  dispersions(d) <- mcols(d)$dispGeneEst
  nbinomWaldTest(d, quiet = TRUE)
})
mcols(dds)$gene_name <- ann$gene_name[match(rownames(dds), ann$gene_id)]

vsd <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)

# ---- Outputs ----------------------------------------------------------------------
saveRDS(dds, "dds.rds")
write_tsv(ann, "gene_annotation.tsv")
norm <- counts(dds, normalized = TRUE)
write_tsv(data.frame(gene_id = rownames(norm), gene_name = mcols(dds)$gene_name, round(norm, 3), check.names = FALSE), "normalized_counts.tsv")
vmat <- assay(vsd)
write_tsv(data.frame(gene_id = rownames(vmat), gene_name = mcols(dds)$gene_name, round(vmat, 4), check.names = FALSE), "vst_counts.tsv")
write_tsv(data.frame(sample = colnames(dds), size_factor = round(sizeFactors(dds), 4), library_size = colSums(counts(dds))), "size_factors.tsv")

# PCA on the most variable genes, coloured by the first contrast variable.
colour_by <- contrasts$variable[1]
shape_by <- setdiff(design_vars[vapply(design_vars, function(v) is.factor(meta[[v]]) && nlevels(meta[[v]]) <= 6, logical(1))], colour_by)[1]
ntop <- min(500, nrow(vsd))
rv <- apply(vmat, 1, stats::var)
pca <- stats::prcomp(t(vmat[order(rv, decreasing = TRUE)[seq_len(ntop)], , drop = FALSE]))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pcs <- data.frame(sample = colnames(vmat), pca$x[, seq_len(min(5, ncol(pca$x))), drop = FALSE], meta[colnames(vmat), design_vars, drop = FALSE], check.names = FALSE)
write_tsv(pcs, "pca_coordinates.tsv")
p <- ggplot(pcs, aes(x = PC1, y = PC2, colour = .data[[colour_by]])) +
  { if (!is.na(shape_by)) geom_point(aes(shape = .data[[shape_by]]), size = 3) else geom_point(size = 3) } +
  labs(x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2]),
       title = sprintf("PCA of VST counts (top %d variable genes)", ntop)) +
  theme_bw(base_size = 11)
save_plot(p, "pca", 6.5, 5)

# Sample-to-sample Euclidean distances on VST counts, clustered.
d <- stats::dist(t(vmat))
hc <- stats::hclust(d)
dm <- as.matrix(d)
write_tsv(data.frame(sample = rownames(dm), round(dm, 3), check.names = FALSE), "sample_distances.tsv")
ord <- hc$labels[hc$order]
long <- data.frame(x = factor(rep(colnames(dm), each = nrow(dm)), levels = ord),
                   y = factor(rep(rownames(dm), times = ncol(dm)), levels = rev(ord)),
                   distance = as.vector(dm))
p <- ggplot(long, aes(x, y, fill = distance)) + geom_tile() +
  scale_fill_gradient(low = "#08306b", high = "#f7fbff") +
  labs(x = NULL, y = NULL, title = "Sample-to-sample distances (VST)") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + coord_fixed()
side <- max(4, 1.5 + 0.3 * ncol(dm))
save_plot(p, "sample_distance_heatmap", side + 1.5, side)

summary_tab <- data.frame(
  key = c("counts_format", "n_samples", "design", "genes_input", "min_count", "min_samples", "genes_kept",
          "dispersion_fit", "symbol_source", "results_names"),
  value = c(parsed$format, ncol(dds), opts$design, n_before, opts$min_count, min_samples, nrow(dds),
            fit_type, source_used, paste(resultsNames(dds), collapse = ",")))
write_tsv(summary_tab, "fit_summary.tsv")
writeLines(capture.output(sessionInfo()), "deseq2_fit.sessionInfo.txt")
write_versions(opts$process_name, c("DESeq2", "ggplot2", "optparse"))
log_msg("DESeq2 fit complete")
