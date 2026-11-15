# Unit tests for bin/rnaseq_utils.R. Run from the repository root:
#   Rscript -e 'testthat::test_file("tests/unit/test_rnaseq_utils.R")'
library(testthat)
source(file.path("..", "..", "bin", "rnaseq_utils.R"))  # test_file() runs from this directory

test_that("nf-core/rnaseq salmon matrix: gene_name kept, counts rounded", {
  df <- data.frame(gene_id = c("ENSG1", "ENSG2"), gene_name = c("A", "B"),
                   S1 = c(1.4, 10.6), S2 = c(0, 3), check.names = FALSE)
  p <- parse_counts(df)
  expect_equal(dim(p$counts), c(2L, 2L))
  expect_equal(unname(p$counts[, "S1"]), c(1L, 11L))
  expect_equal(p$annotation$gene_name, c("A", "B"))
})

test_that("raw featureCounts table: annotation columns dropped, BAM paths cleaned", {
  df <- data.frame(Geneid = c("g1", "g2"), Chr = "I", Start = 1, End = 10, Strand = "+", Length = 10,
                   `/x/S1.sorted.bam` = c(5, 6), `/x/S2.sorted.bam` = c(7, 8), check.names = FALSE)
  p <- parse_counts(df)
  expect_equal(colnames(p$counts), c("S1", "S2"))
  expect_equal(p$format, "featureCounts")
  expect_true(all(is.na(p$annotation$gene_name)))
})

test_that("RSEM-style extra text column is ignored", {
  df <- data.frame(gene_id = c("g1", "g2"), `transcript_id(s)` = c("t1", "t2,t3"),
                   S1 = c(1, 2), S2 = c(3, 4), check.names = FALSE)
  expect_equal(colnames(parse_counts(df)$counts), c("S1", "S2"))
})

test_that("sample matching tolerates '-' to '.' renaming", {
  expect_equal(match_samples(c("S-1", "S2"), c("S2", "S.1")), c(2L, 1L))
  expect_true(is.na(match_samples("missing", c("S1"))))
})

test_that("rank score is signed -log10 p and handles p = 0", {
  res <- data.frame(log2FoldChange = c(2, -1), pvalue = c(0.01, 0), stat = c(3, -4), log2FoldChange_shrunk = c(1, -0.5))
  s <- rank_score(res, "signed_logp")
  expect_equal(s[1], 2)
  expect_true(is.finite(s[2]) && s[2] < 0)
  expect_equal(rank_score(res, "stat"), c(3, -4))
})

test_that("Ensembl version suffixes are stripped", {
  expect_equal(strip_version(c("ENSG000001.5", "ENSMUSG0001.12", "YAL001C")), c("ENSG000001", "ENSMUSG0001", "YAL001C"))
})

test_that("read_table_auto passes colClasses so sample IDs keep leading zeros", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("sample\tcondition", "001\tA", "002\tB"), f)
  expect_equal(read_table_auto(f, colClasses = c(sample = "character"))$sample, c("001", "002"))
  expect_equal(read_table_auto(f)$sample, c(1L, 2L))
})
