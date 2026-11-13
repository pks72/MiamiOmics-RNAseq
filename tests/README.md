# Test data

No data are stored in this repository except tiny, hand-written metadata files. Everything else is
public and staged by URL at run time.

| Profile | Mode | Data | Source |
|---|---|---|---|
| `test` | downstream | 1,000-gene subset of nf-core/rnaseq salmon gene counts, 6 mouse samples (3 mCherry, 3 hND6, paired) | nf-core/test-datasets, branch `differentialabundance`, `modules_testdata/SRP254919.salmon.merged.gene_counts.top1000cov.assay.tsv` (SRA SRP254919 / GEO GSE147920); GMT `testdata/SRP254919.propd_grea_test_sets.gmt` |
| `test_full` | full | Subsampled *S. cerevisiae* FASTQs (2 paired-end, 2 single-end) and a chromosome I genome + GTF | nf-core/test-datasets, branch `rnaseq`, `testdata/GSE110004/` and `reference/genome.fasta`, `reference/genes.gtf` (GEO GSE110004) |

Files in `tests/data/`:

- `SRP254919_metadata.tsv`, `SRP254919_contrasts.tsv` — sample table (public SRA experiment accessions, treatment, pair) and contrast for `test`.
- `samplesheet_yeast.csv`, `yeast_metadata.tsv`, `yeast_contrasts.tsv` — samplesheet (URLs), sample table and contrast for `test_full`.

```bash
nextflow run . -profile test,docker          # downstream mode, ~2 min
nextflow run . -profile test_full,docker     # full mode, a few minutes
nextflow run . -profile test -stub-run       # workflow wiring only, no tools needed
```

The yeast test exercises the code paths, not biology: with a 230 kb reference and a few thousand
reads per sample, very few genes are counted and DE results are not meaningful.

## Unit tests

Helper functions are covered by small unit tests (no data needed):

```bash
python3 -m unittest discover -s tests/unit -p 'test_*.py'
Rscript -e 'testthat::test_file("tests/unit/test_rnaseq_utils.R")'
```
