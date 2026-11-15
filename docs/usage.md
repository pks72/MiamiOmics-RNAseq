# Usage

## Two entry modes

| Mode | Starts from | Runs |
|---|---|---|
| `--mode full` | FASTQ files (`--input`) + reference (`--fasta`/`--gtf` or `--star_index`) | QC, trimming, STAR, featureCounts, MultiQC, then the downstream steps if `--metadata` and `--contrasts` are given |
| `--mode downstream` | a gene x sample counts matrix (`--counts`) | DESeq2, exports, enrichment, report |

## Full mode

```bash
nextflow run pks72/MiamiOmics-RNAseq -r 0.9.0 -profile docker \
    --mode full \
    --input samplesheet.csv \
    --fasta GRCm39.primary_assembly.fa \
    --gtf gencode.vM35.annotation.gtf \
    --metadata samples.tsv --contrasts contrasts.tsv --design '~ condition' \
    --outdir results
```

### Samplesheet (`--input`, CSV)

```csv
sample,fastq_1,fastq_2,strandedness
CTRL_1,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz,reverse
TREAT_1,/data/TREAT_1_R1.fastq.gz,,reverse
```

- `sample`: unique, no spaces. It becomes the column name in the counts matrix and must match `--metadata`.
- `fastq_2`: leave empty for single-end reads. Paired- and single-end samples can be mixed.
- FASTQ files must be gzip-compressed (`.fastq.gz` or `.fq.gz`); other files are rejected when the samplesheet is read.
- `strandedness`: `unstranded`, `forward` or `reverse` (featureCounts `-s 0/1/2`). Optional; defaults to `--strandedness`. Most Illumina TruSeq stranded / dUTP libraries are `reverse`. If unsure, run nf-core/rnaseq once with `strandedness auto` and read its inferred strandedness, or compare the featureCounts assignment rates of `-s 1` and `-s 2`.
- Technical replicates (one sample sequenced on several lanes) must be concatenated first; duplicated sample names are rejected.

See `assets/samplesheet_example.csv`.

### Reference

- `--fasta` + `--gtf`: the STAR index is built once per run (`--star_sjdb_overhang`, default 100; `--star_sa_index_nbases` is derived from genome size). Use `--save_reference` to publish it and pass it as `--star_index` next time.
- `--star_index` + `--gtf`: reuse a prebuilt index (it must have been built with a matching GTF/STAR version).
- Uncompressed FASTA/GTF are required. Use the same annotation source (Ensembl or GENCODE) for FASTA and GTF.

## Downstream mode

```bash
nextflow run pks72/MiamiOmics-RNAseq -r 0.9.0 -profile docker \
    --mode downstream \
    --counts salmon.merged.gene_counts_length_scaled.tsv \
    --metadata samples.tsv --contrasts contrasts.tsv \
    --design '~ batch + condition' --lrt true --lrt_reduced '~ batch' \
    --orgdb org.Hs.eg.db --gmt h.all.v2024.1.Hs.symbols.gmt \
    --outdir results
```

### Counts matrix (`--counts`, TSV or CSV)

Recognised automatically:

| Source | File | Notes |
|---|---|---|
| This pipeline | `counts/gene_counts.tsv` | `gene_id`, `gene_name`, samples |
| nf-core/rnaseq (salmon) | `star_salmon/salmon.merged.gene_counts_length_scaled.tsv` (or `gene_counts.tsv`) | estimated counts are rounded; see [nf-core-rnaseq.md](nf-core-rnaseq.md) |
| nf-core/rnaseq (RSEM) | `star_rsem/rsem.merged.gene_counts.tsv` | the `transcript_id(s)` column is ignored |
| featureCounts | raw multi-sample output | annotation columns dropped; BAM paths reduced to sample names |
| Anything else | first column = gene ID, one numeric column per sample | an optional `gene_name`/`gene_symbol` column is used for symbols |

Columns not listed in `--metadata` are excluded (and reported in the log). Metadata sample IDs are matched
exactly, then with R's `-` to `.` renaming, so `S-1` matches a column `S.1`.

See [nf-core-rnaseq.md](nf-core-rnaseq.md) for the nf-core/rnaseq route.

## Sample metadata (`--metadata`)

One row per sample; the ID column is `--sample_col` (default `sample`). Every variable in `--design`
must be a column. Text columns are treated as factors (level order = first appearance); numeric columns
as continuous covariates, so code batches as `b1`, `b2` rather than `1`, `2`.

```tsv
sample	condition	batch
CTRL_1	control	b1
TREAT_1	treated	b1
```

## Contrasts (`--contrasts`)

```tsv
id	variable	target	reference
treated_vs_control	condition	treated	control
```

Positive log2 fold changes mean higher in `target`. `variable` must be a categorical term of `--design`.
`id` becomes a file prefix (letters, digits, `.`, `_`, `-`). One row per comparison; all contrasts share one
fitted model, so dispersions are estimated from all samples.

## Design and statistics

- `--design`: any DESeq2 formula, e.g. `'~ condition'`, `'~ batch + condition'`, `'~ sex + genotype'`. The design must be full rank (the run stops with a clear message if a covariate is confounded with the group).
- Gene filter: keep genes with at least `--min_count` (10) reads in at least `--min_samples` samples; `--min_samples 0` (default) uses the smallest group size among contrast variables.
- `--alpha` (0.05): FDR for `results()` independent filtering and significance calls. `--lfc_threshold` (1): |log2FC| used in addition to `--alpha` for "up/down" calls, plots and the filtered IPA list. p-values are always from the standard Wald test (no `lfcThreshold` test).
- `--shrink`: `apeglm` (default; uses the model coefficient, sign-flipped for reversed contrasts, and re-levels the factor only for pairs that do not involve the base level), `ashr`, `normal`, or `none`. If shrinkage fails the unshrunken LFC is reported and `shrinkage` in `<id>.summary.tsv` says `none`. Shrunken LFCs are reported in `log2FoldChange_shrunk` and used in MA plots; the MLE `log2FoldChange` is used for volcano plots and, by default, for IPA (`--ipa_lfc_column`).
- `--lrt true`: likelihood-ratio test of the design against `--lrt_reduced` (default `'~ 1'`), for "any change across levels" (time courses, >2 groups).
- If the dispersion trend cannot be fitted (very small datasets), gene-wise dispersions are used and this is recorded in `fit_summary.tsv`.

## Exports and pathways

- IPA: `<id>.ipa_unfiltered.txt` (all tested genes; set cut-offs inside IPA) and `<id>.ipa_filtered.txt` (`padj < --alpha` and `|log2FC| >= --lfc_threshold`). Columns `gene_symbol`, `gene_id`, `log2FC`, `pvalue`, `padj`; one row per symbol (lowest p-value kept). In IPA, choose `gene_symbol` (or `gene_id` for Ensembl IDs) as identifier and `log2FC`/`padj` as observations.
- GSEA: `<id>.rnk` ranked by `--rank_metric` (`signed_logp` = sign(log2FC) x -log10(p), default; `stat`; `lfc_shrunk`), keyed by `--rank_id` (`gene_name` or `gene_id`).
- `--gmt`: fgsea on any GMT (MSigDB, custom). The identifier type (symbol or gene ID without version) is chosen by best overlap.
- `--orgdb` (e.g. `org.Hs.eg.db`, `org.Mm.eg.db`, `org.Rn.eg.db`): gene symbols for Ensembl-only matrices, and GO biological-process ORA of up- and down-regulated genes against all tested genes.
- `--kegg_organism` (`hsa`, `mmu`, ...): KEGG ORA (downloads from KEGG at run time; often blocked on compute nodes).
- `--reactome_organism` (`human`, `mouse`, ...): Reactome ORA via ReactomePA.
- Each analysis is recorded as `ok`, `skipped` or `failed` in `<id>.enrichment_status.tsv`; an unavailable resource never stops the pipeline. `--run_enrichment false` disables the step.

## All parameters

| Parameter | Default | Description |
|---|---|---|
| `--mode` | `full` | `full` or `downstream` |
| `--outdir` | `results` | output directory |
| `--input` | | samplesheet CSV (full) |
| `--fasta`, `--gtf` | | reference genome and annotation (full) |
| `--star_index` | | prebuilt STAR index directory |
| `--star_sjdb_overhang` | `100` | STAR `--sjdbOverhang` for index build |
| `--star_sa_index_nbases` | auto | STAR `--genomeSAindexNbases` |
| `--star_extra_args` | | extra STAR alignReads arguments, e.g. `'--outFilterMultimapNmax 20'` |
| `--trimmer` | `fastp` | `fastp`, `trimgalore` or `none` |
| `--trim_extra_args` | | extra trimmer arguments |
| `--skip_fastqc`, `--skip_multiqc` | `false` | skip QC steps |
| `--save_trimmed`, `--save_reference` | `false` | publish trimmed FASTQ / STAR index |
| `--strandedness` | `unstranded` | default library strandedness |
| `--featurecounts_feature` | `exon` | featureCounts `-t` |
| `--featurecounts_group_by` | `gene_id` | featureCounts `-g` |
| `--gtf_extra_attributes` | `gene_name` | GTF attribute carried as gene symbol (empty string to disable) |
| `--featurecounts_extra_args` | | e.g. `'-M --fraction'` to count multi-mappers fractionally |
| `--counts` | | counts matrix (downstream) |
| `--metadata`, `--contrasts` | | sample table and contrasts |
| `--sample_col` | `sample` | metadata sample ID column |
| `--design` | `~ condition` | DESeq2 design |
| `--gene_annotation` | | TSV `gene_id<TAB>gene_name`, overrides other symbol sources |
| `--min_count`, `--min_samples` | `10`, `0` (auto) | expression filter |
| `--alpha`, `--lfc_threshold` | `0.05`, `1` | significance thresholds |
| `--shrink` | `apeglm` | LFC shrinkage |
| `--lrt`, `--lrt_reduced` | `false`, `~ 1` | likelihood-ratio test |
| `--ipa_lfc_column` | `log2FoldChange` | fold change written to IPA files |
| `--rank_metric`, `--rank_id` | `signed_logp`, `gene_name` | `.rnk` ranking and identifier |
| `--run_enrichment` | `true` | run fgsea/ORA step |
| `--gmt`, `--orgdb`, `--kegg_organism`, `--reactome_organism` | | enrichment resources |
| `--enrichment_min_size`, `--enrichment_max_size` | `10`, `500` | gene-set size limits |
| `--seed` | `42` | random seed (fgsea) |
| `--publish_dir_mode` | `copy` | Nextflow publish mode (`copy`, `symlink`, `link`) |

Resources per process come from `conf/base.config` labels; override with `-c my.config`, e.g.

```groovy
process { withName: 'STAR_ALIGN' { cpus = 16; memory = 48.GB } }
```

A mammalian STAR index needs about 32 GB RAM to build and align (`process_high` = 12 CPU / 72 GB by default).
