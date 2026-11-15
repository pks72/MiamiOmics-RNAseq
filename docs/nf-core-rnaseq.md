# Using nf-core/rnaseq for alignment and this pipeline for the analysis

[nf-core/rnaseq](https://nf-co.re/rnaseq) is the community standard for FASTQ-to-counts processing
(STAR + Salmon, strandedness inference, extensive QC). A common pattern is:

1. run nf-core/rnaseq for read processing and quantification, on the cluster you have;
2. run this pipeline in `--mode downstream` on its merged gene counts for DESeq2, IPA/GSEA exports,
   pathway analysis and a summary report.

`--mode full` in this pipeline is a lighter alternative (STAR + featureCounts) when Salmon, RSeQC,
Qualimap etc. are not needed.

## 1. Run nf-core/rnaseq with this repository's platform configs

The files in `conf/` are plain Nextflow configs, so they can be passed to any pipeline with `-c`.
They set the scheduler, queue/partition, account and container engine; nf-core/rnaseq supplies its own
containers and resource labels. Pin a release with `-r` (check https://nf-co.re/rnaseq/releases for the latest) and
record it in your methods.

```bash
git clone https://github.com/pks72/MiamiOmics-RNAseq.git
CONF=MiamiOmics-RNAseq/conf
RNASEQ_VERSION=3.14.0   # example; use the release you validated
```

**University of Miami Pegasus (LSF + Apptainer)**

```bash
nextflow run nf-core/rnaseq -r $RNASEQ_VERSION \
    -profile apptainer -c $CONF/pegasus.config --lsf_project <your_project> \
    --input samplesheet.csv --outdir nfcore_rnaseq \
    --fasta genome.fa --gtf genes.gtf --aligner star_salmon
```

**PSC Bridges-2 (Slurm + Singularity)**

```bash
nextflow run nf-core/rnaseq -r $RNASEQ_VERSION \
    -profile singularity -c $CONF/bridges2.config --slurm_account <allocation> \
    --input samplesheet.csv --outdir nfcore_rnaseq \
    --fasta genome.fa --gtf genes.gtf --aligner star_salmon
```

**Indiana Jetstream2 VM (local executor + Docker)**

```bash
nextflow run nf-core/rnaseq -r $RNASEQ_VERSION \
    -profile docker -c $CONF/jetstream2.config --max_cpus 32 --max_memory 120.GB \
    --input samplesheet.csv --outdir nfcore_rnaseq \
    --fasta genome.fa --gtf genes.gtf --aligner star_salmon
```

Notes

- Parameters such as `--lsf_project`, `--slurm_account` and `--max_cpus` belong to our configs, not to
  nf-core/rnaseq; recent nf-core releases print a warning about unrecognised parameters, which is harmless.
- Cap per-task resources to what the queue/VM offers with a small extra config, e.g.
  `-c caps.config` containing `process { resourceLimits = [cpus: 32, memory: 120.GB, time: 48.h] }`.
- nf-core/rnaseq samplesheets use `sample,fastq_1,fastq_2,strandedness` (with `auto` allowed) — the same
  columns this pipeline uses, so one samplesheet serves both (replace `auto` before using it with `--mode full`).
- Run the nf-core test once per platform: `nextflow run nf-core/rnaseq -r $RNASEQ_VERSION -profile test,apptainer -c $CONF/pegasus.config --lsf_project <p> --outdir test_nfcore`.

## 2. Feed the counts into `--mode downstream`

nf-core/rnaseq writes gene-level matrices with `gene_id` and `gene_name` columns followed by one column
per sample (named after the `sample` column of its samplesheet):

| nf-core/rnaseq output | Use as `--counts`? |
|---|---|
| `star_salmon/salmon.merged.gene_counts_length_scaled.tsv` | yes (recommended; length-scaled counts, rounded) |
| `star_salmon/salmon.merged.gene_counts.tsv` | yes (estimated counts, rounded; no transcript-length correction) |
| `star_rsem/rsem.merged.gene_counts.tsv` | yes (`transcript_id(s)` column is ignored) |
| `*.merged.gene_tpm.tsv` | no — TPM are not counts |

```bash
nextflow run MiamiOmics-RNAseq -profile pegasus --lsf_project <your_project> \
    --mode downstream \
    --counts nfcore_rnaseq/star_salmon/salmon.merged.gene_counts_length_scaled.tsv \
    --metadata samples.tsv \
    --contrasts contrasts.tsv \
    --design '~ batch + condition' \
    --orgdb org.Hs.eg.db --gmt h.all.symbols.gmt \
    --outdir analysis
```

- `samples.tsv` needs a `sample` column with the same IDs as the nf-core samplesheet, plus the variables in
  `--design` (see [usage.md](usage.md)).
- Gene symbols come from the `gene_name` column, so IPA files and `.rnk` files are symbol-based without
  extra annotation.
- Salmon estimated counts are not integers; this pipeline rounds them (and logs how many values were
  rounded) before `DESeqDataSetFromMatrix`. Without `tximport` length offsets, the tximport authors
  recommend the length-scaled matrix (`countsFromAbundance = "lengthScaledTPM"`, which nf-core/rnaseq writes
  as `salmon.merged.gene_counts_length_scaled.tsv`): it corrects for changes in average transcript length
  between samples. The plain `gene_counts.tsv` ignores that correction, which matters mainly when isoform
  usage differs between conditions. Importing `tximport` objects with offsets is out of scope for this pipeline.
