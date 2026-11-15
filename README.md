# MiamiOmics-RNAseq

Bulk RNA-seq from FASTQ (or an existing counts matrix) to DESeq2 results, IPA-ready tables, GSEA rank files and pathway enrichment — one Nextflow pipeline that runs unchanged on a laptop, Pegasus, Bridges-2 and Jetstream2.

[![CI](https://github.com/pks72/MiamiOmics-RNAseq/actions/workflows/ci.yml/badge.svg)](https://github.com/pks72/MiamiOmics-RNAseq/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)

## Overview

```
--mode full                                                   --mode downstream
FASTQ ─ FastQC ─ fastp | Trim Galore ─ STAR ─ samtools ─ featureCounts ─┐   counts matrix (this pipeline,
            (STAR index from --fasta/--gtf or --star_index)   MultiQC   │   nf-core/rnaseq salmon/RSEM,
                                                                        ▼   featureCounts, any table)
                                                        gene_counts.tsv ─┴─► DESeq2 model (design formula)
                                                                               ├─ normalized counts, VST, PCA, sample-distance heatmap
                                                                               ├─ optional likelihood-ratio test
                                                                               └─ per contrast: Wald test + LFC shrinkage
                                                                                    ├─ results tables, volcano + MA plots
                                                                                    ├─ IPA files (filtered + unfiltered), GSEA .rnk
                                                                                    └─ fgsea (GMT), GO / KEGG / Reactome ORA (optional)
                                                                               HTML summary report + software_versions.yml
```

1. **Read QC and trimming** — FastQC on raw reads; fastp (default) or Trim Galore.
2. **Alignment** — STAR index built from `--fasta` + `--gtf` (index size parameters scaled to the genome) or a prebuilt `--star_index`; STAR alignment; samtools sort, index, flagstat.
3. **Quantification** — featureCounts per sample (per-sample strandedness, single- and paired-end in one run), merged into `gene_counts.tsv` with gene symbols from the GTF; MultiQC across all steps.
4. **Differential expression** — DESeq2 with any design formula and a contrasts table; expression filter; apeglm/ashr/normal shrinkage; optional LRT.
5. **Analysis-ready exports** — IPA uploads (all genes and thresholded), GSEA `.rnk`, optional fgsea and clusterProfiler/ReactomePA over-representation, each recorded as ok/skipped/failed.
6. **Report** — one self-contained HTML file with parameters, QC figures, DE summaries, top genes, pathway results and software versions.

Already ran nf-core/rnaseq? Start at step 4 with `--mode downstream` ([docs/nf-core-rnaseq.md](docs/nf-core-rnaseq.md)).

## Quick start

Requires Nextflow ≥ 24.04 (Java 17+) and Docker, Singularity/Apptainer or conda.

```bash
# Downstream mode on a public counts matrix (mouse, 6 samples; ~2 min)
nextflow run pks72/MiamiOmics-RNAseq -profile test,docker --outdir results_test

# Full mode on tiny public yeast FASTQs (a few minutes)
nextflow run pks72/MiamiOmics-RNAseq -profile test_full,docker --outdir results_test_full

# Workflow wiring only (no software needed)
nextflow run pks72/MiamiOmics-RNAseq -profile test -stub-run
```

Test data are described in [tests/README.md](tests/README.md).

## Input

**Full mode** — `--input` samplesheet (CSV), reference FASTA + GTF (or STAR index):

```csv
sample,fastq_1,fastq_2,strandedness
CTRL_1,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz,reverse
TREAT_1,/data/TREAT_1_R1.fastq.gz,,reverse
```

**Downstream mode** — `--counts` gene x sample matrix (TSV/CSV; format detected automatically).

**Both modes (for DE)** — sample metadata (`--metadata`) and contrasts (`--contrasts`):

```tsv
sample	condition	batch
CTRL_1	control	b1
TREAT_1	treated	b1
```

```tsv
id	variable	target	reference
treated_vs_control	condition	treated	control
```

Full details, including how counts columns are matched to samples: [docs/usage.md](docs/usage.md). Examples: `assets/`.

## Usage on platforms

```bash
nextflow run pks72/MiamiOmics-RNAseq -r 0.9.0 -profile pegasus --lsf_project <project> \
    --mode full --input samplesheet.csv --fasta genome.fa --gtf genes.gtf \
    --metadata samples.tsv --contrasts contrasts.tsv --design '~ batch + condition' \
    --orgdb org.Hs.eg.db --outdir results
```

| Platform | Profile |
|---|---|
| University of Miami Pegasus (LSF + Apptainer) | `-profile pegasus --lsf_project <project>` |
| PSC Bridges-2, NSF ACCESS (Slurm + Singularity) | `-profile bridges2 --slurm_account <allocation>` |
| Indiana Jetstream2, NSF ACCESS (VM + Docker) | `-profile jetstream2 --max_cpus 32 --max_memory 120.GB` |
| Workstation | `-profile docker`, `-profile singularity`, `-profile conda` or `-profile local` |

See [docs/platforms.md](docs/platforms.md).

## Outputs

| Directory | Contents |
|---|---|
| `qc/`, `trimming/`, `alignment/`, `multiqc/` | read QC, trimming reports, STAR logs, sorted BAM + index + flagstat, MultiQC (full mode) |
| `counts/gene_counts.tsv` | merged gene counts with symbols (full mode) |
| `deseq2/model_qc/` | normalized counts, VST, size factors, PCA, sample-distance heatmap, fitted `dds.rds` |
| `deseq2/lrt/` | likelihood-ratio test results (`--lrt true`) |
| `deseq2/contrasts/<id>/` | full and significant results tables, volcano and MA plots |
| `exports/<id>/` | `ipa_unfiltered.txt`, `ipa_filtered.txt`, `.rnk` |
| `pathways/<id>/` | fgsea, GO/KEGG/Reactome tables and `enrichment_status.tsv` |
| `report/rnaseq_report.html` | self-contained summary report |
| `pipeline_info/` | `software_versions.yml`, execution report, timeline, trace, DAG |

Column-level descriptions: [docs/output.md](docs/output.md).

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--mode` | `full` | `full` (FASTQ to DE) or `downstream` (counts to DE) |
| `--input` | | samplesheet CSV (full mode) |
| `--fasta` / `--gtf` / `--star_index` | | reference for STAR and featureCounts |
| `--trimmer` | `fastp` | `fastp`, `trimgalore` or `none` |
| `--strandedness` | `unstranded` | default when the samplesheet has no strandedness column |
| `--counts` | | counts matrix (downstream mode) |
| `--metadata` / `--contrasts` | | sample table and contrasts (required for DE) |
| `--design` | `~ condition` | DESeq2 design formula |
| `--min_count` / `--min_samples` | `10` / auto | keep genes with ≥ min_count reads in ≥ min_samples samples |
| `--alpha` / `--lfc_threshold` | `0.05` / `1` | FDR and \|log2FC\| for significance calls and the filtered IPA list |
| `--shrink` | `apeglm` | `apeglm`, `ashr`, `normal` or `none` |
| `--lrt` / `--lrt_reduced` | `false` / `~ 1` | likelihood-ratio test |
| `--rank_metric` | `signed_logp` | `.rnk` score: `signed_logp`, `stat` or `lfc_shrunk` |
| `--gmt` | | gene sets for fgsea |
| `--orgdb` | | e.g. `org.Hs.eg.db`: symbols for Ensembl IDs and GO ORA |
| `--kegg_organism` / `--reactome_organism` | | e.g. `hsa` / `human` |
| `--outdir` | `results` | output directory |

All parameters: [docs/usage.md](docs/usage.md#all-parameters) or `nextflow run pks72/MiamiOmics-RNAseq --help`.

## Reproducibility

- **Containers for every step.** Tool processes use pinned BioContainers images (FastQC 0.12.1, fastp 0.23.4, Trim Galore 0.6.10, STAR 2.7.11b, samtools 1.21, Subread 2.0.6, MultiQC 1.25.1); R steps use `ghcr.io/pks72/miamiomics-rnaseq:0.9.0`, built from [`containers/Dockerfile`](containers/Dockerfile) with versions pinned in [`containers/environment.yml`](containers/environment.yml) (R 4.4, Bioconductor 3.20). Every process also has a matching `conda` directive.
- **Version capture.** Each process writes `versions.yml`; they are merged into `pipeline_info/software_versions.yml` and printed in the HTML report, with an R `sessionInfo()` of the model fit.
- **Deterministic outputs.** Fixed random seed (`--seed`) for fgsea; counts matrix columns are sorted by sample name regardless of task completion order.
- **Pinned runs.** Use `-r 0.9.0` to run a tagged release; Nextflow execution reports and traces are written to `pipeline_info/`.
- **Continuous integration.** `.github/workflows/ci.yml` runs stub tests of both modes and the unit tests on every push; the `test` and `test_full` profiles also run with Docker on every push, using the published `ghcr.io/pks72/miamiomics-rnaseq:0.9.0` image (built by `.github/workflows/containers.yml`).

## Publications using this pipeline

<!-- VERIFY: add publications that used this workflow -->

## Citations

If you use this pipeline, please also cite the tools it runs:

- **Nextflow**: Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 35, 316–319 (2017).
- **FastQC**: Andrews S. FastQC: a quality control tool for high throughput sequence data (2010). https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- **fastp**: Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34, i884–i890 (2018).
- **Trim Galore / Cutadapt**: Krueger F. Trim Galore. https://github.com/FelixKrueger/TrimGalore ; Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17, 10–12 (2011).
- **STAR**: Dobin A, et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* 29, 15–21 (2013).
- **SAMtools**: Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience* 10, giab008 (2021).
- **featureCounts**: Liao Y, Smyth GK, Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* 30, 923–930 (2014).
- **MultiQC**: Ewels P, et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32, 3047–3048 (2016).
- **DESeq2**: Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 15, 550 (2014).
- **apeglm**: Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35, 2084–2092 (2019).
- **ashr**: Stephens M. False discovery rates: a new deal. *Biostatistics* 18, 275–294 (2017).
- **fgsea**: Korotkevich G, et al. Fast gene set enrichment analysis. *bioRxiv* 060012 (2021).
- **GSEA**: Subramanian A, et al. Gene set enrichment analysis. *PNAS* 102, 15545–15550 (2005).
- **clusterProfiler**: Wu T, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2, 100141 (2021).
- **ReactomePA**: Yu G, He QY. ReactomePA: an R/Bioconductor package for reactome pathway analysis and visualization. *Mol BioSyst* 12, 477–479 (2016).
- **ggplot2**: Wickham H. ggplot2: Elegant Graphics for Data Analysis. Springer (2016).
- **BioContainers**: da Veiga Leprevost F, et al. BioContainers: an open-source and community-driven framework for software standardization. *Bioinformatics* 33, 2580–2582 (2017).

The `test` and `test_full` profiles use data from [nf-core/test-datasets](https://github.com/nf-core/test-datasets) (GEO GSE147920 and GSE110004).

## How to cite

Citation metadata are in [CITATION.cff](CITATION.cff) (GitHub shows a "Cite this repository" button). DOI will be added at first release.

## License

[MIT](LICENSE) © Praveen Kumar Singh, The Miami Project to Cure Paralysis, University of Miami Miller School of Medicine.

## Contact

Questions, bugs and feature requests: please [open a GitHub issue](https://github.com/pks72/MiamiOmics-RNAseq/issues).
