# Outputs

All paths are relative to `--outdir`.

## Full mode (FASTQ to counts)

| Path | Contents |
|---|---|
| `qc/fastqc/` | FastQC HTML/zip per FASTQ |
| `trimming/` | fastp JSON/HTML or Trim Galore reports (trimmed FASTQ only with `--save_trimmed`) |
| `reference/star_index/` | STAR index (only with `--save_reference`) |
| `alignment/star_logs/` | `<sample>.Log.final.out`, `<sample>.SJ.out.tab` |
| `alignment/bam/` | `<sample>.sorted.bam`, `.bai`, `.flagstat` |
| `counts/featurecounts/` | per-sample featureCounts table and `.summary` |
| `counts/gene_counts.tsv` | merged matrix: `gene_id`, `gene_name`, one column per sample (input for `--mode downstream`) |
| `multiqc/multiqc_report.html` | aggregated QC across all of the above |

## Downstream (both modes)

| Path | Contents |
|---|---|
| `deseq2/model_qc/fit_summary.tsv` | design, gene filter, genes kept, dispersion fit, symbol source, model coefficients |
| `deseq2/model_qc/normalized_counts.tsv` | DESeq2 size-factor normalized counts (filtered genes) |
| `deseq2/model_qc/vst_counts.tsv` | variance-stabilized expression (for heatmaps, clustering, PCA) |
| `deseq2/model_qc/size_factors.tsv` | size factor and library size per sample |
| `deseq2/model_qc/pca.{png,pdf}`, `pca_coordinates.tsv` | PCA of the 500 most variable VST genes |
| `deseq2/model_qc/sample_distance_heatmap.{png,pdf}`, `sample_distances.tsv` | clustered Euclidean distances |
| `deseq2/model_qc/gene_annotation.tsv` | gene ID to symbol map used throughout |
| `deseq2/model_qc/dds.rds` | fitted `DESeqDataSet` for custom follow-up in R |
| `deseq2/lrt/` | `lrt_results.tsv`, `lrt_significant.tsv`, `lrt_summary.tsv` (with `--lrt true`) |
| `deseq2/contrasts/<id>/<id>.deseq2_results.tsv` | all tested genes: `gene_id`, `gene_name`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, `log2FoldChange_shrunk`, `direction` |
| `deseq2/contrasts/<id>/<id>.deseq2_significant.tsv` | rows with `direction` up/down |
| `deseq2/contrasts/<id>/<id>.{volcano,ma}.{png,pdf}` | volcano (MLE LFC vs p) and MA (shrunken LFC) plots |
| `deseq2/contrasts/<id>/<id>.summary.tsv` | counts of tested/significant/up/down genes and the shrinkage used |
| `exports/<id>/<id>.ipa_unfiltered.txt` | IPA upload, all tested genes |
| `exports/<id>/<id>.ipa_filtered.txt` | IPA upload, `padj < alpha` and `abs(log2FC) >= lfc_threshold` |
| `exports/<id>/<id>.rnk` | GSEA pre-ranked list (no header) |
| `pathways/<id>/<id>.enrichment_status.tsv` | `ok`/`skipped`/`failed` for each analysis, with reason |
| `pathways/<id>/<id>.fgsea.tsv` | fgsea results (with `--gmt`) |
| `pathways/<id>/<id>.go_bp_{up,down}.tsv` | GO BP over-representation (with `--orgdb`) |
| `pathways/<id>/<id>.kegg_{up,down}.tsv`, `.reactome_{up,down}.tsv` | with `--kegg_organism` / `--reactome_organism` |
| `report/rnaseq_report.html` | self-contained summary: parameters, model QC, LRT, per-contrast tables and plots, pathway status, software versions |

## Provenance

| Path | Contents |
|---|---|
| `pipeline_info/software_versions.yml` | tool and R package versions of every process that ran |
| `pipeline_info/execution_{report,timeline,trace}_*.{html,txt}` | Nextflow resource usage and timing |
| `pipeline_info/pipeline_dag_*.html` | workflow graph |
| `deseq2/model_qc/deseq2_fit.sessionInfo.txt` | R `sessionInfo()` of the model fit |
