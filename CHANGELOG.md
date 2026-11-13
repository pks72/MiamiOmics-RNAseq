# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [0.9.0] - Unreleased

### Added
- `--mode full`: FastQC, fastp or Trim Galore trimming, STAR index build (or prebuilt index), STAR alignment, samtools sort/index/flagstat, per-sample featureCounts (per-sample strandedness, SE/PE), merged gene counts matrix, MultiQC.
- `--mode downstream`: counts matrix from this pipeline, nf-core/rnaseq (salmon/RSEM merged gene counts, featureCounts) or any gene x sample table.
- DESeq2 model with user design formula, contrast table, optional likelihood-ratio test, apeglm/ashr/normal LFC shrinkage; normalized counts, VST, PCA, sample-distance heatmap; per-contrast tables, volcano and MA plots.
- IPA-ready exports (filtered and unfiltered), GSEA `.rnk` files, optional fgsea (GMT), GO/KEGG/Reactome over-representation with per-analysis status reporting.
- Self-contained HTML summary report; `pipeline_info/software_versions.yml`.
- Platform profiles (Pegasus, Bridges-2, Jetstream2, Docker, Singularity, local, conda), `test` and `test_full` profiles, CI.
- docs/nf-core-rnaseq.md: running nf-core/rnaseq with these profiles and feeding its output into `--mode downstream`.
