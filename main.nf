#!/usr/bin/env nextflow
/*
 * MiamiOmics-RNAseq
 * Bulk RNA-seq from FASTQ (or a counts matrix) to differential expression and pathway-ready files.
 *   --mode full        FastQC -> fastp | Trim Galore -> STAR -> samtools -> featureCounts -> MultiQC -> downstream
 *   --mode downstream  counts matrix (this pipeline, nf-core/rnaseq or any gene x sample table) -> downstream
 * downstream = DESeq2 model + QC -> per-contrast DE -> IPA/GSEA exports -> optional enrichment -> HTML report
 * https://github.com/pks72/MiamiOmics-RNAseq
 */
nextflow.enable.dsl = 2

include { FASTQC              } from './modules/local/fastqc'
include { FASTP               } from './modules/local/fastp'
include { TRIMGALORE          } from './modules/local/trimgalore'
include { STAR_GENOMEGENERATE } from './modules/local/star_genomegenerate'
include { STAR_ALIGN          } from './modules/local/star_align'
include { SAMTOOLS_SORT_INDEX } from './modules/local/samtools_sort_index'
include { FEATURECOUNTS       } from './modules/local/featurecounts'
include { MERGE_COUNTS        } from './modules/local/merge_counts'
include { MULTIQC             } from './modules/local/multiqc'
include { DESEQ2_FIT          } from './modules/local/deseq2_fit'
include { DESEQ2_LRT          } from './modules/local/deseq2_lrt'
include { DESEQ2_CONTRAST     } from './modules/local/deseq2_contrast'
include { EXPORT_IPA_GSEA     } from './modules/local/export_ipa_gsea'
include { ENRICHMENT          } from './modules/local/enrichment'
include { REPORT              } from './modules/local/report'

def helpMessage() {
    log.info """
    MiamiOmics-RNAseq v${workflow.manifest.version}

    Usage:
      nextflow run pks72/MiamiOmics-RNAseq -profile <docker|singularity|pegasus|bridges2|jetstream2|local> --mode full \\
          --input samplesheet.csv --fasta genome.fa --gtf genes.gtf --metadata samples.tsv --contrasts contrasts.tsv --design '~ condition'
      nextflow run pks72/MiamiOmics-RNAseq -profile docker --mode downstream \\
          --counts gene_counts.tsv --metadata samples.tsv --contrasts contrasts.tsv --design '~ batch + condition'

    Key options (all parameters: docs/usage.md):
      --mode           full | downstream                       [${params.mode}]
      --input          CSV sample,fastq_1,fastq_2[,strandedness]  (full)
      --fasta/--gtf    reference for STAR index + featureCounts (full)
      --star_index     prebuilt STAR index directory (full, optional)
      --trimmer        fastp | trimgalore | none               [${params.trimmer}]
      --counts         counts matrix (downstream)
      --metadata       sample metadata TSV/CSV
      --contrasts      TSV/CSV with id, variable, target, reference
      --design         DESeq2 design formula                   [${params.design}]
      --lrt            also run an LRT against --lrt_reduced   [${params.lrt}]
      --orgdb          OrgDb for symbols + GO (e.g. org.Hs.eg.db)
      --gmt            GMT gene sets for fgsea
      --outdir         output directory                        [${params.outdir}]
    """.stripIndent()
}

// ---------------------------------------------------------------------------------------
// Parameter validation (fail early, with a clear message, before any task is submitted)
// ---------------------------------------------------------------------------------------
def validateParameters() {
    def errors = []
    if (!(params.mode in ['full', 'downstream']))            errors << "--mode must be 'full' or 'downstream' (got '${params.mode}')"
    if (!(params.trimmer in ['fastp', 'trimgalore', 'none'])) errors << "--trimmer must be fastp, trimgalore or none"
    if (!(params.shrink in ['apeglm', 'ashr', 'normal', 'none'])) errors << "--shrink must be apeglm, ashr, normal or none"
    if (!(params.strandedness in ['unstranded', 'forward', 'reverse'])) errors << "--strandedness must be unstranded, forward or reverse"
    if (!(params.rank_metric in ['signed_logp', 'stat', 'lfc_shrunk'])) errors << "--rank_metric must be signed_logp, stat or lfc_shrunk"
    if (params.mode == 'full') {
        if (!params.input) errors << "--input samplesheet is required in full mode"
        if (!params.gtf)   errors << "--gtf is required in full mode (featureCounts)"
        if (!params.star_index && !params.fasta) errors << "--fasta (or a prebuilt --star_index) is required in full mode"
        [params.fasta, params.gtf].findAll { it }.each { if (it.toString().endsWith('.gz')) errors << "${it}: please provide an uncompressed FASTA/GTF" }
    }
    if (params.mode == 'downstream') {
        ['counts', 'metadata', 'contrasts'].each { if (!params[it]) errors << "--${it} is required in downstream mode" }
    }
    if ((params.metadata as boolean) != (params.contrasts as boolean)) errors << "--metadata and --contrasts must be given together"
    if (errors) {
        errors.each { log.error it }
        error "Invalid parameters (see above). Run with --help for usage."
    }
}

// Samplesheet row -> [ meta, [ fastq_1, (fastq_2) ] ]
def parseSampleRow(row) {
    if (!row.sample || !row.fastq_1) error "Samplesheet rows need 'sample' and 'fastq_1': ${row}"
    if (row.sample =~ /\s/) error "Sample names must not contain spaces: '${row.sample}'"
    def strand = row.strandedness ?: params.strandedness
    if (!(strand in ['unstranded', 'forward', 'reverse'])) error "Sample ${row.sample}: strandedness must be unstranded, forward or reverse (got '${strand}')"
    // STAR (--readFilesCommand gunzip -c) and Trim Galore expect gzip-compressed FASTQ.
    [row.fastq_1, row.fastq_2].findAll { it }.each {
        if (!(it ==~ /.*\.(fastq|fq)\.gz$/)) error "Sample ${row.sample}: FASTQ files must be gzip-compressed (.fastq.gz or .fq.gz): ${it}"
    }
    def meta  = [ id: row.sample, single_end: !row.fastq_2, strandedness: strand ]
    def reads = [ file(row.fastq_1, checkIfExists: true) ]
    if (row.fastq_2) reads << file(row.fastq_2, checkIfExists: true)
    return [ meta, reads ]
}

def tableSep(path) { path.toString().toLowerCase().endsWith('.csv') ? ',' : '\t' }

// ---------------------------------------------------------------------------------------
// FASTQ -> gene counts
// ---------------------------------------------------------------------------------------
workflow RNASEQ_PREPROCESS {
    take:
    ch_reads   // [ meta, reads ]

    main:
    ch_versions = Channel.empty()
    ch_mqc      = Channel.empty()
    ch_gtf      = Channel.value(file(params.gtf, checkIfExists: true))

    if (!params.skip_fastqc) {
        FASTQC(ch_reads)
        ch_mqc      = ch_mqc.mix(FASTQC.out.zip.map { it[1] })
        ch_versions = ch_versions.mix(FASTQC.out.versions)
    }

    if (params.trimmer == 'fastp') {
        FASTP(ch_reads)
        ch_trimmed  = FASTP.out.reads
        ch_mqc      = ch_mqc.mix(FASTP.out.json.map { it[1] })
        ch_versions = ch_versions.mix(FASTP.out.versions)
    } else if (params.trimmer == 'trimgalore') {
        TRIMGALORE(ch_reads)
        ch_trimmed  = TRIMGALORE.out.reads
        ch_mqc      = ch_mqc.mix(TRIMGALORE.out.log.map { it[1] })
        ch_versions = ch_versions.mix(TRIMGALORE.out.versions)
    } else {
        ch_trimmed  = ch_reads
    }

    if (params.star_index) {
        ch_index = Channel.value(file(params.star_index, checkIfExists: true))
    } else {
        STAR_GENOMEGENERATE(file(params.fasta, checkIfExists: true), ch_gtf)
        ch_index    = STAR_GENOMEGENERATE.out.index
        ch_versions = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
    }

    STAR_ALIGN(ch_trimmed, ch_index)
    SAMTOOLS_SORT_INDEX(STAR_ALIGN.out.bam)
    FEATURECOUNTS(SAMTOOLS_SORT_INDEX.out.bam, ch_gtf)
    MERGE_COUNTS(FEATURECOUNTS.out.counts.map { it[1] }.collect())

    ch_mqc = ch_mqc
        .mix(STAR_ALIGN.out.log_final.map { it[1] })
        .mix(SAMTOOLS_SORT_INDEX.out.flagstat.map { it[1] })
        .mix(FEATURECOUNTS.out.summary.map { it[1] })
    ch_versions = ch_versions
        .mix(STAR_ALIGN.out.versions, SAMTOOLS_SORT_INDEX.out.versions, FEATURECOUNTS.out.versions, MERGE_COUNTS.out.versions)

    if (!params.skip_multiqc) {
        MULTIQC(ch_mqc.collect())
        ch_versions = ch_versions.mix(MULTIQC.out.versions)
    }

    emit:
    counts   = MERGE_COUNTS.out.counts
    versions = ch_versions
}

// ---------------------------------------------------------------------------------------
// Counts -> DESeq2 -> exports -> enrichment -> report
// ---------------------------------------------------------------------------------------
workflow RNASEQ_DOWNSTREAM {
    take:
    ch_counts
    ch_upstream_versions

    main:
    ch_metadata  = Channel.value(file(params.metadata, checkIfExists: true))
    ch_contr_file = Channel.value(file(params.contrasts, checkIfExists: true))
    ch_annot     = Channel.value(file(params.gene_annotation ?: "${projectDir}/assets/NO_FILE", checkIfExists: true))
    ch_gmt       = Channel.value(file(params.gmt ?: "${projectDir}/assets/NO_FILE", checkIfExists: true))

    ch_contrasts = Channel.fromPath(params.contrasts)
        .splitCsv(header: true, sep: tableSep(params.contrasts))
        .map { row ->
            ['id', 'variable', 'target', 'reference'].each { if (!row[it]) error "Contrasts file: column '${it}' missing or empty in ${row}" }
            if (!(row.id ==~ /[A-Za-z0-9._-]+/)) error "Contrast id '${row.id}' may only contain letters, digits, '.', '_' and '-'"
            [ id: row.id, variable: row.variable, target: row.target, reference: row.reference ]
        }

    DESEQ2_FIT(ch_counts, ch_metadata, ch_contr_file, ch_annot)
    ch_versions = ch_upstream_versions.mix(DESEQ2_FIT.out.versions)

    DESEQ2_CONTRAST(ch_contrasts.combine(DESEQ2_FIT.out.dds))
    EXPORT_IPA_GSEA(DESEQ2_CONTRAST.out.results)
    ch_versions = ch_versions.mix(DESEQ2_CONTRAST.out.versions.first(), EXPORT_IPA_GSEA.out.versions.first())

    ch_report = DESEQ2_FIT.out.summary
        .mix(DESEQ2_FIT.out.pca.flatten(), DESEQ2_FIT.out.heatmap.flatten())
        .mix(DESEQ2_CONTRAST.out.results.map { it[1] }, DESEQ2_CONTRAST.out.summary, DESEQ2_CONTRAST.out.plots.flatten())
        .mix(EXPORT_IPA_GSEA.out.summary)

    if (params.lrt) {
        DESEQ2_LRT(DESEQ2_FIT.out.dds)
        ch_versions = ch_versions.mix(DESEQ2_LRT.out.versions)
        ch_report   = ch_report.mix(DESEQ2_LRT.out.tables.flatten())
    }

    if (params.run_enrichment) {
        ENRICHMENT(DESEQ2_CONTRAST.out.results, ch_gmt)
        ch_versions = ch_versions.mix(ENRICHMENT.out.versions.first())
        ch_report   = ch_report.mix(ENRICHMENT.out.tables.flatten())
    }

    // Parameters + software versions go into the report as well as pipeline_info/.
    ch_params = Channel.of(params.findAll { k, v -> !(v instanceof Map) }.collect { k, v -> "${k}\t${v}" }.sort().join('\n'))
        .collectFile(name: 'params.tsv', newLine: true, seed: 'parameter\tvalue')
    ch_versions_file = ch_versions.map { it.text.trim() }.unique().collectFile(name: 'software_versions.yml', newLine: true, sort: true)
    REPORT(ch_report.mix(ch_params, ch_versions_file).collect())

    emit:
    versions = ch_versions.mix(REPORT.out.versions)
}

workflow {
    if (params.help) { helpMessage(); return }
    validateParameters()
    log.info "MiamiOmics-RNAseq v${workflow.manifest.version} | mode: ${params.mode} | outdir: ${params.outdir}" +
             (params.config_profile_name ? " | ${params.config_profile_name}" : '')

    ch_versions = Channel.empty()
    if (params.mode == 'full') {
        ch_reads = Channel.fromPath(params.input, checkIfExists: true)
            .splitCsv(header: true, sep: tableSep(params.input))
            .map { parseSampleRow(it) }
        // Sample names must be unique (technical replicates should be merged before the run).
        ch_reads.map { it[0].id }.toList().subscribe { ids ->
            def dups = ids.countBy { it }.findAll { k, v -> v > 1 }.keySet()
            if (dups) error "Duplicate sample names in --input: ${dups.join(', ')}. Concatenate technical replicates first."
        }
        RNASEQ_PREPROCESS(ch_reads)
        ch_counts   = RNASEQ_PREPROCESS.out.counts
        ch_versions = RNASEQ_PREPROCESS.out.versions
    } else {
        ch_counts = Channel.value(file(params.counts, checkIfExists: true))
    }

    if (params.metadata && params.contrasts) {
        RNASEQ_DOWNSTREAM(ch_counts, ch_versions)
        ch_versions = RNASEQ_DOWNSTREAM.out.versions
    } else {
        log.info "No --metadata/--contrasts given: stopping after the counts matrix."
    }

    ch_versions.map { it.text.trim() }.unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", newLine: true, sort: true)
}

workflow.onComplete {
    log.info(workflow.success ?
        "Done. Results in ${params.outdir} (report: ${params.outdir}/report/rnaseq_report.html)" :
        "Pipeline failed: see .nextflow.log and the work directory of the failed task.")
}
