// Gene-level read counting per sample (per-sample strandedness and SE/PE are honoured).
process FEATURECOUNTS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/subread:2.0.6--he4a0461_2'
    conda 'bioconda::subread=2.0.6'

    input:
    tuple val(meta), path(bam), path(bai)
    path gtf

    output:
    tuple val(meta), path("${meta.id}.featureCounts.tsv"),         emit: counts
    tuple val(meta), path("${meta.id}.featureCounts.tsv.summary"), emit: summary
    path 'versions.yml',                                           emit: versions

    script:
    def strand = [unstranded: 0, forward: 1, reverse: 2][meta.strandedness]
    def paired = meta.single_end ? '' : '-p --countReadPairs'
    def extra  = params.gtf_extra_attributes ? "--extraAttributes ${params.gtf_extra_attributes}" : ''
    """
    featureCounts \\
        -T ${task.cpus} \\
        -a ${gtf} \\
        -t ${params.featurecounts_feature} \\
        -g ${params.featurecounts_group_by} \\
        -s ${strand} \\
        ${paired} \\
        ${extra} \\
        ${params.featurecounts_extra_args} \\
        -o ${meta.id}.featureCounts.tsv \\
        ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        subread: \$(featureCounts -v 2>&1 | grep -Eo 'v[0-9.]+' | sed 's/v//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.featureCounts.tsv ${meta.id}.featureCounts.tsv.summary
    printf '"%s":\\n    subread: stub\\n' "${task.process}" > versions.yml
    """
}
