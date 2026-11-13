// Spliced alignment with STAR; unsorted BAM is sorted and indexed by SAMTOOLS_SORT_INDEX.
process STAR_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    container 'quay.io/biocontainers/star:2.7.11b--h43eeafb_2'
    conda 'bioconda::star=2.7.11b'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}.Aligned.out.bam"), emit: bam
    tuple val(meta), path("${meta.id}.Log.final.out"),   emit: log_final
    tuple val(meta), path("${meta.id}.SJ.out.tab"),      emit: sj
    path 'versions.yml',                                 emit: versions

    script:
    """
    STAR --runMode alignReads \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${index} \\
        --readFilesIn ${reads} \\
        --readFilesCommand gunzip -c \\
        --outFileNamePrefix ${meta.id}. \\
        --outSAMtype BAM Unsorted \\
        --outSAMattributes NH HI AS nM \\
        --outSAMattrRGline ID:${meta.id} SM:${meta.id} \\
        --outSAMstrandField intronMotif \\
        ${params.star_extra_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version | sed 's/STAR_//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.Aligned.out.bam ${meta.id}.Log.final.out ${meta.id}.SJ.out.tab
    printf '"%s":\\n    star: stub\\n' "${task.process}" > versions.yml
    """
}
