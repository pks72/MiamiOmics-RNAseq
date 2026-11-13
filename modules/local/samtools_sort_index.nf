// Coordinate-sort and index BAMs; flagstat feeds MultiQC.
process SAMTOOLS_SORT_INDEX {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'
    conda 'bioconda::samtools=1.21'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.flagstat"),                                     emit: flagstat
    path 'versions.yml',                                                              emit: versions

    script:
    // Leave ~1 GB headroom and split the rest across threads for sort buffers.
    def mem_per_thread = task.memory ? Math.max(256, ((task.memory.toMega() - 1024) / task.cpus) as long) : 768
    """
    samtools sort -@ ${task.cpus} -m ${mem_per_thread}M -o ${meta.id}.sorted.bam ${bam}
    samtools index -@ ${task.cpus} ${meta.id}.sorted.bam
    samtools flagstat -@ ${task.cpus} ${meta.id}.sorted.bam > ${meta.id}.flagstat

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sorted.bam ${meta.id}.sorted.bam.bai ${meta.id}.flagstat
    printf '"%s":\\n    samtools: stub\\n' "${task.process}" > versions.yml
    """
}
