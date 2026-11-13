// Adapter and quality trimming with fastp (adapter auto-detection for SE and PE).
process FASTP {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0'
    conda 'bioconda::fastp=0.23.4'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.trimmed.fastq.gz'), emit: reads
    tuple val(meta), path('*.fastp.json'),       emit: json
    tuple val(meta), path('*.fastp.html'),       emit: html
    path 'versions.yml',                         emit: versions

    script:
    def prefix = meta.id
    def io = meta.single_end ?
        "-i ${reads[0]} -o ${prefix}.trimmed.fastq.gz" :
        "-i ${reads[0]} -I ${reads[1]} -o ${prefix}_1.trimmed.fastq.gz -O ${prefix}_2.trimmed.fastq.gz --detect_adapter_for_pe"
    """
    fastp ${io} \\
        --thread ${task.cpus} \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html \\
        ${params.trim_extra_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed 's/fastp //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    def outs = meta.single_end ? "${prefix}.trimmed.fastq.gz" : "${prefix}_1.trimmed.fastq.gz ${prefix}_2.trimmed.fastq.gz"
    """
    for f in ${outs}; do echo "" | gzip > \$f; done
    echo '{}' > ${prefix}.fastp.json
    touch ${prefix}.fastp.html
    printf '"%s":\\n    fastp: stub\\n' "${task.process}" > versions.yml
    """
}
