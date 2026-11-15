// Adapter and quality trimming with fastp (adapter auto-detection for SE and PE).
process FASTP {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0'
    conda 'bioconda::fastp=0.23.4'

    input:
    tuple val(meta), path(reads, stageAs: 'raw/*')

    output:
    tuple val(meta), path('*.trimmed.fastq.gz'), emit: reads
    tuple val(meta), path('*.fastp.json'),       emit: json
    tuple val(meta), path('*.fastp.html'),       emit: html
    path 'versions.yml',                         emit: versions

    script:
    def prefix = meta.id
    def fq = [reads].flatten()   // list even for one file (single-end)
    // MultiQC names fastp samples after the input files, so link them to <sample>[_1|_2].fastq.gz first.
    def link = meta.single_end ?
        "ln -s ${fq[0]} ${prefix}.fastq.gz" :
        "ln -s ${fq[0]} ${prefix}_1.fastq.gz && ln -s ${fq[1]} ${prefix}_2.fastq.gz"
    def io = meta.single_end ?
        "-i ${prefix}.fastq.gz -o ${prefix}.trimmed.fastq.gz" :
        "-i ${prefix}_1.fastq.gz -I ${prefix}_2.fastq.gz -o ${prefix}_1.trimmed.fastq.gz -O ${prefix}_2.trimmed.fastq.gz --detect_adapter_for_pe"
    """
    ${link}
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
