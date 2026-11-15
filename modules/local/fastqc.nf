// Read-level quality control on raw FASTQ files.
process FASTQC {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'
    conda 'bioconda::fastqc=0.12.1'

    input:
    tuple val(meta), path(reads, stageAs: 'raw/*')

    output:
    tuple val(meta), path('*.html'), emit: html
    tuple val(meta), path('*.zip'),  emit: zip
    path 'versions.yml',             emit: versions

    script:
    // Link reads to <sample>[_1|_2].fastq.gz so FastQC sample names match the other MultiQC modules.
    def names = meta.single_end ? ["${meta.id}.fastq.gz"] : ["${meta.id}_1.fastq.gz", "${meta.id}_2.fastq.gz"]
    def links = [[reads].flatten(), names].transpose().collect { r, n -> "ln -s ${r} ${n}" }.join('\n    ')
    """
    ${links}
    fastqc --threads ${task.cpus} --quiet ${names.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$(fastqc --version | sed 's/FastQC v//')
    END_VERSIONS
    """

    stub:
    def names = meta.single_end ? [meta.id] : ["${meta.id}_1", "${meta.id}_2"]
    """
    for b in ${names.join(' ')}; do touch \${b}_fastqc.html \${b}_fastqc.zip; done
    printf '"%s":\\n    fastqc: stub\\n' "${task.process}" > versions.yml
    """
}
