// Read-level quality control on raw FASTQ files.
process FASTQC {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'
    conda 'bioconda::fastqc=0.12.1'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.html'), emit: html
    tuple val(meta), path('*.zip'),  emit: zip
    path 'versions.yml',             emit: versions

    script:
    """
    fastqc --threads ${task.cpus} --quiet ${reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$(fastqc --version | sed 's/FastQC v//')
    END_VERSIONS
    """

    stub:
    """
    for r in ${reads}; do b=\$(basename \$r .fastq.gz); b=\${b%.fq.gz}; touch \${b}_fastqc.html \${b}_fastqc.zip; done
    printf '"%s":\\n    fastqc: stub\\n' "${task.process}" > versions.yml
    """
}
