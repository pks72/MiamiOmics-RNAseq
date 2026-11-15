// Adapter and quality trimming with Trim Galore (Cutadapt wrapper).
process TRIMGALORE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/trim-galore:0.6.10--hdfd78af_1'
    conda 'bioconda::trim-galore=0.6.10'

    input:
    tuple val(meta), path(reads, stageAs: 'raw/*')   // staged in raw/ so the links below cannot clash with input names

    output:
    tuple val(meta), path('*.trimmed.fastq.gz'),    emit: reads
    tuple val(meta), path('*trimming_report.txt'),  emit: log
    path 'versions.yml',                            emit: versions

    script:
    def prefix = meta.id
    def fq = [reads].flatten()   // list even for one file (single-end)
    // Trim Galore uses up to ~4 cores per --cores unit; keep it modest.
    def cores = Math.max(1, (task.cpus as int).intdiv(4))
    if (meta.single_end) {
        """
        ln -s ${fq[0]} ${prefix}.fastq.gz
        trim_galore --cores ${cores} --gzip ${params.trim_extra_args} ${prefix}.fastq.gz
        mv ${prefix}_trimmed.fq.gz ${prefix}.trimmed.fastq.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            trimgalore: \$(trim_galore --version | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
            cutadapt: \$(cutadapt --version)
        END_VERSIONS
        """
    } else {
        """
        ln -s ${fq[0]} ${prefix}_1.fastq.gz
        ln -s ${fq[1]} ${prefix}_2.fastq.gz
        trim_galore --cores ${cores} --gzip --paired ${params.trim_extra_args} ${prefix}_1.fastq.gz ${prefix}_2.fastq.gz
        mv ${prefix}_1_val_1.fq.gz ${prefix}_1.trimmed.fastq.gz
        mv ${prefix}_2_val_2.fq.gz ${prefix}_2.trimmed.fastq.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            trimgalore: \$(trim_galore --version | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
            cutadapt: \$(cutadapt --version)
        END_VERSIONS
        """
    }

    stub:
    def prefix = meta.id
    def outs = meta.single_end ? "${prefix}.trimmed.fastq.gz" : "${prefix}_1.trimmed.fastq.gz ${prefix}_2.trimmed.fastq.gz"
    """
    for f in ${outs}; do echo "" | gzip > \$f; done
    touch ${prefix}.fastq.gz_trimming_report.txt
    printf '"%s":\\n    trimgalore: stub\\n' "${task.process}" > versions.yml
    """
}
