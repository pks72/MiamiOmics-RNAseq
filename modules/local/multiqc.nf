// Aggregate FastQC, trimming, STAR, samtools and featureCounts reports.
process MULTIQC {
    label 'process_single'
    container 'quay.io/biocontainers/multiqc:1.25.1--pyhdfd78af_0'
    conda 'bioconda::multiqc=1.25.1'

    input:
    path files, stageAs: 'inputs/?/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data',        emit: data
    path 'versions.yml',        emit: versions

    script:
    """
    multiqc --force inputs

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/.*version //')
    END_VERSIONS
    """

    stub:
    """
    touch multiqc_report.html
    mkdir multiqc_data
    printf '"%s":\\n    multiqc: stub\\n' "${task.process}" > versions.yml
    """
}
