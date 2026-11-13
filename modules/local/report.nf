// Self-contained HTML summary of the downstream analysis.
process REPORT {
    label 'process_single'
    container 'ghcr.io/pks72/miamiomics-rnaseq:1.0.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    path inputs, stageAs: 'inputs/*'

    output:
    path 'rnaseq_report.html', emit: html
    path 'versions.yml',       emit: versions

    script:
    """
    make_report.R --input_dir inputs --output rnaseq_report.html --version '${workflow.manifest.version}' --process_name '${task.process}'
    """

    stub:
    """
    touch rnaseq_report.html
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
