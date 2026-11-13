// Per-contrast Wald test, LFC shrinkage, result tables, volcano and MA plots.
process DESEQ2_CONTRAST {
    tag "${contrast.id}"
    label 'process_low'
    container 'ghcr.io/pks72/miamiomics-rnaseq:0.9.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    tuple val(contrast), path(dds)

    output:
    tuple val(contrast), path("${contrast.id}.deseq2_results.tsv"), emit: results
    path "${contrast.id}.deseq2_significant.tsv",                    emit: significant
    path "${contrast.id}.summary.tsv",                               emit: summary
    path "${contrast.id}.{volcano,ma}.{png,pdf}",                    emit: plots
    path 'versions.yml',                                             emit: versions

    script:
    """
    deseq2_contrast.R \\
        --dds ${dds} \\
        --id '${contrast.id}' \\
        --variable '${contrast.variable}' \\
        --target '${contrast.target}' \\
        --reference '${contrast.reference}' \\
        --alpha ${params.alpha} \\
        --lfc_threshold ${params.lfc_threshold} \\
        --shrink ${params.shrink} \\
        --process_name '${task.process}'
    """

    stub:
    def id = contrast.id
    """
    printf 'gene_id\\tgene_name\\tbaseMean\\tlog2FoldChange\\tlfcSE\\tstat\\tpvalue\\tpadj\\tlog2FoldChange_shrunk\\tdirection\\n' > ${id}.deseq2_results.tsv
    cp ${id}.deseq2_results.tsv ${id}.deseq2_significant.tsv
    printf 'contrast\\tn_up\\tn_down\\n${id}\\t0\\t0\\n' > ${id}.summary.tsv
    touch ${id}.volcano.png ${id}.volcano.pdf ${id}.ma.png ${id}.ma.pdf
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
