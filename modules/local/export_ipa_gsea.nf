// IPA-ready (filtered + unfiltered) tables and a GSEA .rnk file per contrast.
process EXPORT_IPA_GSEA {
    tag "${contrast.id}"
    label 'process_single'
    container 'ghcr.io/pks72/miamiomics-rnaseq:0.9.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    tuple val(contrast), path(results)

    output:
    path "${contrast.id}.ipa_{filtered,unfiltered}.txt", emit: ipa
    path "${contrast.id}.rnk",                           emit: rnk
    path "${contrast.id}.export_summary.tsv",            emit: summary
    path 'versions.yml',                                 emit: versions

    script:
    """
    export_ipa_gsea.R \\
        --results ${results} \\
        --id '${contrast.id}' \\
        --lfc_column ${params.ipa_lfc_column} \\
        --alpha ${params.alpha} \\
        --lfc_threshold ${params.lfc_threshold} \\
        --rank_metric ${params.rank_metric} \\
        --rank_id ${params.rank_id} \\
        --process_name '${task.process}'
    """

    stub:
    def id = contrast.id
    """
    touch ${id}.ipa_filtered.txt ${id}.ipa_unfiltered.txt ${id}.rnk
    printf 'contrast\\n${id}\\n' > ${id}.export_summary.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
