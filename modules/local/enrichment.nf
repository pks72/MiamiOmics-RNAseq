// Optional pathway analyses (fgsea on a GMT, GO/KEGG/Reactome ORA); each step reports its status.
process ENRICHMENT {
    tag "${contrast.id}"
    label 'process_low'
    container 'ghcr.io/pks72/miamiomics-rnaseq:1.0.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    tuple val(contrast), path(results)
    path gmt

    output:
    path "${contrast.id}.enrichment_status.tsv", emit: status
    path "${contrast.id}.*.tsv",                 emit: tables
    path 'versions.yml',                         emit: versions

    script:
    def gmt_arg = gmt.name != 'NO_FILE' ? "--gmt ${gmt}" : ''
    def org     = params.orgdb ? "--orgdb ${params.orgdb}" : ''
    def kegg    = params.kegg_organism ? "--kegg_organism ${params.kegg_organism}" : ''
    def react   = params.reactome_organism ? "--reactome_organism ${params.reactome_organism}" : ''
    """
    run_enrichment.R \\
        --results ${results} \\
        --id '${contrast.id}' \\
        --rank_metric ${params.rank_metric} \\
        --alpha ${params.alpha} \\
        --lfc_threshold ${params.lfc_threshold} \\
        --min_size ${params.enrichment_min_size} \\
        --max_size ${params.enrichment_max_size} \\
        --seed ${params.seed} \\
        --process_name '${task.process}' \\
        ${gmt_arg} ${org} ${kegg} ${react}
    """

    stub:
    def id = contrast.id
    """
    printf 'contrast\\tanalysis\\tstatus\\n${id}\\tfgsea\\tstub\\n' > ${id}.enrichment_status.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
