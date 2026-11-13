// Omnibus likelihood-ratio test (full design vs --lrt_reduced).
process DESEQ2_LRT {
    label 'process_medium'
    container 'ghcr.io/pks72/miamiomics-rnaseq:0.9.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    path dds

    output:
    path 'lrt_*.tsv',    emit: tables
    path 'versions.yml', emit: versions

    script:
    """
    deseq2_lrt.R --dds ${dds} --reduced '${params.lrt_reduced}' --alpha ${params.alpha} --process_name '${task.process}'
    """

    stub:
    """
    touch lrt_results.tsv lrt_significant.tsv
    printf 'test\\tn_padj\\nLRT\\t0\\n' > lrt_summary.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
