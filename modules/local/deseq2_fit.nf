// Fit the DESeq2 model; write normalized counts, VST, PCA and sample-distance outputs.
process DESEQ2_FIT {
    label 'process_medium'
    container 'ghcr.io/pks72/miamiomics-rnaseq:0.9.0'
    conda "${moduleDir}/../../containers/environment.yml"

    input:
    path counts
    path metadata
    path contrasts
    path gene_annotation

    output:
    path 'dds.rds',                       emit: dds
    path 'gene_annotation.tsv',           emit: annotation
    path 'normalized_counts.tsv',         emit: normalized
    path 'vst_counts.tsv',                emit: vst
    path 'fit_summary.tsv',               emit: summary
    path 'pca.{png,pdf}',                 emit: pca
    path 'sample_distance_heatmap.{png,pdf}', emit: heatmap
    path '*.tsv',                         emit: tables
    path '*.sessionInfo.txt',             emit: session
    path 'versions.yml',                  emit: versions

    script:
    def annot = gene_annotation.name != 'NO_FILE' ? "--gene_annotation ${gene_annotation}" : ''
    def orgdb = params.orgdb ? "--orgdb ${params.orgdb}" : ''
    """
    deseq2_fit.R \\
        --counts ${counts} \\
        --metadata ${metadata} \\
        --contrasts ${contrasts} \\
        --sample_col '${params.sample_col}' \\
        --design '${params.design}' \\
        --min_count ${params.min_count} \\
        --min_samples ${params.min_samples} \\
        --seed ${params.seed} \\
        --process_name '${task.process}' \\
        ${annot} ${orgdb}
    """

    stub:
    """
    touch dds.rds normalized_counts.tsv vst_counts.tsv pca.png pca.pdf sample_distance_heatmap.png sample_distance_heatmap.pdf deseq2_fit.sessionInfo.txt
    printf 'gene_id\\tgene_name\\n' > gene_annotation.tsv
    printf 'key\\tvalue\\nstub\\ttrue\\n' > fit_summary.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
