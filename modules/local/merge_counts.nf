// Merge per-sample featureCounts tables into one gene x sample matrix (gene_id, gene_name, samples...).
process MERGE_COUNTS {
    label 'process_single'
    container 'quay.io/biocontainers/python:3.12'
    conda 'conda-forge::python=3.12'

    input:
    path tables

    output:
    path 'gene_counts.tsv', emit: counts
    path 'versions.yml',    emit: versions

    script:
    """
    merge_featurecounts.py --output gene_counts.tsv ${tables}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'gene_id\\tgene_name\\n' > gene_counts.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
