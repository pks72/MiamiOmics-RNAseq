// Build a STAR genome index from FASTA + GTF. genomeSAindexNbases is scaled to genome size
// (STAR manual: min(14, log2(GenomeLength)/2 - 1)) unless --star_sa_index_nbases is set.
process STAR_GENOMEGENERATE {
    tag "${fasta.baseName}"
    label 'process_high'
    container 'quay.io/biocontainers/star:2.7.11b--h43eeafb_2'
    conda 'bioconda::star=2.7.11b'

    input:
    path fasta
    path gtf

    output:
    path 'star_index',   emit: index
    path 'versions.yml', emit: versions

    script:
    def sa = params.star_sa_index_nbases ?: ''
    def mem = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes() - 100000000}" : ''
    """
    SA="${sa}"
    if [ -z "\$SA" ]; then
        LEN=\$(grep -v '^>' ${fasta} | tr -d '\\n' | wc -c)
        SA=\$(awk -v L="\$LEN" 'BEGIN { v = int(log(L)/log(2)/2 - 1); if (v > 14) v = 14; if (v < 4) v = 4; print v }')
    fi
    mkdir star_index
    STAR --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_index \\
        --genomeFastaFiles ${fasta} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang ${params.star_sjdb_overhang} \\
        --genomeSAindexNbases \$SA \\
        ${mem}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version | sed 's/STAR_//')
    END_VERSIONS
    """

    stub:
    """
    mkdir star_index
    touch star_index/SA star_index/Genome star_index/chrNameLength.txt
    printf '"%s":\\n    star: stub\\n' "${task.process}" > versions.yml
    """
}
