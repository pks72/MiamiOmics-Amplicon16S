process PHYLOGENY {
    tag "${params.phylogeny_method}"
    label 'process_medium'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path fasta

    output:
    path 'ASV_tree.nwk'           , emit: tree
    path 'ASV_alignment.fasta'    , emit: alignment
    path 'phylogeny_summary.tsv'  , emit: summary
    path 'versions.yml'           , emit: versions

    script:
    """
    build_phylogeny.R \\
        --fasta ${fasta} \\
        --method ${params.phylogeny_method} \\
        --seed ${params.seed} \\
        --threads ${task.cpus} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-decipher: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("DECIPHER")))')
        r-phangorn: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("phangorn")))')
    END_VERSIONS
    """

    stub:
    """
    echo '(ASV000001:0.1);' > ASV_tree.nwk
    touch ASV_alignment.fasta phylogeny_summary.tsv
    printf '"${task.process}":\\n    r-phangorn: stub\\n' > versions.yml
    """
}
