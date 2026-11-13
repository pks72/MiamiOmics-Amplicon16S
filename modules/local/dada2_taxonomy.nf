process DADA2_TAXONOMY {
    tag "${tax_ref.name}"
    label 'process_medium'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path fasta
    path tax_ref
    path species_ref

    output:
    path 'ASV_taxonomy.tsv'         , emit: taxonomy
    path 'taxonomy_summary.tsv'     , emit: summary
    path 'reference_checksums.tsv'  , emit: checksums
    path 'versions.yml'             , emit: versions

    script:
    def species = species_ref.name != 'NO_FILE' ? "--species_ref ${species_ref}" : ''
    """
    dada2_taxonomy.R \\
        --fasta ${fasta} \\
        --tax_ref ${tax_ref} \\
        ${species} \\
        --tax_levels '${params.tax_levels}' \\
        --min_boot ${params.tax_min_boot} \\
        --seed ${params.seed} \\
        --threads ${task.cpus} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-dada2: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("dada2")))')
        taxonomy_reference: "${tax_ref.name}"
        species_reference: "${species_ref.name}"
    END_VERSIONS
    """

    stub:
    """
    printf 'ASV_ID\\tKingdom\\n' > ASV_taxonomy.tsv
    touch taxonomy_summary.tsv reference_checksums.tsv
    printf '"${task.process}":\\n    bioconductor-dada2: stub\\n' > versions.yml
    """
}
