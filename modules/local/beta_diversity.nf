process BETA_DIVERSITY {
    tag "beta"
    label 'process_low'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path phyloseq_rds
    path contrasts

    output:
    path 'beta_*.tsv'    , emit: results
    path '*.png'         , emit: plots
    path 'distances'     , emit: distances
    path 'versions.yml'  , emit: versions

    script:
    def formula = params.adonis_formula ? "--adonis_formula '${params.adonis_formula}'" : ''
    """
    beta_diversity.R \\
        --phyloseq ${phyloseq_rds} \\
        --contrasts ${contrasts} \\
        --distances '${params.beta_distances}' \\
        --permutations ${params.permutations} \\
        ${formula} \\
        --seed ${params.seed} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-vegan: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("vegan")))')
        bioconductor-phyloseq: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("phyloseq")))')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p distances
    touch beta_permanova_global.tsv beta_permanova_pairwise.tsv beta_betadisper.tsv beta_pcoa_bray.png
    printf '"${task.process}":\\n    r-vegan: stub\\n' > versions.yml
    """
}
