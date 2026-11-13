process ALPHA_DIVERSITY {
    tag "alpha"
    label 'process_single'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path phyloseq_rds
    path contrasts

    output:
    path 'alpha_*.tsv'   , emit: results
    path '*.png'         , emit: plots
    path 'versions.yml'  , emit: versions

    script:
    """
    alpha_diversity.R \\
        --phyloseq ${phyloseq_rds} \\
        --contrasts ${contrasts} \\
        --measures '${params.alpha_measures}' \\
        --seed ${params.seed} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-phyloseq: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("phyloseq")))')
        r-ggplot2: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("ggplot2")))')
    END_VERSIONS
    """

    stub:
    """
    touch alpha_diversity_values.tsv alpha_pairwise_tests.tsv alpha_global_tests.tsv alpha_boxplots.png
    printf '"${task.process}":\\n    bioconductor-phyloseq: stub\\n' > versions.yml
    """
}
