process DIFFERENTIAL_ABUNDANCE {
    tag "ALDEx2 ${params.da_rank}"
    label 'process_medium'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path phyloseq_rds
    path contrasts

    output:
    path 'aldex2_*.tsv'  , emit: results
    path '*.png'         , emit: plots, optional: true
    path 'versions.yml'  , emit: versions

    script:
    """
    aldex2_da.R \\
        --phyloseq ${phyloseq_rds} \\
        --contrasts ${contrasts} \\
        --rank ${params.da_rank} \\
        --min_prevalence ${params.da_min_prevalence} \\
        --mc_samples ${params.aldex_mc_samples} \\
        --denom ${params.aldex_denom} \\
        --seed ${params.seed} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-aldex2: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("ALDEx2")))')
    END_VERSIONS
    """

    stub:
    """
    touch aldex2_summary.tsv aldex2_stub_contrast.tsv
    printf '"${task.process}":\\n    bioconductor-aldex2: stub\\n' > versions.yml
    """
}
