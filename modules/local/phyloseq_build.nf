process PHYLOSEQ_BUILD {
    tag "phyloseq"
    label 'process_low'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path asv_table
    path taxonomy
    path tree
    path metadata

    output:
    path 'phyloseq_unfiltered.rds'      , emit: unfiltered
    path 'phyloseq_filtered.rds'        , emit: filtered
    path 'phyloseq_rarefied.rds'        , emit: rarefied
    path 'picrust2_input/ASV_seqs.fasta', emit: picrust_fasta
    path 'picrust2_input/ASV_counts.tsv', emit: picrust_table
    path 'relative_abundance_*.tsv'     , emit: relabund
    path 'taxa_filtering_audit.tsv'     , emit: audit
    path 'phyloseq_summary.tsv'         , emit: summary
    path '*.png'                        , emit: plots
    path 'versions.yml'                 , emit: versions

    script:
    def tree_arg = tree.name != 'NO_FILE' ? "--tree ${tree}" : ''
    """
    build_phyloseq.R \\
        --asv_table ${asv_table} \\
        --taxonomy ${taxonomy} \\
        --metadata ${metadata} \\
        ${tree_arg} \\
        --keep_kingdom '${params.keep_kingdom}' \\
        --remove_mitochondria ${params.remove_mitochondria} \\
        --remove_chloroplast ${params.remove_chloroplast} \\
        --min_sample_depth ${params.min_sample_depth} \\
        --rarefy_depth ${params.rarefy_depth} \\
        --seed ${params.seed} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-phyloseq: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("phyloseq")))')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p picrust2_input
    touch phyloseq_unfiltered.rds phyloseq_filtered.rds phyloseq_rarefied.rds
    touch picrust2_input/ASV_seqs.fasta picrust2_input/ASV_counts.tsv
    touch relative_abundance_Genus.tsv taxa_filtering_audit.tsv phyloseq_summary.tsv taxa_barplot.png
    printf '"${task.process}":\\n    bioconductor-phyloseq: stub\\n' > versions.yml
    """
}
