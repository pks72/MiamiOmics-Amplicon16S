process DADA2_DENOISE {
    tag "all samples"
    label 'process_medium'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path reads, stageAs: 'reads/*'
    path cutadapt_json, stageAs: 'cutadapt/*'

    output:
    path 'ASV_table.tsv'            , emit: asv_table
    path 'ASV_seqs.fasta'           , emit: fasta
    path 'track_reads.tsv'          , emit: track
    path 'seqtab_nochim.rds'        , emit: seqtab
    path 'dada2_summary.tsv'        , emit: summary
    path '*.png'                    , emit: plots
    path 'dada2_sessionInfo.txt'    , emit: session
    path 'versions.yml'             , emit: versions

    script:
    """
    dada2_denoise.R \\
        --reads_dir reads \\
        --cutadapt_dir cutadapt \\
        --trunc_len_f ${params.trunc_len_f} \\
        --trunc_len_r ${params.trunc_len_r} \\
        --max_ee_f ${params.max_ee_f} \\
        --max_ee_r ${params.max_ee_r} \\
        --trunc_q ${params.trunc_q} \\
        --max_n ${params.max_n} \\
        --min_len ${params.min_len} \\
        --pool ${params.pool} \\
        --min_overlap ${params.min_overlap} \\
        --chimera_method ${params.chimera_method} \\
        --nbases ${params.learn_errors_nbases} \\
        --asv_min_len ${params.asv_min_len} \\
        --asv_max_len ${params.asv_max_len} \\
        --quality_plot_samples ${params.quality_plot_samples} \\
        --seed ${params.seed} \\
        --threads ${task.cpus} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript --vanilla -e 'cat(as.character(getRversion()))')
        bioconductor-dada2: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("dada2")))')
    END_VERSIONS
    """

    stub:
    """
    printf 'ASV_ID\\tsampleA\\n' > ASV_table.tsv
    printf '>ASV000001\\nACGT\\n' > ASV_seqs.fasta
    printf 'sample\\tinput\\n' > track_reads.tsv
    touch seqtab_nochim.rds dada2_summary.tsv dada2_sessionInfo.txt read_tracking.png
    printf '"${task.process}":\\n    bioconductor-dada2: stub\\n' > versions.yml
    """
}
