process PICRUST2 {
    tag "picrust2"
    label 'process_medium'
    conda 'bioconda::picrust2=2.6.4'
    container 'quay.io/biocontainers/picrust2:2.6.4--pyhdfd78af_0'

    input:
    path fasta
    path counts

    output:
    path 'picrust2_output'  , emit: outdir
    path 'versions.yml'     , emit: versions

    script:
    // Predicted functions are inferred from 16S marker genes, not measured; treat as hypotheses.
    """
    picrust2_pipeline.py \\
        -s ${fasta} \\
        -i ${counts} \\
        -o picrust2_output \\
        -p ${task.cpus} \\
        --stratified \\
        --verbose

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picrust2: \$(picrust2_pipeline.py --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p picrust2_output
    touch picrust2_output/path_abun_unstrat.tsv.gz
    printf '"${task.process}":\\n    picrust2: stub\\n' > versions.yml
    """
}
