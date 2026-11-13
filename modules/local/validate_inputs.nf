process VALIDATE_INPUTS {
    tag "samplesheet"
    label 'process_single'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path samplesheet
    path metadata
    path contrasts

    output:
    path 'metadata_validated.tsv'  , emit: metadata
    path 'contrasts_validated.tsv' , emit: contrasts
    path 'input_validation.tsv'    , emit: report
    path 'versions.yml'            , emit: versions

    script:
    """
    validate_inputs.R \\
        --samplesheet ${samplesheet} \\
        --metadata ${metadata} \\
        --contrasts ${contrasts} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript --vanilla -e 'cat(as.character(getRversion()))')
        r-yaml: \$(Rscript --vanilla -e 'cat(as.character(packageVersion("yaml")))')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tgroup\\n' > metadata_validated.tsv
    printf 'contrast_id\\tvariable\\tgroup1\\tgroup2\\n' > contrasts_validated.tsv
    printf 'check\\tstatus\\n' > input_validation.tsv
    printf '"${task.process}":\\n    r-base: stub\\n' > versions.yml
    """
}
