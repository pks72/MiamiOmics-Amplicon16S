process SUMMARY_REPORT {
    tag "html"
    label 'process_single'
    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-amplicon16s:0.9.0'

    input:
    path inputs, stageAs: 'inputs/*'
    path software_versions

    output:
    path 'amplicon16s_summary.html', emit: html
    path 'versions.yml'            , emit: versions

    script:
    """
    summary_report.R \\
        --input_dir inputs \\
        --versions ${software_versions} \\
        --pipeline_version '${workflow.manifest.version}' \\
        --output amplicon16s_summary.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript --vanilla -e 'cat(as.character(getRversion()))')
    END_VERSIONS
    """

    stub:
    """
    echo '<html><body>stub</body></html>' > amplicon16s_summary.html
    printf '"${task.process}":\\n    r-base: stub\\n' > versions.yml
    """
}
