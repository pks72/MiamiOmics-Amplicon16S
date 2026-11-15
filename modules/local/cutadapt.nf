process CUTADAPT {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::cutadapt=5.2'
    container 'quay.io/biocontainers/cutadapt:5.2--py312hfabe715_2'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.trimmed_R{1,2}.fastq.gz'), emit: reads
    tuple val(meta), path('*.cutadapt.json')            , emit: json
    tuple val(meta), path('*.cutadapt.log')             , emit: log
    path 'versions.yml'                                 , emit: versions

    script:
    def prefix = meta.id
    // Linked adapters: the anchored 5' primer is required and the reverse complement
    // of the opposite primer is removed from the 3' end when the amplicon is shorter
    // than the read (read-through). Separate -g/-a adapters would remove only one of
    // the two per read (cutadapt default -n 1) and would count a read with only the
    // 3' sequence as 'trimmed', so primer-less pairs could pass --discard-untrimmed.
    def fwd_rc = reverseComplement(params.primer_fwd)
    def rev_rc = reverseComplement(params.primer_rev)
    // With --skip_cutadapt the reads are passed through (length filter only) so that
    // file naming and read counting stay identical for already-trimmed input.
    def adapters = params.skip_cutadapt ? '' :
        "-a '^${params.primer_fwd}...${rev_rc}' -A '^${params.primer_rev}...${fwd_rc}'"
    def discard = (params.cutadapt_discard_untrimmed && !params.skip_cutadapt) ? '--discard-untrimmed' : ''
    """
    cutadapt \\
        --cores ${task.cpus} \\
        ${adapters} \\
        -e ${params.cutadapt_error_rate} \\
        --minimum-length ${params.cutadapt_min_length} \\
        ${discard} \\
        --json ${prefix}.cutadapt.json \\
        -o ${prefix}.trimmed_R1.fastq.gz -p ${prefix}.trimmed_R2.fastq.gz \\
        ${reads[0]} ${reads[1]} > ${prefix}.cutadapt.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    echo '' | gzip > ${prefix}.trimmed_R1.fastq.gz
    echo '' | gzip > ${prefix}.trimmed_R2.fastq.gz
    echo '{"read_counts": {"input": 0, "output": 0}}' > ${prefix}.cutadapt.json
    touch ${prefix}.cutadapt.log
    printf '"${task.process}":\\n    cutadapt: stub\\n' > versions.yml
    """
}

// IUPAC-aware reverse complement for degenerate primers.
def reverseComplement(String seq) {
    def comp = [A:'T', T:'A', G:'C', C:'G', U:'A', R:'Y', Y:'R', S:'S', W:'W', K:'M', M:'K',
                B:'V', V:'B', D:'H', H:'D', N:'N', I:'N']
    return seq.toUpperCase().reverse().collect { c -> comp[c] ?: 'N' }.join('')
}
