/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALLELE_TAB — single-sample blast_allele_tab.R
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Formats one sample's raw blastn output into an allele table.
*/
process ALLELE_TAB {
    tag "$meta.id"
    label 'process_single'

    // tidyverse + optparse. CONFIRM 'digest' present or swap for a custom image.
    container 'https://depot.galaxyproject.org/singularity/r-tidyverse:1.2.1'

    input:
    tuple val(meta), path(blast_txt)

    output:
    tuple val(meta), path("${meta.id}_allele_tab.txt"), emit: allele_tab
    path "versions.yml"                                , emit: versions

    script:
    """
    blast_allele_tab.R \\
        --input ${blast_txt} \\
        --output ${meta.id}_allele_tab.txt \\
        --sample_id ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version | sed -n 's/^R version \\([0-9.]*\\).*/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    echo -e "sampleID\\tPPID\\tabsAbun\\trankAbun\\tpropAbun\\tnumUniqAlleles\\ttotAbunAllAlleles\\tqseqid\\tsseqid\\tpident\\tlength\\tmismatch\\tgapopen\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tqcovhsp" > ${meta.id}_allele_tab.txt
    echo -e "${meta.id}\\tOG0000001primerGroup0\\t100\\t1\\t1.0\\t1\\t100\\tseq1\\tcontig_1\\t100.0\\t200\\t0\\t0\\t1\\t200\\t1\\t200\\t0.0\\t370\\t100" >> ${meta.id}_allele_tab.txt
    echo '"${task.process}":' > versions.yml
    echo '    r-base: stub' >> versions.yml
    """
}