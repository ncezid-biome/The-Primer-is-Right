/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PRIMER_CATEGORIES — single-sample blast_primer_pair_categories.R
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Classifies one sample's allele table into sample_cat{A,B,Tie,NoMatch,NA}. Preserves
    the dplyr-vs-baseR cross-check (halts on disagreement) and the logic-fingerprint
    provenance hash, both scoped per sample.
    Output: a long-format <id>_sample_cat.txt with columns sampleID,PPID,sample_category.
*/
process PRIMER_CATEGORIES {
    tag "$meta.id"
    label 'process_single'

    container 'https://depot.galaxyproject.org/singularity/r-tidyverse:1.2.1'

    input:
    tuple val(meta), path(allele_tab)

    output:
    tuple val(meta), path("${meta.id}_sample_cat.txt")     , emit: sample_cat
    path "${meta.id}_provenance_log.txt"                   , emit: provenance
    path "versions.yml"                                    , emit: versions

    script:
    """
    blast_primer_pair_categories.R \\
        --input ${allele_tab} \\
        --output ${meta.id}_sample_cat.txt \\
        --sample_id ${meta.id} \\
        --provenance ${meta.id}_provenance_log.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version | sed -n 's/^R version \\([0-9.]*\\).*/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    echo -e "sampleID\\tPPID\\tsample_category" > ${meta.id}_sample_cat.txt
    echo -e "${meta.id}\\tOG0000001primerGroup0\\tsample_catA" >> ${meta.id}_sample_cat.txt
    echo "stub provenance for ${meta.id}" > ${meta.id}_provenance_log.txt
    echo '"${task.process}":' > versions.yml
    echo '    r-base: stub' >> versions.yml
    """
}