/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CROSS_SAMPLE_COMP — primer_pair_cross_sample_comp.R (gather step)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Collects ALL per-sample category files + the oligo reference and produces the
    consistent/varied/missing PPID tables. This is inherently a gather (needs every
    sample), so it takes a *list* of category files staged into the work dir.
*/
process CROSS_SAMPLE_COMP {
    tag "cross_sample_comp"
    label 'process_low'

    container 'https://depot.galaxyproject.org/singularity/r-tidyverse:1.2.1'

    input:
    path sample_cat_files, stageAs: 'cats/*'   // all <id>_sample_cat.txt
    path oligo

    output:
    path "ppids_*.txt"  , emit: ppid_tables
    path "versions.yml" , emit: versions

    script:
    """
    primer_pair_cross_sample_comp.R \\
        --input_dir cats \\
        --oligo ${oligo} \\
        --output_dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(R --version | sed -n 's/^R version \\([0-9.]*\\).*/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    for f in ppids_consistent_catA ppids_consistent_catB ppids_consistent_catTie \\
             ppids_consistent_catNoMatch ppids_consistent_catNA ppids_varied ppids_missing; do
        echo -e "PPID\\tnumSampleIDs" > \${f}.txt
    done
    echo '"${task.process}":' > versions.yml
    echo '    r-base: stub' >> versions.yml
    """
}
