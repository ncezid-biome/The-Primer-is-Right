/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    BLAST  — per-sample blastn (replaces blast_batch.py's per-row loop)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Runs one blastn of the sample's HMAS final.unique.fasta (query) vs its ONT assembly
    (subject). -outfmt string is taken from params.blast_outfmt and MUST include qcovhsp
    (it does by default) because every downstream R step depends on that column.
*/
process BLAST {
    tag "$meta.id"
    label 'process_low'

    // Biocontainers BLAST+ image. Pin by digest for production.
    container 'https://depot.galaxyproject.org/singularity/blast:2.15.0--pl5321h6f7f691_1'

    input:
    tuple val(meta), path(query), path(subject)

    output:
    tuple val(meta), path("${meta.id}.txt"), emit: blast_txt
    path "versions.yml"                     , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    blastn \\
        -query ${query} \\
        -subject ${subject} \\
        -outfmt "${params.blast_outfmt}" \\
        -out ${meta.id}.txt \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version 2>&1 | sed -n 's/^blastn: //p')
    END_VERSIONS
    """

    // ---- STUB: exercised by `nextflow run ... -stub-run`. Produces a tiny, correctly
    // ---- shaped fake output so the DAG and downstream wiring can be validated in CI
    // ---- without BLAST installed or real data present.
    stub:
    """
    printf 'seq1=OG0000001primerGroup0=%s_S1;size=100\\tcontig_1\\t100.0\\t200\\t0\\t0\\t1\\t200\\t1\\t200\\t0.0\\t370\\t100\\n' ${meta.id} > ${meta.id}.txt
    echo '"${task.process}":' > versions.yml
    echo '    blast: stub' >> versions.yml
    """
}