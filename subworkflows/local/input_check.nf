/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INPUT_CHECK: parse & validate the samplesheet into per-sample channels.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Emits a channel of [ meta, hmas_fasta, assembly_fasta ] where meta.id == sample.
    A production nf-core pipeline would use the nf-schema plugin's samplesheetToList();
    this hand-rolled parser keeps the pipeline plugin-free and easy to read/audit.
*/

workflow INPUT_CHECK {
    take:
    samplesheet   // path to CSV

    main:
    ch_versions = Channel.empty()

    reads = Channel
        .fromPath(samplesheet, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            // --- validate required columns ---
            if (!row.sample || !row.hmas_fasta || !row.assembly_fasta) {
                error "Samplesheet row missing required field(s): ${row}"
            }
            def meta = [ id: row.sample ]
            def hmas = file(row.hmas_fasta,     checkIfExists: true)
            def asm  = file(row.assembly_fasta, checkIfExists: true)
            return [ meta, hmas, asm ]
        }

    emit:
    reads                       // [ meta, hmas_fasta, assembly_fasta ]
    versions = ch_versions
}