/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN WORKFLOW: HMASALLELE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { INPUT_CHECK        } from '../subworkflows/local/input_check'
include { BLAST              } from '../modules/local/blast'
include { ALLELE_TAB         } from '../modules/local/allele_tab'
include { PRIMER_CATEGORIES  } from '../modules/local/primer_categories'
include { CROSS_SAMPLE_COMP  } from '../modules/local/cross_sample_comp'

workflow HMASALLELE {

    ch_versions = Channel.empty()

    // 1. Parse samplesheet -> [ meta, hmas_fasta, assembly_fasta ]
    INPUT_CHECK ( file(params.input) )
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)

    // 2. BLAST per sample (scatter)
    BLAST ( INPUT_CHECK.out.reads )
    ch_versions = ch_versions.mix(BLAST.out.versions.first())

    // 3. Allele table per sample (scatter)
    ALLELE_TAB ( BLAST.out.blast_txt )
    ch_versions = ch_versions.mix(ALLELE_TAB.out.versions.first())

    // 4. Per-sample classification (scatter)
    PRIMER_CATEGORIES ( ALLELE_TAB.out.allele_tab )
    ch_versions = ch_versions.mix(PRIMER_CATEGORIES.out.versions.first())

    // 5. Gather all per-sample category files -> cross-sample comparison
    //    .map to drop meta, .collect to wait for ALL samples before firing once.
    ch_all_cats = PRIMER_CATEGORIES.out.sample_cat
        .map { meta, f -> f }
        .collect()

    CROSS_SAMPLE_COMP ( ch_all_cats, file(params.oligo) )
    ch_versions = ch_versions.mix(CROSS_SAMPLE_COMP.out.versions)

    // 6. Collate software versions (nf-core convention)
    ch_versions
        .unique()
        .collectFile(name: 'collated_versions.yml', storeDir: "${params.outdir}/pipeline_info")

    emit:
    ppid_tables = CROSS_SAMPLE_COMP.out.ppid_tables
    versions    = ch_versions
}