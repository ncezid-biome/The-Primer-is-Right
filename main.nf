#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/hmasallele
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HMAS (Hierarchical Multiplex Amplicon Sequencing) allele categorization pipeline.
    Compares HMAS-derived unique sequences against matched ONT assemblies and classifies
    each primer pair (PPID) by how consistently its most-abundant allele matches the
    reference across samples.

    Github : https://github.com/YOURORG/hmasallele   (placeholder)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { HMASALLELE } from './workflows/hmasallele'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow {

    // Basic required-parameter validation. (A full nf-core pipeline would use
    // nf-validation / nf-schema plugin against nextflow_schema.json; kept lightweight
    // here so the pipeline runs without extra plugin installation.)
    if (!params.input)  { error "ERROR: --input (samplesheet CSV) is required." }
    if (!params.outdir) { error "ERROR: --outdir is required." }
    if (!params.oligo)  { error "ERROR: --oligo (2472primers oligo reference txt) is required." }

    HMASALLELE()
}