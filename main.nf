#!/usr/bin/env nextflow
/*
    anndata-virtual-steps: scverse steps on AnnData that write only their own fields, composed and concatenated
    with VirtualiZarr references instead of copies.
*/
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_anndatasteps_pipeline'
include { ANNDATA_STEPS           } from './workflows/anndata_steps'

workflow {
    PIPELINE_INITIALISATION(params.input)
    ANNDATA_STEPS(PIPELINE_INITIALISATION.out.samples)
}
