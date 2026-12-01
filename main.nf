#!/usr/bin/env nextflow
/*
    anndata-virtual-steps: scverse steps on AnnData that write only their own fields, composed and concatenated
    with VirtualiZarr references instead of copies.
*/
include { paramsHelp; validateParameters; samplesheetToList } from 'plugin/nf-schema'
include { ANNDATA_STEPS                         } from './workflows/anndata_steps'
include { zarrFields                            } from './subworkflows/local/utils_anndata'

workflow {
    if (params.help) {
        log.info(paramsHelp())
        exit(0)
    }
    validateParameters()
    // samplesheet rows -> [meta, base, outputs]; meta.fields = what the base holds, read from its zarr metadata
    samples = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, anndata -> [meta + [fields: zarrFields(anndata)], anndata, []] }
    ANNDATA_STEPS(samples)
}
