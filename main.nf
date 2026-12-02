#!/usr/bin/env nextflow
nextflow.enable.types = true
/*
    anndata-virtual-steps: scverse steps on AnnData that write only their own fields, composed and concatenated
    with VirtualiZarr references instead of copies.
*/
include { PIPELINE_INITIALISATION; AnnDataView } from './subworkflows/local/utils_nfcore_anndatasteps_pipeline'
include { ANNDATA_STEPS                         } from './workflows/anndata_steps'
include { FILTER; SELECT; SORT; CONCAT; MISWIRED } from './workflows/toolbox'

// --entry picks a toolbox workflow (the strict parser has no -entry); without it, the example pipeline runs.
workflow {
    main:
    inputs = PIPELINE_INITIALISATION(params.input)
    if (params.entry == 'MISWIRED') {
        MISWIRED(inputs)
    }
    copies = params.entry == 'FILTER' ? FILTER(inputs)
        : params.entry == 'SELECT' ? SELECT(inputs)
        : params.entry == 'SORT' ? SORT(inputs)
        : channel.empty()
    concat = params.entry == 'CONCAT' ? CONCAT(inputs).flatMap { r -> [r] } : channel.empty()   // a channel, like channel.empty()
    result = params.entry ? channel.empty() : ANNDATA_STEPS(inputs).flatMap { r -> [r] }

    publish:
    anndata = result
    copies = copies
    concat = concat
}

output {
    anndata {  // the example pipeline: <outdir>/concat.zarr
        path '.'
    }
    copies {   // FILTER, SELECT, SORT: <outdir>/<id>_selected.zarr or <id>_sorted.zarr per input file
        path '.'
    }
    concat {   // CONCAT: <outdir>/concat.json, a reference file into the input files
        path '.'
    }
}
