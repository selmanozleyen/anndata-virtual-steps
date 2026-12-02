#!/usr/bin/env nextflow
nextflow.enable.types = true
/*
    anndata-virtual-steps: scverse steps on AnnData that write only their own fields, composed and concatenated
    with VirtualiZarr references instead of copies.
*/
include { PIPELINE_INITIALISATION; AnnDataView } from './subworkflows/local/utils_nfcore_anndatasteps_pipeline'
include { ANNDATA_STEPS           } from './workflows/anndata_steps'
include { SCANPY_UMAP             } from './modules/local/scanpy/umap/main'

workflow {
    main:
    inputs = PIPELINE_INITIALISATION(params.input)
    if (params.entry == 'MISWIRED') {  // the strict parser has no -entry: a param picks the named workflow
        MISWIRED(inputs)
    }
    result = params.entry == 'MISWIRED' ? channel.empty() : ANNDATA_STEPS(inputs).flatMap { r -> [r] }   // a channel, like channel.empty()

    publish:
    anndata = result
}

output {
    anndata {  // the materialized AnnData: <outdir>/<id>.zarr
        path '.'
    }
}

// Demo of a miswired chain: UMAP with no PCA/neighbors before it. Fails at task creation, before anything is submitted.
// usage: nextflow run . --entry MISWIRED --input assets/inputs.csv --outdir results
workflow MISWIRED {
    take:
    inputs: Channel<AnnDataView>

    main:
    SCANPY_UMAP(inputs.map { s -> s + record(use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']) })
}
