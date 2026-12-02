#!/usr/bin/env nextflow
nextflow.enable.types = true
/*
    A miswired chain: UMAP with no PCA or neighbors before it. It stops when the UMAP task is created, before anything
    is submitted, naming the missing fields.
    usage (from the repository root): nextflow run examples/spatial/miswired.nf -profile test
*/
include { anndataView } from '../../subworkflows/anndata-virtual-steps/utils_anndata/main'
include { SCANPY_UMAP } from '../../modules/anndata-virtual-steps/scanpy/umap/main'

workflow {
    main:
    inputs = channel.fromList(file(params.input).splitCsv(header: true)).map { row -> anndataView(row.id, file(row.anndata)) }
    SCANPY_UMAP(inputs.map { v -> v + record(use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']) })
}
