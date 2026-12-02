#!/usr/bin/env nextflow
nextflow.enable.types = true
/*
    An example pipeline built from the modules: filter each input file, concatenate them by reference, run PCA,
    neighbors and spatial neighbors, compose the results by reference, run UMAP on top, and materialize one AnnData.
    usage (from the repository root): nextflow run examples/spatial -profile test
*/
include { anndataView                    } from '../../subworkflows/anndata-virtual-steps/utils_anndata/main'
include { SCANPY_FILTER                  } from '../../subworkflows/anndata-virtual-steps/scanpy_filter/main'
include { ANNDATA_CONCAT                 } from '../../subworkflows/anndata-virtual-steps/anndata_concat/main'
include { SCANPY_PCA                     } from '../../modules/anndata-virtual-steps/scanpy/pca/main'
include { SCANPY_NEIGHBORS               } from '../../modules/anndata-virtual-steps/scanpy/neighbors/main'
include { SCANPY_UMAP                    } from '../../modules/anndata-virtual-steps/scanpy/umap/main'
include { SQUIDPY_SPATIALNEIGHBORSRADIUS } from '../../modules/anndata-virtual-steps/squidpy/spatialneighborsradius/main'
include { ANNDATA_VIRTUALCOMPOSE         } from '../../modules/anndata-virtual-steps/anndata/virtualcompose/main'
include { ANNDATA_MATERIALIZE            } from '../../modules/anndata-virtual-steps/anndata/materialize/main'

workflow {
    main:
    // the input CSV: id,anndata (one zarr AnnData per row)
    inputs = channel.fromList(file(params.input).splitCsv(header: true)).map { row -> anndataView(row.id, file(row.anndata)) }

    // Each step's params go into the record it gets; field ids are anndata.acc JSON lists (scanpy v2 names). The
    // spatial graph is built per input file (obs["input_id"], added by the concatenation).
    concat    = ANNDATA_CONCAT(SCANPY_FILTER(inputs, params.min_genes, null, AnnDataFields.X), 'concat')
    pca       = SCANPY_PCA(concat.map { v -> v + record(n_comps: params.n_comps, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
    neighbors = SCANPY_NEIGHBORS(pca.map { v -> v + record(n_neighbors: 15, use: ['obsm', 'pca'], out: ['obsp', 'neighbors']) })
    spatial   = SQUIDPY_SPATIALNEIGHBORSRADIUS(neighbors.map { v -> v + record(spatial_key: 'spatial', library_key: 'input_id', radius: params.spatial_radius.toFloat(), key_added: 'spatial') })
    composed  = ANNDATA_VIRTUALCOMPOSE(spatial)
    umap      = SCANPY_UMAP(composed.map { v -> v + record(use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']) })
    result    = ANNDATA_MATERIALIZE(umap)

    publish:
    anndata = result
}

output {
    anndata {  // <outdir>/concat.zarr
        path '.'
    }
}
