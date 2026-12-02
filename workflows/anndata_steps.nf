nextflow.enable.types = true

include { AnnDataView                      } from '../subworkflows/local/utils_nfcore_anndatasteps_pipeline'
include { SCANPY_FILTERCELLS              } from '../modules/local/scanpy/filtercells/main'
include { SCANPY_PCA                       } from '../modules/local/scanpy/pca/main'
include { SCANPY_NEIGHBORS                 } from '../modules/local/scanpy/neighbors/main'
include { SCANPY_UMAP                      } from '../modules/local/scanpy/umap/main'
include { SQUIDPY_SPATIALNEIGHBORSRADIUS } from '../modules/local/squidpy/spatialneighborsradius/main'
include { ANNDATA_SELECT                   } from '../modules/local/anndata/select/main'
include { ANNDATA_VIRTUALCONCAT            } from '../modules/local/anndata/virtualconcat/main'
include { ANNDATA_VIRTUALCOMPOSE           } from '../modules/local/anndata/virtualcompose/main'
include { ANNDATA_MATERIALIZE              } from '../modules/local/anndata/materialize/main'

workflow ANNDATA_STEPS {
    take:
    inputs: Channel<AnnDataView>

    main:
    // Each step's params go into the record it gets (the module's input record); its output record drops them.
    // Field ids are anndata.acc JSON lists, named with scanpy's v2 preset. The spatial graph is built per input file
    // (obs["input_id"], added by the concatenation).
    filtered = SCANPY_FILTERCELLS(inputs.map { s -> s + record(min_genes: params.min_genes, min_counts: null, use: ['layers', null], out: ['obs', 'n_genes']) })
    selected = ANNDATA_SELECT(filtered.map { s -> s + record(axis: 'obs', make_unique: false) })
    concat   = ANNDATA_VIRTUALCONCAT(selected.collect().map { ss ->
        def sorted = ss.toSorted { a, b -> a.id <=> b.id }
        record(id: 'concat', meta: null, bases: sorted.collect { s -> s.base }.toList(), inputs: sorted)
    })
    pca       = SCANPY_PCA(concat.map { s -> s + record(n_comps: params.n_comps, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
    neighbors = SCANPY_NEIGHBORS(pca.map { s -> s + record(n_neighbors: 15, use: ['obsm', 'pca'], out: ['obsp', 'neighbors']) })
    spatial   = SQUIDPY_SPATIALNEIGHBORSRADIUS(neighbors.map { s -> s + record(spatial_key: 'spatial', library_key: 'input_id', radius: params.spatial_radius.toFloat(), key_added: 'spatial') })
    composed  = ANNDATA_VIRTUALCOMPOSE(spatial)
    umap      = SCANPY_UMAP(composed.map { s -> s + record(use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']) })
    result    = ANNDATA_MATERIALIZE(umap)  // one self-contained AnnData

    emit:
    result
}
