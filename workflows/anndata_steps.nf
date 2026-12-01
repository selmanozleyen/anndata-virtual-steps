include { SCANPY_FILTER_CELLS              } from '../modules/nf-core/scanpy/filter_cells/main'
include { SCANPY_PCA                       } from '../modules/nf-core/scanpy/pca/main'
include { SCANPY_NEIGHBORS                 } from '../modules/nf-core/scanpy/neighbors/main'
include { SCANPY_UMAP                      } from '../modules/nf-core/scanpy/umap/main'
include { SQUIDPY_SPATIAL_NEIGHBORS_RADIUS } from '../modules/nf-core/squidpy/spatial_neighbors_radius/main'
include { VIRTUAL_CONCAT                   } from '../modules/local/virtual_concat/main'
include { VIRTUAL_COMPOSE                  } from '../modules/local/virtual_compose/main'

workflow ANNDATA_STEPS {
    take:
    samples  // channel: [meta(id, fields), base, outputs]

    main:
    // each module's anndata params: field names are always explicit (scanpy v2-preset names)
    filter    = [min_genes: params.min_genes, min_counts: null, out: 'obs.n_genes']
    pca       = [n_comps: params.n_comps, use: 'layers.log1p', mask: null, out: 'obsm.pca']
    neighbors = [n_neighbors: 15, use: 'obsm.pca', out: 'obsp.neighbors']
    spatial   = [spatial_key: 'spatial', library_key: 'sample', radius: params.spatial_radius, key_added: 'spatial']
    umap      = [use: 'obsp.neighbors', rep: 'obsm.pca', out: 'obsm.umap']

    if (params.miswired) {  // UMAP first: fails before anything is submitted
        result = SCANPY_NEIGHBORS(SCANPY_PCA(SCANPY_UMAP(samples, umap).anndata, pca).anndata, neighbors).anndata
    }
    else {
        // per sample: filter (new base); concat virtually; outputs; compose; UMAP on top of the composed refs
        filtered = SCANPY_FILTER_CELLS(samples, filter).anndata
        concat   = VIRTUAL_CONCAT(filtered.toSortedList { a, b -> a[0].id <=> b[0].id }.map { l -> [l*.get(0), l*.get(1)] }).anndata
        steps    = SQUIDPY_SPATIAL_NEIGHBORS_RADIUS(SCANPY_NEIGHBORS(SCANPY_PCA(concat, pca).anndata, neighbors).anndata, spatial).anndata
        result   = SCANPY_UMAP(VIRTUAL_COMPOSE(steps).anndata, umap).anndata
    }

    emit:
    anndata = result  // [meta(id, fields), base, outputs]
}
