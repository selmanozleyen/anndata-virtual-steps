include { SCANPY_FILTER_CELLS              } from '../modules/nf-core/scanpy/filter_cells/main'
include { SCANPY_PCA                       } from '../modules/nf-core/scanpy/pca/main'
include { SCANPY_NEIGHBORS                 } from '../modules/nf-core/scanpy/neighbors/main'
include { SCANPY_UMAP                      } from '../modules/nf-core/scanpy/umap/main'
include { SQUIDPY_SPATIAL_NEIGHBORS_RADIUS } from '../modules/nf-core/squidpy/spatial_neighbors_radius/main'
include { ANNDATA_SELECT                   } from '../modules/nf-core/anndata/select/main'
include { ANNDATA_VIRTUALCONCAT            } from '../modules/nf-core/anndata/virtualconcat/main'
include { ANNDATA_VIRTUALCOMPOSE           } from '../modules/nf-core/anndata/virtualcompose/main'
include { ANNDATA_MATERIALIZE              } from '../modules/nf-core/anndata/materialize/main'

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
        // per sample: filter (an ordinary step + the names kept), SELECT them (new base); concat virtually; outputs; compose; UMAP on top
        f        = SCANPY_FILTER_CELLS(samples, filter)
        filtered = ANNDATA_SELECT(f.anndata.join(f.selection), [axis: 'obs', make_unique: false]).anndata
        concat   = ANNDATA_VIRTUALCONCAT(filtered.toSortedList { a, b -> a[0].id <=> b[0].id }.map { l -> [l*.get(0), l*.get(1)] }).anndata
        steps    = SQUIDPY_SPATIAL_NEIGHBORS_RADIUS(SCANPY_NEIGHBORS(SCANPY_PCA(concat, pca).anndata, neighbors).anndata, spatial).anndata
        result   = SCANPY_UMAP(ANNDATA_VIRTUALCOMPOSE(steps).anndata, umap).anndata
        ANNDATA_MATERIALIZE(result)  // the published result: one self-contained AnnData
    }

    emit:
    anndata = result  // [meta(id, fields), base, outputs]
}
