include { SCANPY_FILTER_CELLS              } from '../modules/nf-core/scanpy/filter_cells/main'
include { SCANPY_PCA                       } from '../modules/nf-core/scanpy/pca/main'
include { SCANPY_NEIGHBORS                 } from '../modules/nf-core/scanpy/neighbors/main'
include { SCANPY_UMAP                      } from '../modules/nf-core/scanpy/umap/main'
include { SQUIDPY_SPATIAL_NEIGHBORS_RADIUS } from '../modules/nf-core/squidpy/spatial_neighbors_radius/main'
include { VIRTUAL_CONCAT                   } from '../modules/local/virtual_concat/main'
include { VIRTUAL_COMPOSE                  } from '../modules/local/virtual_compose/main'
include { zarrFields                       } from './fields.nf'

workflow {
    // the anndata params of each module: field names always explicit (scanpy v2-preset names)
    filter    = [min_genes: 45, min_counts: null, out: 'obs.n_genes']
    pca       = [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.pca']
    neighbors = [n_neighbors: 15, use: 'obsm.pca', out: 'obsp.neighbors']
    spatial   = [spatial_key: 'spatial', library_key: 'sample', radius: 50.0, key_added: 'spatial']
    umap      = [use: 'obsp.neighbors', rep: 'obsm.pca', out: 'obsm.umap']

    if (params.chain == 'good') {
        // per sample: filter (new base); concat virtually; outputs; compose; UMAP on top of the composed refs
        samples  = channel.fromPath(params.samples, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
        filtered = SCANPY_FILTER_CELLS(samples, filter).anndata
        concat   = VIRTUAL_CONCAT(filtered.toSortedList { a, b -> a[0].id <=> b[0].id }.map { l -> [l*.get(0), l*.get(1)] }).anndata
        steps    = SQUIDPY_SPATIAL_NEIGHBORS_RADIUS(SCANPY_NEIGHBORS(SCANPY_PCA(concat, pca).anndata, neighbors).anndata, spatial).anndata
        out      = SCANPY_UMAP(VIRTUAL_COMPOSE(steps).anndata, umap).anndata
    }
    else {  // miswired: UMAP first, fails before anything is submitted
        base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
        out  = SCANPY_NEIGHBORS(SCANPY_PCA(SCANPY_UMAP(base, umap).anndata, pca).anndata, neighbors).anndata
    }
    out.view { meta, b, outputs -> "fields: ${meta.fields}\nbase: ${b.name}\noutputs: ${outputs*.name}" }
}
