include { SCANPY_FILTER_CELLS              } from '../modules/local/scanpy/filter_cells/main'
include { SCANPY_PCA                       } from '../modules/local/scanpy/pca/main'
include { SCANPY_NEIGHBORS                 } from '../modules/local/scanpy/neighbors/main'
include { SCANPY_UMAP                      } from '../modules/local/scanpy/umap/main'
include { SQUIDPY_SPATIAL_NEIGHBORS_RADIUS } from '../modules/local/squidpy/spatial_neighbors_radius/main'
include { ANNDATA_SELECT                   } from '../modules/local/anndata/select/main'
include { ANNDATA_VIRTUALCONCAT            } from '../modules/local/anndata/virtualconcat/main'
include { ANNDATA_VIRTUALCOMPOSE           } from '../modules/local/anndata/virtualcompose/main'
include { ANNDATA_MATERIALIZE              } from '../modules/local/anndata/materialize/main'

workflow ANNDATA_STEPS {
    take:
    samples  // channel: [meta(id, fields), base, outputs]

    main:
    // per sample: filter (an ordinary step + the names kept), SELECT them (a new base); concat virtually; steps as
    // output stores; compose them as refs; UMAP on top; materialize the result. Params: conf/modules.config (ext.args).
    SCANPY_FILTER_CELLS(samples)
    ANNDATA_SELECT(SCANPY_FILTER_CELLS.out.selection)
    ANNDATA_VIRTUALCONCAT(ANNDATA_SELECT.out.anndata.toSortedList { a, b -> a[0].id <=> b[0].id }.map { l -> l.transpose().take(2) })
    SCANPY_PCA(ANNDATA_VIRTUALCONCAT.out.anndata)
    SCANPY_NEIGHBORS(SCANPY_PCA.out.anndata)
    SQUIDPY_SPATIAL_NEIGHBORS_RADIUS(SCANPY_NEIGHBORS.out.anndata)
    ANNDATA_VIRTUALCOMPOSE(SQUIDPY_SPATIAL_NEIGHBORS_RADIUS.out.anndata)
    SCANPY_UMAP(ANNDATA_VIRTUALCOMPOSE.out.anndata)
    ANNDATA_MATERIALIZE(SCANPY_UMAP.out.anndata)

    emit:
    anndata = SCANPY_UMAP.out.anndata  // [meta(id, fields), base, outputs]
}
