include { SCANPY as PCA; SCANPY as NEIGHBORS; SCANPY as UMAP } from './scanpy.nf'
include { zarrFields } from './fields.nf'

workflow {
    base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
    pca = [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.X_pca']
    neighbors = [n_neighbors: 15, use: 'obsm.X_pca', out: 'obsp.neighbors']
    umap = [use: 'obsp.neighbors', rep: 'obsm.X_pca', out: 'obsm.X_umap']
    if (params.chain == 'good')
        out = UMAP(NEIGHBORS(PCA(base, 'pca', pca), 'neighbors', neighbors), 'umap', umap)
    else
        out = NEIGHBORS(PCA(UMAP(base, 'umap', umap), 'pca', pca), 'neighbors', neighbors)
    out.view { meta, b, deltas -> "fields: ${meta.fields}\ndeltas: ${deltas*.name}" }
}
