include { SCANPY as PCA; SCANPY as NEIGHBORS; SCANPY as UMAP } from './scanpy.nf'
include { zarrFields } from './fields.nf'

workflow {
    base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
    if (params.chain == 'good')
        out = UMAP(NEIGHBORS(PCA(base, 'pca', [n_comps: 30, layer: 'log1p']), 'neighbors', [:]), 'umap', [:])
    else
        out = NEIGHBORS(PCA(UMAP(base, 'umap', [:]), 'pca', [:]), 'neighbors', [:])
    out.view { meta, b, deltas -> "fields: ${meta.fields}\ndeltas: ${deltas*.name}" }
}
