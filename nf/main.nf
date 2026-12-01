include { STEP as SCANPY_PCA; STEP as SCANPY_NEIGHBORS; STEP as SCANPY_UMAP; STEP as SQUIDPY_SPATIAL_NEIGHBORS_KNN } from './step.nf'
include { zarrFields } from './fields.nf'

// One AnnData as a kerchunk reference file (VirtualiZarr) into base + outputs, nothing copied. It is the base for later steps.
process VIRTUAL_COMPOSE {
    tag "${meta.id}"
    input: tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    output: tuple val(meta), path("${meta.id}.json"), val([])
    script: "virtual_compose.py ${meta.id}.json ${base} ${outputs}"
}

workflow {
    base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
    pca = [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.pca']   // scanpy v2-preset names
    neighbors = [n_neighbors: 15, use: 'obsm.pca', out: 'obsp.neighbors']
    umap = [use: 'obsp.neighbors', rep: 'obsm.pca', out: 'obsm.umap']
    spatial = [spatial_key: 'spatial', library_key: 'batch', n_neighs: 6, key_added: 'spatial']
    if (params.chain == 'good')   // compose after NEIGHBORS, then UMAP on top of the composed store
        out = SCANPY_UMAP(VIRTUAL_COMPOSE(SQUIDPY_SPATIAL_NEIGHBORS_KNN(SCANPY_NEIGHBORS(SCANPY_PCA(base, 'scanpy/pca', pca),
            'scanpy/neighbors', neighbors), 'squidpy/spatial_neighbors_knn', spatial)), 'scanpy/umap', umap)
    else
        out = SCANPY_NEIGHBORS(SCANPY_PCA(SCANPY_UMAP(base, 'scanpy/umap', umap), 'scanpy/pca', pca), 'scanpy/neighbors', neighbors)
    out.view { meta, b, outputs -> "fields: ${meta.fields}\nbase: ${b.name}\noutputs: ${outputs*.name}" }
}
