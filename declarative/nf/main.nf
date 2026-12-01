include { SCANPY as SCANPY_PCA; SCANPY as SCANPY_NEIGHBORS; SCANPY as SCANPY_UMAP } from './scanpy.nf'
include { zarrFields } from './fields.nf'

// One AnnData as a kerchunk reference file (VirtualiZarr) into base + outputs, nothing copied. It is the base for later steps.
process VIRTUAL_COMPOSE {
    tag "${meta.id}"
    input: tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    output: tuple val(meta), path("${meta.id}.json"), val([])
    script: "python ${projectDir}/../virtual_compose.py ${meta.id}.json ${base} ${outputs}"
}

workflow {
    base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
    pca = [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.pca']   // scanpy v2-preset names
    neighbors = [n_neighbors: 15, use: 'obsm.pca', out: 'obsp.neighbors']
    umap = [use: 'obsp.neighbors', rep: 'obsm.pca', out: 'obsm.umap']
    if (params.chain == 'good')   // compose after NEIGHBORS, then UMAP on top of the composed store
        out = SCANPY_UMAP(VIRTUAL_COMPOSE(SCANPY_NEIGHBORS(SCANPY_PCA(base, 'pca', pca), 'neighbors', neighbors)), 'umap', umap)
    else
        out = SCANPY_NEIGHBORS(SCANPY_PCA(SCANPY_UMAP(base, 'umap', umap), 'pca', pca), 'neighbors', neighbors)
    out.view { meta, b, outputs -> "fields: ${meta.fields}\nbase: ${b.name}\noutputs: ${outputs instanceof List ? outputs*.name : outputs.name}" }
}
