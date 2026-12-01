include { SCANPY as PCA; SCANPY as NEIGHBORS; SCANPY as UMAP } from './scanpy.nf'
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
        out = UMAP(VIRTUAL_COMPOSE(NEIGHBORS(PCA(base, 'pca', pca), 'neighbors', neighbors)), 'umap', umap)
    else
        out = NEIGHBORS(PCA(UMAP(base, 'umap', umap), 'pca', pca), 'neighbors', neighbors)
    out.view { meta, b, outputs -> "fields: ${meta.fields}\nbase: ${b.name}\noutputs: ${outputs instanceof List ? outputs*.name : outputs.name}" }
}
