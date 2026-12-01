include { STEP as SCANPY_PCA; STEP as SCANPY_NEIGHBORS; STEP as SCANPY_UMAP; STEP as SQUIDPY_SPATIAL_NEIGHBORS_RADIUS; REINDEX as SCANPY_FILTER_CELLS } from './step.nf'
include { zarrFields; concatFields } from './fields.nf'

// One AnnData as a kerchunk reference file (VirtualiZarr) into base + outputs, nothing copied. It is the base for later steps.
process VIRTUAL_COMPOSE {
    tag "${meta.id}"
    input: tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    output: tuple val(meta), path('composed.json'), val([])
    script: "virtual_compose.py composed.json ${base} ${outputs}"
}

// Samples with the same var_names -> one AnnData concatenated along obs, as kerchunk refs (VirtualiZarr#1111 idea:
// per-inner-chunk refs, re-encoded partial seams, rectilinear chunk grid). Takes bases only (no outputs).
process VIRTUAL_CONCAT {
    input: tuple val(metas), path(bases, stageAs: 'in?/*')
    output: tuple val([id: 'concat', fields: concatFields(metas).unique().sort()]), path('concat.json'), val([])
    script: "virtual_concat.py concat.json ${bases}"
}

workflow {
    base = channel.fromPath(params.input, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
    filter = [min_genes: 45, min_counts: null, out: 'obs.n_genes']   // reindexes obs: a new base
    pca = [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.pca']   // scanpy v2-preset names
    neighbors = [n_neighbors: 15, use: 'obsm.pca', out: 'obsp.neighbors']
    umap = [use: 'obsp.neighbors', rep: 'obsm.pca', out: 'obsm.umap']
    spatial = [spatial_key: 'spatial', library_key: 'sample', radius: 50.0, key_added: 'spatial']
    if (params.chain == 'good') {  // per sample: filter (new base); concat virtually; outputs; compose; UMAP on top
        samples = channel.fromPath(params.samples, type: 'dir').map { b -> [[id: b.baseName, fields: zarrFields(b)], b, []] }
        filtered = SCANPY_FILTER_CELLS(samples, 'scanpy/filter_cells', filter)
        concat = VIRTUAL_CONCAT(filtered.toSortedList { a, b -> a[0].id <=> b[0].id }.map { l -> [l*.get(0), l*.get(1)] })
        out = SCANPY_UMAP(VIRTUAL_COMPOSE(SQUIDPY_SPATIAL_NEIGHBORS_RADIUS(SCANPY_NEIGHBORS(SCANPY_PCA(
            concat, 'scanpy/pca', pca), 'scanpy/neighbors', neighbors), 'squidpy/spatial_neighbors_radius', spatial)),
            'scanpy/umap', umap)
    }
    else
        out = SCANPY_NEIGHBORS(SCANPY_PCA(SCANPY_UMAP(base, 'scanpy/umap', umap), 'scanpy/pca', pca), 'scanpy/neighbors', neighbors)
    out.view { meta, b, outputs -> "fields: ${meta.fields}\nbase: ${b.name}\noutputs: ${outputs*.name}" }
}
