include { declaration; withWrites } from 'plugin/nf-anndata'

process SQUIDPY_SPATIAL_NEIGHBORS_RADIUS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores
    val args                                                           // the meta.yml `anndata.params`, all explicit

    output:
    tuple val(new_meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    decl = declaration(moduleDir, args)    // meta.yml `anndata:` resolved with args
    new_meta = withWrites(meta, decl)      // at task creation: a missing read or an overwrite fails before submission
    prefix = task.ext.prefix ?: "${meta.id}_spatial_neighbors"
    decl_json = groovy.json.JsonOutput.toJson(groovy.json.JsonOutput.toJson(decl))   // a JSON string literal = a Python literal
    template('spatial_neighbors_radius.py')
}
