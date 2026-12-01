include { declaration; checkFields; withWrites } from '../../../../subworkflows/local/utils_anndata'   // in nf-core: a plugin, like nf-schema

process SQUIDPY_SPATIAL_NEIGHBORS_RADIUS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores
    val args                                                           // the meta.yml `anndata.params`, all explicit

    output:
    tuple val(withWrites(meta, decl)), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    decl = declaration("${moduleDir}/meta.yml", args)
    checkFields(meta, task.process, decl)        // at task creation: a missing read fails before submission
    prefix = task.ext.prefix ?: "${meta.id}_spatial_neighbors"
    args_json = groovy.json.JsonOutput.toJson(args)
    template('spatial_neighbors_radius.py')
}
