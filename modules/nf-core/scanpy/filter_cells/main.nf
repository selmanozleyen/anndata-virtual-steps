include { declaration; checkFields; withWrites } from '../../../../subworkflows/local/utils_anndata'   // in nf-core: a plugin, like nf-schema

process SCANPY_FILTER_CELLS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores
    val args                                                           // the meta.yml `anndata.params`, all explicit

    output:
    tuple val(withWrites(meta, decl)), path('new/*', arity: '1'), val([]), emit: anndata   // a new base (reindexes obs)
    path "versions.yml", emit: versions, topic: versions

    script:
    decl = declaration("${moduleDir}/meta.yml", args)
    checkFields(meta, task.process, decl)        // at task creation: a missing read fails before submission
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    args_json = groovy.json.JsonOutput.toJson(args)
    template('filter_cells.py')
}
