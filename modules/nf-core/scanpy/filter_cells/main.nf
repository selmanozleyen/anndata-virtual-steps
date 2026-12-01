include { declaration; checkFields; withWrites } from 'plugin/nf-anndata'

process SCANPY_FILTER_CELLS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores
    val args                                                           // the meta.yml `anndata.params`, all explicit

    output:
    tuple val(withWrites(meta, decl)), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    tuple val(withWrites(meta, decl)), path("${prefix}.obs_names.txt"), emit: selection   // the cells kept, for ANNDATA_SELECT
    path "versions.yml", emit: versions, topic: versions

    script:
    decl = declaration("${moduleDir}/meta.yml", args)
    checkFields(meta, task.process, decl)        // at task creation: a missing read fails before submission
    prefix = task.ext.prefix ?: "${meta.id}_filter_cells"
    args_json = groovy.json.JsonOutput.toJson(args)
    template('filter_cells.py')
}
