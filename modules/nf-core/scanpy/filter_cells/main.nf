include { declaration; withWrites } from 'plugin/nf-anndata'

process SCANPY_FILTER_CELLS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores
    val args                                                           // the meta.yml `anndata.params`, all explicit

    output:
    tuple val(new_meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    tuple val(new_meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), path("${prefix}.obs_names.txt"), emit: selection   // + the cells kept: ANNDATA_SELECT's input
    path "versions.yml", emit: versions, topic: versions

    script:
    decl = declaration(moduleDir, args)    // meta.yml `anndata:` resolved with args
    new_meta = withWrites(meta, decl)      // at task creation: a missing read or an overwrite fails before submission
    prefix = task.ext.prefix ?: "${meta.id}_filter_cells"
    decl_json = groovy.json.JsonOutput.toJson(groovy.json.JsonOutput.toJson(decl))   // a JSON string literal = a Python literal
    template('filter_cells.py')
}
