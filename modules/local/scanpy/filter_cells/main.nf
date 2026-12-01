include { anndataStep } from 'plugin/nf-anndata'

process SCANPY_FILTER_CELLS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores

    output:
    tuple val(fields.meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    tuple val(fields.meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), path("${prefix}.obs_names.txt"), emit: selection   // + the cells kept: ANNDATA_SELECT's input
    path "versions.yml", emit: versions, topic: versions

    script:
    fields = anndataStep(meta, moduleDir, task.ext.args)   // meta.yml `anndata:` with ext.args; a miswired step fails here, unsubmitted
    prefix = task.ext.prefix ?: "${meta.id}_filter_cells"
    template('filter_cells.py')
}
