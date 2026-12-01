include { anndataStep } from 'plugin/nf-anndata'

process SCANPY_HIGHLY_VARIABLE_GENES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')   // base AnnData + earlier steps' output stores

    output:
    tuple val(fields.meta), path(base, includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*'), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    fields = anndataStep(meta, moduleDir, task.ext.args)   // meta.yml `anndata:` with ext.args; a miswired step fails here, unsubmitted
    prefix = task.ext.prefix ?: "${meta.id}_hvg"
    template('highly_variable_genes.py')
}
