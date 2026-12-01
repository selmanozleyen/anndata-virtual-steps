// base + outputs -> one AnnData as a kerchunk reference file (VirtualiZarr), nothing copied. It is the base for later steps.
process ANNDATA_VIRTUALCOMPOSE {
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')

    output:
    tuple val(meta), path("${prefix}.json"), val([]), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_composed"
    template('virtualcompose.py')
}
