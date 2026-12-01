// base + outputs -> one AnnData as a kerchunk reference file (VirtualiZarr), nothing copied. It is the base for later steps.
process VIRTUAL_COMPOSE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')

    output:
    tuple val(meta), path("${prefix}.json"), val([]), emit: anndata

    script:
    prefix = task.ext.prefix ?: "${meta.id}_composed"
    "virtual_compose.py ${prefix}.json ${base} ${outputs}"
}
