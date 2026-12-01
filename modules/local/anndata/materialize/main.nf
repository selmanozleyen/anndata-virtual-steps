// base (+ outputs) -> one self-contained zarr AnnData: what gets published. The only full copy in the pipeline.
process ANNDATA_MATERIALIZE {
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')

    output:
    tuple val(meta), path("${prefix}.zarr"), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('materialize.py')
}
