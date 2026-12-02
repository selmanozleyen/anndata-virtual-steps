nextflow.enable.types = true

// base + outputs -> one AnnData as a kerchunk reference file (VirtualiZarr), nothing copied. It is the base for later steps.
process ANNDATA_VIRTUALCOMPOSE {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_composed" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
        output_prefix: String?
    )

    stage:
    stageAs outputs, 'outputs/*'

    output:
    record(id: id, meta: meta, base: file("${task.ext.prefix}.json"), outputs: [].toSet(), fields: fields)

    topic:
    record(process: "${task.process}", tool: 'anndata', version: eval('python -c "import anndata; print(anndata.__version__)"')) >> 'versions'

    script:
    """
    anndata-fields compose ${task.ext.prefix}.json ${base} ${outputs.join(' ')}
    """
}
