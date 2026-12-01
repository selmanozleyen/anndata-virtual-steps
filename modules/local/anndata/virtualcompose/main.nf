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
        shapes: Map,
        n_vars: Integer?,
        output_prefix: String?
    )

    stage:
    stageAs outputs, 'outputs/*'

    output:
    record(id: id, meta: meta, base: file("${task.ext.prefix}.json"), outputs: [].toSet(), fields: fields, shapes: shapes, n_vars: n_vars)

    topic:
    record(process: "${task.process}", tool: 'anndata', version: file('version.txt').text.trim()) >> 'versions'

    script:
    template('virtualcompose.py')
}
