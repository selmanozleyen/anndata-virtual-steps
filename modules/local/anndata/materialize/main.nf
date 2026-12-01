nextflow.enable.types = true

// base (+ outputs) -> one self-contained zarr AnnData: what gets published. The only full copy in the pipeline.
process ANNDATA_MATERIALIZE {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        output_prefix: String?
    )

    stage:
    stageAs outputs, 'outputs/*'

    output:
    record(id: id, meta: meta, anndata: file("${task.ext.prefix}.zarr"))

    topic:
    record(process: "${task.process}", tool: 'anndata', version: file('version.txt').text.trim()) >> 'versions'

    script:
    template('materialize.py')
}
