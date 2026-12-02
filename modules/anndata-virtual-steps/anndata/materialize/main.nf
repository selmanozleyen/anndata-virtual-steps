nextflow.enable.types = true

// base + outputs -> one self-contained zarr AnnData: the published result (plain anndata zarr).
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
    stageAs base, 'base/*'          // the result may take the input's name
    stageAs outputs, 'outputs/*'

    output:
    record(id: id, meta: meta, anndata: file("${task.ext.prefix}.zarr"))

    topic:
    record(process: "${task.process}", tool: 'anndata', version: eval('python -c "import anndata; print(anndata.__version__)"')) >> 'versions'

    script:
    """
    anndata-fields materialize ${task.ext.prefix}.zarr ${base} ${outputs.join(' ')}
    """
}
