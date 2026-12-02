nextflow.enable.types = true

// base + outputs -> a permuted copy with the cells ordered by obs columns (stable): cells of a group end up together.
process ANNDATA_SORT {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_sorted" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
        by: List,              // obs columns as field ids, e.g. [['obs', 'cell_type']]
        output_prefix: String?
    )

    stage:
    stageAs base, 'base/*'          // the result may take the input's name
    stageAs outputs, 'outputs/*'

    output:
    record(id: id, meta: meta, base: file("${task.ext.prefix}.zarr"), outputs: [].toSet(), fields: fields)

    topic:
    record(process: "${task.process}", tool: 'anndata', version: eval('python -c "import anndata; print(anndata.__version__)"')) >> 'versions'

    script:
    def missing = by.findAll { f -> f[0] != 'obs' || !(f in fields) }
    if (missing) error("ANNDATA_SORT on '${id}': ${missing} are not obs columns of this AnnData; available: ${fields}")
    """
    anndata-fields sort ${task.ext.prefix}.zarr ${base} ${outputs.join(' ')} ${by.collect { f -> "--by ${f[1]}" }.join(' ')}
    """
}
