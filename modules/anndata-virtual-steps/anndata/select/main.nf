nextflow.enable.types = true

// base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat.
process ANNDATA_SELECT {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_selected" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
        names: Path,           // obs (or var) names, one per line
        axis: String,          // obs | var
        make_unique: Boolean,  // repeated names are an error unless true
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
    if (!(axis in ['obs', 'var'])) error("ANNDATA_SELECT: axis is obs or var, not '${axis}'")
    """
    anndata-fields select ${task.ext.prefix}.zarr ${names} ${base} ${outputs.join(' ')} --axis ${axis} ${make_unique ? '--make-unique' : ''}
    """
}
