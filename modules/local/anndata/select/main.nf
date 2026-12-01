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
        shapes: Map,
        n_vars: Integer?,
        names: Path,           // obs (or var) names, one per line
        axis: String,          // obs | var
        make_unique: Boolean,  // repeated names are an error unless true
        output_prefix: String?
    )

    stage:
    stageAs outputs, 'outputs/*'

    output:
    record(
        id: id,
        meta: meta,
        base: file("${task.ext.prefix}.zarr"),
        outputs: [].toSet(),
        fields: fields,
        shapes: shapes,
        n_vars: axis == 'var' ? null : n_vars   // the names are data: a var selection's length is unknown here
    )

    topic:
    record(process: "${task.process}", tool: 'anndata', version: file('version.txt').text.trim()) >> 'versions'

    script:
    if (!(axis in ['obs', 'var'])) error("ANNDATA_SELECT: axis is obs or var, not '${axis}'")
    template('select.py')
}
