// base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat.
process ANNDATA_SELECT {
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*'), path(names)   // names: one per line

    output:
    tuple val(new_meta), path("${prefix}.zarr"), val([]), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    args = task.ext.args ?: [axis: 'obs', make_unique: false]
    if (!(args.axis in ['obs', 'var'])) error("ANNDATA_SELECT: axis is obs or var, not '${args.axis}'")
    new_meta = args.axis == 'var' ? meta + [n_vars: null] : meta   // the names are data: a var selection's length is unknown here
    prefix = task.ext.prefix ?: "${meta.id}_selected"
    template('select.py')
}
