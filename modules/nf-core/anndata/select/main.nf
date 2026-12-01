// base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat.
process ANNDATA_SELECT {
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*'), path(names)   // names: one per line
    val args                                                                       // [axis: 'obs' | 'var', make_unique: bool]

    output:
    tuple val(new_meta), path("${prefix}.zarr"), val([]), emit: anndata

    script:
    if (!(args.axis in ['obs', 'var'])) error("ANNDATA_SELECT: axis is obs or var, not '${args.axis}'")
    new_meta = args.axis == 'var' ? meta + [n_vars: null] : meta   // the names are data: a var selection's length is unknown here
    prefix = task.ext.prefix ?: "${meta.id}_selected"
    "anndata_select.py ${prefix}.zarr ${args.axis} ${names} ${args.make_unique} ${base} ${outputs}"
}
