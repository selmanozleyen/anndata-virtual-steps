include { selectMeta } from 'plugin/nf-anndata'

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
    new_meta = selectMeta(meta, args.axis, names, args.make_unique)   // at task creation: repeats without make_unique fail here
    prefix = task.ext.prefix ?: "${meta.id}_selected"
    "select.py ${prefix}.zarr ${args.axis} ${names} ${args.make_unique} ${base} ${outputs}"
}
