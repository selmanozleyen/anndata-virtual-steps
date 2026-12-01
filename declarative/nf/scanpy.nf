include { declaration; checkFields; withWrites } from './fields.nf'

// One process for all scanpy modules here; an nf-core module would be one of these per tool.
// Each step writes outputs/<name>.zarr: base annotations + only the fields it declares.
process SCANPY {
    tag "${name} ${meta.id}"
    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    val name
    val args
    output:
    tuple val(withWrites(meta, name, args)), path("${base}", includeInputs: true), path('outputs/*', includeInputs: true)
    script:
    checkFields(meta, task.process, declaration(name, args))   // runs at task creation: nothing submitted if it fails
    """
    mkdir -p outputs
    python ${projectDir}/../run_scanpy.py ${projectDir}/../modules/scanpy/${name} '${groovy.json.JsonOutput.toJson(args)}' outputs/${name}.zarr ${base} ${outputs}
    """
}
