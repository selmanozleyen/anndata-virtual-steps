include { declaration; checkFields; withWrites } from './fields.nf'

// One process for all scanpy modules here; an nf-core module would be one of these per tool.
// Each step writes outputs/<process alias>.zarr: base annotations + only the fields it declares.
process SCANPY {
    tag "${name} ${meta.id}"
    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    val name
    val args
    output:
    tuple val(withWrites(meta, name, args)), path("${base}", includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*')
    script:
    checkFields(meta, task.process, declaration(name, args))   // runs at task creation: nothing submitted if it fails
    def out = task.process.tokenize(':')[-1].toLowerCase()     // per alias, so one module can run twice in a chain
    """
    mkdir -p outputs
    run_scanpy.py ${name} '${groovy.json.JsonOutput.toJson(args)}' outputs/${out}.zarr ${base} ${outputs}
    """
}
