include { declaration; checkFields; withWrites } from './fields.nf'

// STEP: one process for every declared module that keeps the obs/var index (scanpy/pca, squidpy/spatial_neighbors_radius, ...), used under nf-core-style aliases;
// an nf-core module would be one of these per tool. Each step writes outputs/<alias>.zarr: base annotations + only its declared fields.
process STEP {
    tag "${module} ${meta.id}"
    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    val module
    val args
    output:
    tuple val(withWrites(meta, module, args)), path("${base}", includeInputs: true), path('outputs/*', includeInputs: true, arity: '1..*')
    script:
    checkFields(meta, task.process, declaration(module, args))   // runs at task creation: nothing submitted if it fails
    def out = task.process.tokenize(':')[-1].toLowerCase()       // per alias, so one module can run twice in a chain
    """
    mkdir -p outputs
    run_step.py ${module} '${groovy.json.JsonOutput.toJson(args)}' outputs/${out}.zarr ${base} ${outputs}
    """
}

// A module that `reindexes` obs/var (filtering, reordering): base + outputs so far are rewritten as a new base (new/<alias>.zarr),
// and downstream steps start from it with no outputs. The base hash keeps old outputs from being used with it.
process REINDEX {
    tag "${module} ${meta.id}"
    input:
    tuple val(meta), path(base), path(outputs, stageAs: 'outputs/*')
    val module
    val args
    output:
    tuple val(withWrites(meta, module, args)), path('new/*', arity: '1'), val([])
    script:
    checkFields(meta, task.process, declaration(module, args), true)
    def out = task.process.tokenize(':')[-1].toLowerCase()
    """
    mkdir -p new
    run_step.py ${module} '${groovy.json.JsonOutput.toJson(args)}' new/${out}.zarr ${base} ${outputs}
    """
}
