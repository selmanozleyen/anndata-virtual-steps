nextflow.enable.types = true

// Samples with the same var_names -> one AnnData concatenated along obs, as kerchunk refs (VirtualiZarr#1111 idea:
// per-inner-chunk refs, re-encoded partial seams, rectilinear chunk grid). Takes bases only (no outputs).
process ANNDATA_VIRTUALCONCAT {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        meta: Record?,
        bases: List<Path>,     // one base per sample, in order
        samples: List<Record>  // per sample: id, fields, shapes, n_vars (not staged)
    )

    stage:
    stageAs bases, 'in?/*'

    output:
    record(id: id, meta: meta, base: file('concat.json'), outputs: [].toSet(), fields: concat.fields as List, shapes: concat.shapes as Map, n_vars: concat.n_vars as Integer)

    topic:
    record(process: "${task.process}", tool: 'anndata', version: file('version.txt').text.trim()) >> 'versions'

    script:
    concat = concatMeta(samples)   // at task creation: n_vars and every concatenated field's shape must agree
    template('virtualconcat.py')
}

// What virtual_concat.py keeps: X, layers, obs, obsm common to all samples + var of the first. Throws unless n_vars
// and the (informative) shapes of those fields agree.
def concatMeta(samples: List<Record>) -> Map {
    def nVars: Set = samples.collect { s -> s.n_vars }.findAll { n -> n != null }.toSet()
    if (nVars.size() > 1)
        error("concat: samples differ in n_vars ${samples.collect { s -> "${s.id}: ${s.n_vars}" }}; only aligned var can be concatenated")
    def first: List = samples[0].fields
    def fields: List = first.findAll { f -> f[0] == 'var' || (f[0] in ['layers', 'obs', 'obsm'] && samples.every { s -> f in s.fields }) }.toList()
    fields.each { f ->
        def shapes: Set = samples.collect { s -> s.shapes[f] }.findAll { x -> x != null }.toSet()
        if (shapes.size() > 1)
            error("concat: ${f} differs in shape between samples: ${samples.collect { s -> "${s.id}: ${s.shapes[f]}" }}")
    }
    def shapes: Map = samples[0].shapes
    return [fields: fields.toSorted { a, b -> a.toString() <=> b.toString() }, shapes: shapes.subMap(fields), n_vars: samples[0].n_vars]
}
