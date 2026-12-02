nextflow.enable.types = true

// AnnData files with the same var_names -> one AnnData concatenated along obs, as kerchunk refs (VirtualiZarr#1111 idea:
// per-inner-chunk refs, re-encoded partial seams, rectilinear chunk grid), with obs["input_id"] saying which input each
// cell is from. Takes bases only: inputs must have no output stores (compose or select first).
process ANNDATA_VIRTUALCONCAT {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        bases: List<Path>,     // one base per input file, in order
        inputs: List<Record>,  // per input file: id, outputs, fields (not staged)
        output_prefix: String?
    )

    stage:
    stageAs bases, 'in?/*'

    output:
    record(id: id, meta: meta, base: file("${task.ext.prefix}.json"), outputs: [].toSet(), fields: concatFields(inputs))

    topic:
    record(process: "${task.process}", tool: 'anndata', version: eval('python -c "import anndata; print(anndata.__version__)"')) >> 'versions'

    script:
    concatFields(inputs)   // checked when the task is created
    def args = (0..<bases.size()).collect { i -> "--input ${inputs[i].id} ${bases[i]}" }.join(' ')
    """
    anndata-fields concat ${task.ext.prefix}.json ${args}
    """
}

// The fields the concatenation has: X, layers, obs, obsm common to all inputs, var of the first, and obs["input_id"].
def concatFields(inputs: List<Record>) -> List {
    if (inputs.any { s -> s.outputs }) error("concat: inputs ${inputs.findAll { s -> s.outputs }.collect { s -> s.id }} have output stores; compose or select them into a base first")
    def first: List = inputs[0].fields
    def fields: List = first.findAll { f -> f[0] == 'var' || (f[0] in ['layers', 'obs', 'obsm'] && inputs.every { s -> f in s.fields }) }.toList()
    if (['obs', 'input_id'] in fields) error('concat: obs["input_id"] exists in the inputs; concat adds it (which input each cell is from)')
    return fields + [['obs', 'input_id']]
}
