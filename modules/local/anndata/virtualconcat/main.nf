// Samples with the same var_names -> one AnnData concatenated along obs, as kerchunk refs (VirtualiZarr#1111 idea:
// per-inner-chunk refs, re-encoded partial seams, rectilinear chunk grid). Takes bases only (no outputs).
process ANNDATA_VIRTUALCONCAT {
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(metas), path(bases, stageAs: 'in?/*')

    output:
    tuple val(concat_meta), path('concat.json'), val([]), emit: anndata
    path "versions.yml", emit: versions, topic: versions

    script:
    concat_meta = concatMeta(metas)   // at task creation: n_vars and every concatenated field's shape must agree
    template('virtualconcat.py')
}

// What virtual_concat.py keeps: X, layers, obs, obsm common to all samples + var of the first. Throws unless n_vars
// and the (informative) shapes of those fields agree.
def concatMeta(List metas) {
    def nVars = metas*.n_vars.findAll { it != null }.unique()
    if (nVars.size() > 1) error("concat: samples differ in n_vars ${metas.collectEntries { [it.id, it.n_vars] }}; only aligned var can be concatenated")
    List first = metas[0].fields
    List fields = (first.findAll { f -> f[0] in ['layers', 'obs', 'obsm'] && metas.every { f in it.fields } } + first.findAll { it[0] == 'var' })
    fields.each { f ->
        if (metas.collect { it.shapes?.get(f) }.findAll { it != null }.unique().size() > 1)
            error("concat: ${f} differs in shape between samples: ${metas.collectEntries { [it.id, it.shapes?.get(f)] }}")
    }
    return [id: 'concat', fields: fields.sort { it.toString() }, shapes: (metas[0].shapes ?: [:]).subMap(fields), n_vars: metas[0].n_vars]
}
