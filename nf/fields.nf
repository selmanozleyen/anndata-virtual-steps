// Groovy side of ../fields.py: resolve a module's meta.yml declaration and check meta.fields before submission.

def resolve(String s, Map p) {          // ${p} (null if p is null), ${p#*.} (the key of a field-valued p)
    def tmpl = /\$\{(\w+)(#\*\.)?\}/
    if ((s =~ tmpl).collect { m -> m[1] }.any { name -> p[name] == null }) return null
    return s.replaceAll(tmpl) { _all, name, strip -> strip ? p[name].toString().tokenize('.').drop(1).join('.') : p[name].toString() }
}

def declaration(String module, Map args) {    // module: scanpy/pca, squidpy/spatial_neighbors_radius, ...; all declared params explicit
    def a = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/../modules/${module}/meta.yml").text).anndata
    def declared = (a.params ?: []) as Set
    if (args.keySet() - declared) error("${module}: params ${args.keySet() - declared} not declared under anndata.params")
    if (declared - args.keySet()) error("${module}: params must be explicit, missing ${declared - args.keySet()}")
    return [reads: entries(a.reads, args), writes: entries(a.writes, args), reindexes: a.reindexes ?: []]
}

def entries(Map m, Map p) {             // resolved field -> spec; dropped if its `when` param or a referenced param is null
    (m ?: [:]).findAll { _k, v -> !(v?.when) || p[v.when] != null }
        .collectEntries { k, v -> [resolve(k, p), v ?: [:]] }.findAll { k, _v -> k }
}

def checkFields(Map meta, String process, Map d, boolean reindex = false) {
    if (d.reindexes && !reindex) error("${process} reindexes ${d.reindexes}: run it with REINDEX, its result is a new base")
    if (!d.reindexes && reindex) error("${process} keeps the obs/var index: run it with STEP, it writes an output")
    def missing = d.reads.keySet().findAll { k -> !(k in meta.fields) }
    if (missing) error("${process} on '${meta.id}' reads ${missing}, which no upstream step provides.\n  available: ${meta.fields}")
    def clash = d.writes.keySet().findAll { k -> k in meta.fields }
    if (clash) error("${process} on '${meta.id}' would overwrite ${clash}")
}

def withWrites(Map meta, String module, Map args) {
    meta + [fields: (meta.fields + declaration(module, args).writes.keySet()).unique().sort()]
}

def zarrFields(base) {                  // field list of a zarr AnnData from its consolidated root zarr.json
    def m = new groovy.json.JsonSlurper().parseText(base.resolve('zarr.json').text).consolidated_metadata.metadata
    def f = m.containsKey('X') ? ['X'] : []
    ['obs', 'var'].each { s -> f += m[s].attributes['column-order'].collect { c -> "${s}.${c}".toString() } }
    m.keySet().each { k ->
        def parts = k.tokenize('/')
        if (parts.size() == 2 && parts[0] in ['obsm', 'varm', 'obsp', 'varp', 'layers', 'uns']) f << parts.join('.')
    }
    return f.sort()
}

def concatFields(List metas) {          // what VIRTUAL_CONCAT keeps: X/layers/obs/obsm common to all sources, var of the first
    def common = metas[0].fields.findAll { f -> metas.every { m -> f in m.fields } }
    common.findAll { f -> f == 'X' || ['layers.', 'obs.', 'obsm.'].any { p -> f.startsWith(p) } } + metas[0].fields.findAll { f -> f.startsWith('var.') }
}

