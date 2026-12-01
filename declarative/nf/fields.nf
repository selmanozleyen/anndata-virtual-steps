// Groovy side of ../fields.py: resolve a module's meta.yml declaration and check meta.fields.

def resolve(String s, Map p) {          // ${p} (null if unset), ${p:-word}, ${p:+word}
    def unset = false
    def out = s.replaceAll(/\$\{(\w+)(?::([-+])([^}]*))?\}/) { all, name, op, word ->
        def v = p[name] in [null, ''] ? null : p[name].toString()
        if (op == '-') return v == null ? word : v
        if (op == '+') return v == null ? '' : word
        if (v == null) unset = true
        return v ?: ''
    }
    return unset ? null : out
}

def declaration(String name, Map args) {
    def a = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/../modules/scanpy/${name}/meta.yml").text).anndata
    def unknown = args.keySet() - (a.params ?: [:]).keySet()
    if (unknown) error("scanpy/${name}: params ${unknown} not declared under anndata.params")
    def p = (a.params ?: [:]) + args
    return [reads: entries(a.reads, p), writes: entries(a.writes, p), rebases: a.rebases ?: false]
}

def entries(Map m, Map p) {             // resolved path -> spec; entries whose key resolves to null/"" dropped
    (m ?: [:]).collectEntries { k, v -> [resolve(k, p), v ?: [:]] }.findAll { k, v -> k }
}

def checkFields(Map meta, String name, Map d) {
    def missing = d.reads.findAll { k, v -> !v.optional && !(k in meta.fields) }.keySet()
    if (missing) error("scanpy/${name} on '${meta.id}' reads ${missing}, which no upstream step provides.\n  available: ${meta.fields}")
    def clash = d.writes.findAll { k, v -> !v.overwrite && k in meta.fields }.keySet()
    if (clash) error("scanpy/${name} on '${meta.id}' would overwrite ${clash} (not declared overwrite: true)")
}

def withWrites(Map meta, String name, Map args) {
    (meta + [fields: (meta.fields + declaration(name, args).writes.keySet()).unique().sort()])
}

def zarrFields(base) {                  // field list of a zarr AnnData from its consolidated root zarr.json
    def m = new groovy.json.JsonSlurper().parse(base.resolve('zarr.json').toFile()).consolidated_metadata.metadata
    def f = m.containsKey('X') ? ['X'] : []
    ['obs', 'var'].each { s -> f += m[s].attributes['column-order'].collect { "${s}.${it}".toString() } }
    m.keySet().each { k ->
        def (s, rest) = [k.tokenize('/')[0], k.tokenize('/').drop(1)]
        if (s in ['obsm', 'varm', 'obsp', 'varp', 'layers', 'uns'] && rest.size() == 1) f << "${s}.${rest[0]}".toString()
    }
    return f.sort()
}
