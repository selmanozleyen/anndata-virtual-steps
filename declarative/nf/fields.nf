// Groovy side of ../fields.py: resolve a module's meta.yml declaration and check meta.fields.

def resolve(String s, Map p) {          // ${p} (null if p is null), ${p#*.} (value without its slot)
    def refs = (s =~ /\$\{(\w+)(#\*\.)?\}/).collect { it[1] }
    if (refs.any { p[it] == null }) return null
    return s.replaceAll(/\$\{(\w+)(#\*\.)?\}/) { all, name, strip -> strip ? p[name].toString().tokenize('.').drop(1).join('.') : p[name].toString() }
}

def declaration(String name, Map args) {    // all declared params must be passed explicitly
    def a = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/../modules/scanpy/${name}/meta.yml").text).anndata
    def declared = (a.params ?: []) as Set
    if (args.keySet() - declared) error("scanpy/${name}: params ${args.keySet() - declared} not declared under anndata.params")
    if (declared - args.keySet()) error("scanpy/${name}: params must be explicit, missing ${declared - args.keySet()}")
    return [reads: entries(a.reads, args), writes: entries(a.writes, args), rebases: a.rebases ?: false]
}

def entries(Map m, Map p) {             // resolved path -> spec; dropped if `when` param or a referenced param is null
    (m ?: [:]).findAll { k, v -> !(v?.when) || p[v.when] != null }
        .collectEntries { k, v -> [resolve(k, p), v ?: [:]] }.findAll { k, v -> k }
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
