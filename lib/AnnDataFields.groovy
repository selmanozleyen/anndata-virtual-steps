import java.nio.file.Files
import java.nio.file.Path
import java.util.regex.Pattern

import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import org.yaml.snakeyaml.Yaml

/**
 * Declared AnnData fields for pipeline steps, checked when a task is created (before it is submitted).
 * See docs/development.md. Field ids are anndata.acc JSON lists: [obsm, pca], [layers, null] for X.
 */
class AnnDataFields {

    static final List X = ['layers', null]
    private static final Pattern TEMPLATE = ~/\$\{(\w+)(?:\[(\d+)\])?\}/
    private static final Pattern WHOLE = Pattern.compile('^' + TEMPLATE.pattern() + '$')
    private static final List<String> SLOTS = ['obs', 'var', 'obsm', 'varm', 'obsp', 'varp', 'layers', 'uns']
    private static final Map<String, List<String>> ALIGNED = [
        layers: ['n_obs', 'n_vars'], obsm: ['n_obs'], varm: ['n_vars'], obsp: ['n_obs', 'n_obs'], varp: ['n_vars', 'n_vars'],
    ]

    /**
     * What a zarr (v3) AnnData base holds, from its metadata files (no data read): fields, shapes (only those with a
     * non-aligned dim, e.g. obsm columns), n_vars.
     */
    static Map anndataMeta(Path base) {
        if (!Files.exists(base.resolve('zarr.json'))) fail("${base}: not a zarr v3 AnnData (no zarr.json)")
        List fields = node(base, 'X') ? [new ArrayList(X)] : []
        ['obs', 'var'].each { df -> (node(base, df)?.attributes?.'column-order' ?: []).each { c -> fields << [df, c.toString()] } }
        (SLOTS - ['obs', 'var']).each { slot -> children(base, slot).each { k -> fields << [slot, k] } }
        fields = fields.sort { it.toString() }
        Map shapes = fields.findAll { ALIGNED.containsKey(it[0]) }.collectEntries { f ->
            Map n = node(base, f == X ? 'X' : "${f[0]}/${f[1]}")
            List shape = n?.node_type == 'array' ? n.shape : n?.attributes?.shape
            [f, shape?.withIndex()?.collect { d, i -> i < ALIGNED[f[0]].size() ? ALIGNED[f[0]][i] : d }]
        }.findAll { k, v -> informative(v) }
        String index = "var/${node(base, 'var')?.attributes?._index}"
        Map n = node(base, index)
        List shape = n?.node_type == 'array' ? n.shape : node(base, "${index}/values")?.shape  // nullable-string-array: values + mask
        return [fields: fields, shapes: shapes, n_vars: shape?.getAt(0)]
    }

    private static Map node(Path base, String path) {  // a node's zarr.json, or null
        Path f = base.resolve(path).resolve('zarr.json')
        Files.exists(f) ? new JsonSlurper().parse(f.toFile()) as Map : null
    }

    private static List<String> children(Path base, String slot) {  // keys of a slot group (layers, obsm, ...)
        Path dir = base.resolve(slot)
        if (!Files.isDirectory(dir)) return []
        Files.list(dir).withCloseable { s -> s.findAll { Files.exists(it.resolve('zarr.json')) }.collect { it.fileName.toString() }.sort() }
    }

    /** The `anndata:` section of <moduleDir>/meta.yml resolved with args (every declared param given, no others). */
    static Map declaration(Path moduleDir, Map args) {
        declaration(new Yaml().load(moduleDir.resolve('meta.yml').text) as Map, args)
    }

    static Map declaration(Map meta, Map args) {
        Map a = meta.anndata
        Set declared = (a.params ?: []) as Set
        if (args.keySet() - declared) fail("${meta.name}: params ${args.keySet() - declared} not declared under anndata.params")
        if (declared - args.keySet()) fail("${meta.name}: params must be explicit, missing ${declared - args.keySet()}")
        List entries = (a.reads ?: []) + (a.writes ?: [])
        List fieldParams = entries.collect { whole(it.field) }.findAll { it && it[1] == null }.collect { it[0] }.unique()
        return [name: meta.name, params: args, field_params: fieldParams,
                reads: resolve(a.reads, args)*.field, writes: resolve(a.writes, args)]
    }

    /**
     * A step at task creation: its declaration, checked against the fields its input has (a missing read or an
     * overwrite throws, so nothing is submitted). `state` is [id, fields, shapes] from the input record.
     * Returns [fields, shapes] after the step, the declaration, and decl_json: the declaration as a quoted JSON
     * string, which is also a valid Python string literal.
     */
    static Map anndataStep(Path moduleDir, Map state, Map args) {
        Map decl = declaration(moduleDir, args)
        Map after = withWrites(state, decl)
        return [fields: after.fields, shapes: after.shapes, decl: decl, decl_json: JsonOutput.toJson(JsonOutput.toJson(decl))]
    }

    /** state with the step's writes (and informative shapes) added; throws on a missing read or an overwrite. */
    static Map withWrites(Map state, Map decl) {
        if (!(state.fields instanceof List)) fail("${decl.name} on '${state.id}': no `fields` list (build it with anndataMeta(path))")
        List fields = state.fields
        def missing = decl.reads.findAll { !(it in fields) }
        if (missing) fail("${decl.name} on '${state.id}' reads ${missing}, which no upstream step provides.\n  available: ${fields}")
        def clash = decl.writes*.field.findAll { it in fields }
        if (clash) fail("${decl.name} on '${state.id}' would overwrite ${clash}")
        Map shapes = (state.shapes ?: [:]) + decl.writes.findAll { informative(it.shape) }.collectEntries { [it.field, it.shape] }
        return state + [fields: (fields + decl.writes*.field).unique().sort { it.toString() }, shapes: shapes]
    }

    private static boolean informative(List shape) { shape?.any { it instanceof Number } }

    private static List whole(Object v) {  // [name, index] if v is exactly one template
        def m = v instanceof CharSequence ? WHOLE.matcher(v.toString()) : null
        return m?.matches() ? [m.group(1), m.group(2)] : null
    }

    // [{field, shape?, when?}] -> [{field, shape?}]. An entry is dropped when its `when` param, or a param its field
    // names, is null; a shape dim naming a null param is null (unknown).
    private static List resolve(List entries, Map p) {
        (entries ?: []).findAll { Map e ->
            if (e.when != null) param(p, e.when.toString(), "when: ${e.when}")
            (e.when == null || p[e.when] != null) && names(e.field).every { param(p, it, "field ${e.field}") != null }
        }.collect { Map e ->
            Map r = [field: field(sub(e.field, p, "field ${e.field}"))]
            if (e.shape) r.shape = e.shape.collect { d -> names(d).every { param(p, it, "shape ${e.shape}") != null } ? sub(d, p, "shape ${e.shape}") : null }
            r
        }
    }

    private static List<String> names(Object v) {  // params a template value names
        v instanceof List ? v.collectMany { names(it) } : v instanceof CharSequence ? v.toString().findAll(TEMPLATE) { all, n, i -> n } : []
    }

    private static Object sub(Object v, Map p, String where) {  // fill templates; exactly ${p} -> p's value
        if (v instanceof List) return v.collect { sub(it, p, where) }
        if (!(v instanceof CharSequence) || !v.toString().contains('${')) return v
        def w = whole(v)
        if (w) return value(p, w[0], w[1], where)
        return v.toString().replaceAll(TEMPLATE) { all, n, i ->
            def x = value(p, n, i, where)
            if (!(x instanceof String || x instanceof Integer || x instanceof Long)) fail("${where}: can't put ${n} = ${x} inside a string")
            x.toString()
        }
    }

    private static Object value(Map p, String n, String i, String where) {
        def x = param(p, n, where)
        if (i != null) {
            if (!(x instanceof List) || (i as int) >= x.size()) fail("${where}: ${n} = ${x} has no element ${i}")
            x = x[i as int]
            if (x == null) fail("${where}: ${n}[${i}] is null")
        }
        return x instanceof CharSequence ? x.toString() : x
    }

    private static Object param(Map p, String n, String where) {
        if (!p.containsKey(n)) fail("${where}: ${n} is not a declared param")
        return p[n]
    }

    private static List field(Object f) {  // [slot, key], or [layers, null] for X; GStrings become Strings
        List l = f instanceof List ? f.collect { it instanceof CharSequence ? it.toString() : it } : null
        if (!(l != null && (l == X || (l.size() == 2 && l[0] in SLOTS && l[1] instanceof String))))
            fail("${f} is not a whole field: [slot, key] with a string key, or [layers, null] for X")
        return l
    }

    private static void fail(String msg) { throw new IllegalArgumentException(msg) }
}
