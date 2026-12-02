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

    /** The fields a zarr (v3) AnnData base holds, from its metadata files (no data read). Works on remote paths. */
    static List anndataMeta(Path base) {
        if (!Files.exists(base.resolve('zarr.json'))) fail("${base}: not a zarr v3 AnnData (no zarr.json)")
        List fields = node(base, 'X') ? [new ArrayList(X)] : []
        ['obs', 'var'].each { df -> (node(base, df)?.attributes?.'column-order' ?: []).each { c -> fields << [df, c.toString()] } }
        (SLOTS - ['obs', 'var']).each { slot -> children(base, slot).each { k -> fields << [slot, k] } }
        return fields.sort { it.toString() }
    }

    private static Map node(Path base, String path) {  // a node's zarr.json, or null
        Path f = base.resolve(path).resolve('zarr.json')
        Files.exists(f) ? new JsonSlurper().parseText(f.text) as Map : null
    }

    private static List<String> children(Path base, String slot) {  // keys of a slot group (layers, obsm, ...)
        Path dir = base.resolve(slot)
        if (!Files.isDirectory(dir)) return []
        Files.list(dir).withCloseable { s -> s.findAll { Files.exists(it.resolve('zarr.json')) }.collect { it.fileName.toString() }.sort() }
    }

    /**
     * The `anndata:` section of <moduleDir>/meta.yml, resolved with the step's params: [name, params, field_params
     * (params used whole as a field), reads: [field], writes: [[field, shape?]]]. A template naming a param that isn't
     * passed is an error.
     */
    static Map declaration(Path moduleDir, Map args) {
        Map meta = new Yaml().load(moduleDir.resolve('meta.yml').text) as Map
        Map a = meta.anndata
        List entries = (a.reads ?: []) + (a.writes ?: [])
        List fieldParams = entries.collect { whole(it.field) }.findAll { it && it[1] == null }.collect { it[0] }.unique()
        return [name: meta.name, params: args, field_params: fieldParams,
                reads: resolve(a.reads, args)*.field, writes: resolve(a.writes, args)]
    }

    /**
     * A step, when its task is created: its declaration as JSON, after checking it against the fields its input has
     * (a missing read or an overwrite throws, so the step isn't submitted). `state` is [id, fields].
     */
    static String anndataStep(Path moduleDir, Map state, Map args) {
        Map decl = declaration(moduleDir, args)
        List fields = state.fields
        def missing = decl.reads.findAll { !(it in fields) }
        if (missing) fail("${decl.name} on '${state.id}' reads ${missing}, which no upstream step provides.\n  available: ${fields}")
        def clash = decl.writes*.field.findAll { it in fields }
        if (clash) fail("${decl.name} on '${state.id}' would overwrite ${clash}")
        return JsonOutput.toJson(decl)
    }

    /** The fields after a step: its input's fields plus the writes of its declaration (anndataStep's JSON). */
    static List fieldsAfter(List fields, String declJson) {
        List writes = (new JsonSlurper().parseText(declJson) as Map).writes*.field.collect { new ArrayList(it) }
        return (fields + writes).unique().sort { it.toString() }
    }

    private static List whole(Object v) {  // [name, index] if v is exactly one template
        def m = v instanceof CharSequence ? WHOLE.matcher(v.toString()) : null
        return m?.matches() ? [m.group(1), m.group(2)] : null
    }

    // [{field, shape?}] -> [{field, shape?}]. An entry is dropped when a param its field names is null; a shape dim
    // naming a null param is null (unknown).
    private static List resolve(List entries, Map p) {
        (entries ?: []).findAll { Map e -> names(e.field).every { param(p, it, "field ${e.field}") != null } }.collect { Map e ->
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
        if (!p.containsKey(n)) fail("${where}: ${n} is not passed (every param a declaration names must be, null included)")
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
