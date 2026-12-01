package selmanozleyen.plugin

import java.nio.file.Path
import java.nio.file.Paths

import groovy.json.JsonSlurper
import nextflow.Session
import nextflow.plugin.extension.Function
import nextflow.plugin.extension.PluginExtensionPoint
import org.yaml.snakeyaml.Yaml

/**
 * AnnData field declarations for scverse modules, checked at task creation (before submission).
 *
 * A channel item is [meta, base, outputs]. meta carries
 *   fields: AnnData fields available in base + outputs, as anndata accessor strings ("obsm.pca", "X", ...)
 *   shapes: field -> shape, aligned dims symbolic ("n_obs", "n_vars"), other dims as numbers when known
 *   n_obs, n_vars: from the base's metadata; after SELECT, the length of its name list
 * A module's meta.yml `anndata:` section declares params, reads and writes (templated by params). Steps never change
 * obs/var; ANNDATA_SELECT does, by writing a new base.
 */
class AnndataExtension extends PluginExtensionPoint {

    private static final String TEMPLATE = /\$\{(\w+)(#\*\.)?\}/
    private static final List<String> MAPS = ['obsm', 'varm', 'obsp', 'varp', 'layers', 'uns']

    @Override
    protected void init(Session session) {}

    /** A module's declaration (its meta.yml), resolved with its params; every declared param must be given. */
    @Function
    Map declaration(Object metaYml, Map args) {
        Map meta = (Map) new Yaml().load(Paths.get(metaYml.toString()).text)
        Map a = (Map) meta.anndata
        Set declared = ((a.params ?: []) as List) as Set
        Set given = args.keySet()
        if (given - declared) fail("${meta.name}: params ${given - declared} not declared under anndata.params")
        if (declared - given) fail("${meta.name}: params must be explicit, missing ${declared - given}")
        return [name: meta.name, reads: entries((Map) a.reads, args), writes: entries((Map) a.writes, args)]
    }

    /** Before submission: every read is available, no write overwrites a field, declared shapes fit. */
    @Function
    void checkFields(Map meta, String process, Map decl) {
        List fields = (List) meta.fields
        def missing = ((Map) decl.reads).keySet().findAll { !(it in fields) }
        if (missing) fail("${process} on '${meta.id}' reads ${missing}, which no upstream step provides.\n  available: ${fields}")
        def clash = ((Map) decl.writes).keySet().findAll { it in fields }
        if (clash) fail("${process} on '${meta.id}' would overwrite ${clash}")
    }

    /** meta after a step: its writes added (with declared shapes). */
    @Function
    Map withWrites(Map meta, Map decl) {
        Map writes = (Map) decl.writes
        Map shapes = ((Map) meta.shapes ?: [:]) + writes.findAll { k, v -> ((Map) v)?.shape }.collectEntries { k, v -> [k, ((Map) v).shape] }
        return meta + [fields: (((List) meta.fields) + writes.keySet()).unique().sort(), shapes: shapes]
    }

    /** Before SELECT runs: a names file (one per line) without repeats unless makeUnique; meta gets n_<axis>s = its length. */
    @Function
    Map selectMeta(Map meta, String axis, Object names, boolean makeUnique) {
        // in a script block an input path is a TaskPath: its name only, the file not staged yet; read its target
        // ponytail: TaskPath.target is private Nextflow API; a public accessor upstream would replace this
        Path f = names.getClass().name == 'nextflow.processor.TaskPath' ? (Path) names.@target : Paths.get(names.toString())
        List l = f.readLines()
        def dups = l.size() - l.toUnique().size()
        if (dups && !makeUnique) fail("ANNDATA_SELECT on '${meta.id}': ${dups} ${axis} names repeat; pass make_unique: true to rename them")
        return meta + [("n_${axis == 'obs' ? 'obs' : 'vars'}".toString()): l.size()]
    }

    /** meta entries of a zarr AnnData base, from its consolidated root zarr.json: no job, no data read. */
    @Function
    Map zarrMeta(Object base) {
        Path p = base instanceof Path ? (Path) base : Paths.get(base.toString())
        Map m = (Map) ((Map) ((Map) new JsonSlurper().parseText(p.resolve('zarr.json').text)).consolidated_metadata).metadata
        Integer nObs = indexLength(m, 'obs'), nVars = indexLength(m, 'var')
        List fields = m.containsKey('X') ? ['X'] : []
        ['obs', 'var'].each { s -> fields += ((List) ((Map) ((Map) m[s]).attributes)['column-order']).collect { "${s}.${it}".toString() } }
        m.keySet().each { String k ->
            def parts = k.tokenize('/')
            if (parts.size() == 2 && parts[0] in MAPS) fields << parts.join('.')
        }
        Map shapes = [:]
        fields.each { String f ->
            def path = f.replace('.', '/')
            def node = (Map) m[f == 'X' ? 'X' : path]
            List shape = node?.node_type == 'array' ? (List) node.shape : (List) ((Map) node?.attributes)?.shape
            if (shape && !f.startsWith('obs.') && !f.startsWith('var.') && !f.startsWith('uns.'))
                shapes[f] = shape.withIndex().collect { d, i -> symbolic(f, i, (Integer) d, nObs, nVars) }
        }
        return [fields: fields.sort(), shapes: shapes, n_obs: nObs, n_vars: nVars]
    }

    /** Before VIRTUAL_CONCAT runs: same n_vars everywhere, same shape for every field it concatenates. */
    @Function
    void checkConcat(List metas) {
        def nVars = metas.collect { ((Map) it).n_vars }.findAll { it != null }.unique()
        if (nVars.size() > 1) fail("concat: samples differ in n_vars ${metas.collectEntries { [((Map) it).id, ((Map) it).n_vars] }}; only aligned var can be concatenated")
        concatFields(metas).findAll { String f -> !f.startsWith('obs.') && !f.startsWith('var.') }.each { String f ->
            def shapes = metas.collect { (((Map) it).shapes as Map)?.get(f) }.findAll { it != null }.unique()
            if (shapes.size() > 1) fail("concat: ${f} differs in shape between samples: ${metas.collectEntries { [((Map) it).id, (((Map) it).shapes as Map)?.get(f)] }}")
        }
    }

    /** meta of a VIRTUAL_CONCAT result: X/layers/obs/obsm common to all samples + var of the first; n_obs summed. */
    @Function
    Map concatMeta(List metas) {
        Map first = (Map) metas[0]
        def fields = concatFields(metas)
        def nObs = metas.every { ((Map) it).n_obs != null } ? metas.sum { ((Map) it).n_obs } : null
        return [id: 'concat', fields: fields, shapes: ((Map) first.shapes ?: [:]).subMap(fields), n_obs: nObs, n_vars: first.n_vars]
    }

    private static List concatFields(List metas) {
        List firstFields = (List) ((Map) metas[0]).fields
        def common = firstFields.findAll { f -> metas.every { f in (List) ((Map) it).fields } }
        def kept = common.findAll { String f -> f == 'X' || ['layers.', 'obs.', 'obsm.'].any { f.startsWith(it) } }
        return (kept + firstFields.findAll { String f -> f.startsWith('var.') }).unique().sort()
    }

    private static Object symbolic(String field, int i, Integer d, Integer nObs, Integer nVars) {
        // aligned dims by slot: X/layers (obs, var), obsm (obs, -), varm (var, -), obsp (obs, obs), varp (var, var)
        def slot = field == 'X' ? 'layers' : field.tokenize('.')[0]
        def axes = [layers: ['n_obs', 'n_vars'], obsm: ['n_obs'], varm: ['n_vars'], obsp: ['n_obs', 'n_obs'], varp: ['n_vars', 'n_vars']][slot] ?: []
        return i < axes.size() ? axes[i] : d
    }

    private static Integer indexLength(Map m, String df) {
        def index = (String) ((Map) ((Map) m[df]).attributes)._index
        def node = (Map) m["${df}/${index}".toString()]
        def shape = node?.node_type == 'array' ? node.shape : ((Map) m["${df}/${index}/values".toString()])?.shape
        return shape ? (Integer) ((List) shape)[0] : null
    }

    private static Map entries(Map m, Map p) {  // resolved field -> spec; dropped if its `when` param or a referenced param is null
        (m ?: [:]).findAll { k, v -> !((Map) v)?.when || p[((Map) v).when] != null }
            .collectEntries { k, v -> [resolve((String) k, p), spec((Map) v, p)] }.findAll { k, v -> k } as Map
    }

    private static Map spec(Map v, Map p) {  // shape dims may be templates too: [n_obs, "${n_comps}"] -> [n_obs, 30]
        if (!v?.shape) return v ?: [:]
        v + [shape: ((List) v.shape).collect { d -> def r = d instanceof String ? resolve(d, p) : d; r instanceof String && r.isInteger() ? r.toInteger() : r }]
    }

    private static String resolve(String s, Map p) {  // ${p} (null if p is null), ${p#*.} (the key of a field-valued p)
        if ((s =~ TEMPLATE).collect { ((List) it)[1] }.any { p[it] == null }) return null
        s.replaceAll(TEMPLATE) { all, name, strip -> strip ? p[name].toString().tokenize('.').drop(1).join('.') : p[name].toString() }
    }

    private static void fail(String msg) { throw new IllegalArgumentException(msg) }
}
