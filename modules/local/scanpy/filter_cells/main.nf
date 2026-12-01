nextflow.enable.types = true

include { anndataStep } from 'plugin/nf-anndata'

process SCANPY_FILTER_CELLS {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_filter_cells" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
        shapes: Map,
        n_vars: Integer?,
        min_genes: Integer?,
        min_counts: Integer?,
        out: List,
        output_prefix: String?
    )

    stage:
    stageAs outputs, 'outputs/*'

    output:
    record(
        id: id,
        meta: meta,
        base: base,
        outputs: files('outputs/*', includeInputs: true),   // earlier output stores + this step's
        fields: anndata.fields as List,
        shapes: anndata.shapes as Map,
        n_vars: n_vars,
        names: file("${task.ext.prefix}.obs_names.txt"),   // the cells kept: ANNDATA_SELECT's input
    )

    topic:
    record(process: "${task.process}", tool: 'scanpy', version: file('version.txt').text.trim()) >> 'versions'

    script:
    // meta.yml `anndata:` resolved with the params; a missing read or an overwrite fails here, before submission
    anndata = anndataStep(moduleDir, [id: id, fields: fields, shapes: shapes], [min_genes: min_genes, min_counts: min_counts, out: out])
    template('filter_cells.py')
}
