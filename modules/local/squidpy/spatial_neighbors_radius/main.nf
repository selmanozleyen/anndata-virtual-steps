nextflow.enable.types = true

include { anndataStep } from 'plugin/nf-anndata'

process SQUIDPY_SPATIAL_NEIGHBORS_RADIUS {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_spatial_neighbors" }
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
        spatial_key: String,
        library_key: String?,
        radius: Float,
        key_added: String,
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
    )

    topic:
    record(process: "${task.process}", tool: 'squidpy', version: file('version.txt').text.trim()) >> 'versions'

    script:
    // meta.yml `anndata:` resolved with the params; a missing read or an overwrite fails here, before submission
    anndata = anndataStep(moduleDir, [id: id, fields: fields, shapes: shapes], [spatial_key: spatial_key, library_key: library_key, radius: radius, key_added: key_added])
    template('spatial_neighbors_radius.py')
}
