nextflow.enable.types = true

include { anndataStep } from 'plugin/nf-anndata'

process SCANPY_PCA {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_pca" }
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
        n_comps: Integer?,
        use: List,
        mask: List?,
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
    )

    topic:
    record(process: "${task.process}", tool: 'scanpy', version: file('version.txt').text.trim()) >> 'versions'

    script:
    // meta.yml `anndata:` resolved with the params; a missing read or an overwrite fails here, before submission
    anndata = anndataStep(moduleDir, [id: id, fields: fields, shapes: shapes], [n_comps: n_comps, use: use, mask: mask, out: out])
    template('pca.py')
}
