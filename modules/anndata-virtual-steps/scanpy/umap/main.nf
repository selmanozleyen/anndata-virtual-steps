nextflow.enable.types = true

process SCANPY_UMAP {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_umap" },
        // meta.yml `anndata:` resolved with the params, checked against `fields`: a missing read or an overwrite fails
        // here, before the task is submitted. Being in `ext`, it is part of the task hash (-resume sees changes).
        decl: { AnnDataFields.anndataStep(moduleDir, [id: id, fields: fields], [use: use, rep: rep, out: out]) }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
        use: List,
        rep: List,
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
        outputs: (outputs + [file("${task.ext.prefix}.zarr")]).toSet(),   // + this step's output store
        fields: AnnDataFields.fieldsAfter(fields, task.ext.decl),
    )

    topic:
    record(process: "${task.process}", tool: 'scanpy', version: eval('python -c "import scanpy; print(scanpy.__version__)"')) >> 'versions'

    script:
    """
    cat > decl.json <<'END_DECL'
    ${task.ext.decl}
    END_DECL
    anndata-fields step scanpy.tl.umap decl.json ${task.ext.prefix}.zarr ${base} ${outputs.join(' ')}
    """
}
