nextflow.enable.types = true

process SQUIDPY_SPATIALNEIGHBORSRADIUS {
    tag "${id}"

    conda "${moduleDir}/environment.yml"

    ext [
        prefix: { output_prefix ?: "${id}_spatial_neighbors" },
        // meta.yml `anndata:` resolved with the params, checked against `fields`: a missing read or an overwrite fails
        // here, before the task is submitted. Being in `ext`, it is part of the task hash (-resume sees changes).
        decl: { AnnDataFields.anndataStep(moduleDir, [id: id, fields: fields], [spatial_key: spatial_key, library_key: library_key, radius: radius, key_added: key_added]) }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        base: Path,
        outputs: Set<Path>,
        fields: List,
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
        outputs: (outputs + [file("${task.ext.prefix}.zarr")]).toSet(),   // + this step's output store
        fields: AnnDataFields.fieldsAfter(fields, task.ext.decl),
    )

    topic:
    record(process: "${task.process}", tool: 'squidpy', version: eval('python -c "import squidpy; print(squidpy.__version__)"')) >> 'versions'

    script:
    """
    cat > decl.json <<'END_DECL'
    ${task.ext.decl}
    END_DECL
    anndata-fields step squidpy.gr.spatial_neighbors_radius decl.json ${task.ext.prefix}.zarr ${base} ${outputs.join(' ')}
    """
}
