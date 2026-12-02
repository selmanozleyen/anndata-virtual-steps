nextflow.enable.types = true

// What the AnnData modules take and return: a base, the output stores written for it, and the fields they hold (field ids
// are anndata.acc JSON lists, e.g. ['obsm', 'pca']). A module takes it plus its own params, added with `view + record(...)`.
record AnnDataView {
    id: String
    meta: Record?
    base: Path
    outputs: Set<Path>
    fields: List
}

// The view of a zarr (v3) AnnData file: no output stores yet, and the fields read from its metadata (no job).
// No declared return type: a value typed as AnnDataView is converted to that record type, which has no `+`.
def anndataView(id: String, base: Path) {
    return record(id: id, meta: null, base: base, outputs: [].toSet(), fields: AnnDataFields.anndataMeta(base))
}
