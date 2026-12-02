nextflow.enable.types = true

include { AnnDataView        } from '../utils_anndata/main'
include { SCANPY_FILTERCELLS } from '../../../modules/anndata-virtual-steps/scanpy/filtercells/main'
include { ANNDATA_SELECT     } from '../../../modules/anndata-virtual-steps/anndata/select/main'

// Filter cells: SCANPY_FILTERCELLS counts the genes (or counts) per cell and lists the cells that pass; ANNDATA_SELECT
// writes a copy with only those (a new base, with obs["n_genes"]).
workflow SCANPY_FILTER {
    take:
    views: Channel<AnnDataView>
    min_genes: Integer?     // null = no gene threshold
    min_counts: Integer?    // null = no count threshold
    use: List               // the counts field, e.g. AnnDataFields.X

    main:
    counted  = SCANPY_FILTERCELLS(views.map { v -> v + record(min_genes: min_genes, min_counts: min_counts, use: use, out: ['obs', 'n_genes']) })
    selected = ANNDATA_SELECT(counted.map { v -> v + record(axis: 'obs', make_unique: false) })

    emit:
    selected
}
