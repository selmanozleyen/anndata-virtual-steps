nextflow.enable.types = true

include { AnnDataView           } from '../utils_anndata/main'
include { ANNDATA_VIRTUALCONCAT } from '../../../modules/anndata-virtual-steps/anndata/virtualconcat/main'

// All views (sorted by id) as one AnnData: a reference file into their bases, nothing copied; obs["input_id"] per cell.
// The views must have no output stores (compose or select them first) and the same genes.
workflow ANNDATA_CONCAT {
    take:
    views: Channel<AnnDataView>
    id: String              // the concatenation's id, e.g. 'concat'

    main:
    concat = ANNDATA_VIRTUALCONCAT(views.collect().map { vs ->
        def sorted = vs.toSorted { a, b -> a.id <=> b.id }
        record(id: id, meta: null, bases: sorted.collect { v -> v.base }.toList(), inputs: sorted)
    })

    emit:
    concat
}
