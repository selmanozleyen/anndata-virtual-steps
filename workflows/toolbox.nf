nextflow.enable.types = true

// The toolbox: workflows that run one operation on every input file (or all of them), picked with --entry in main.nf.
// The example pipeline (anndata_steps.nf) reuses FILTER and CONCAT.

include { AnnDataView           } from '../subworkflows/local/utils_nfcore_anndatasteps_pipeline'
include { SCANPY_FILTERCELLS    } from '../modules/local/scanpy/filtercells/main'
include { SCANPY_UMAP           } from '../modules/local/scanpy/umap/main'
include { ANNDATA_SELECT        } from '../modules/local/anndata/select/main'
include { ANNDATA_SORT          } from '../modules/local/anndata/sort/main'
include { ANNDATA_VIRTUALCONCAT } from '../modules/local/anndata/virtualconcat/main'

// Each file: keep the cells with at least --min_genes genes (a permuted copy, with obs["n_genes"]).
workflow FILTER {
    take:
    inputs: Channel<AnnDataView>

    main:
    filtered = SCANPY_FILTERCELLS(inputs.map { s -> s + record(min_genes: params.min_genes, min_counts: null, use: AnnDataFields.X, out: ['obs', 'n_genes']) })
    selected = ANNDATA_SELECT(filtered.map { s -> s + record(axis: 'obs', make_unique: false) })

    emit:
    selected
}

// Each file: keep the cells listed in its `names` file (input CSV column), in that order.
workflow SELECT {
    take:
    inputs: Channel<AnnDataView>

    main:
    selected = ANNDATA_SELECT(inputs.map { s ->
        if (!s.names) error("--entry SELECT: input '${s.id}' has no `names` file (add a names column to the input CSV)")
        s + record(axis: 'obs', make_unique: false)
    })

    emit:
    selected
}

// Each file: the cells ordered by the --sort_by obs columns, so each group is stored together.
workflow SORT {
    take:
    inputs: Channel<AnnDataView>

    main:
    if (!params.sort_by) error('--entry SORT needs --sort_by: obs columns, comma-separated (e.g. cell_type,batch)')
    def by = params.sort_by.toString().tokenize(',').collect { c -> ['obs', c.trim()] }
    sorted = ANNDATA_SORT(inputs.map { s -> s + record(by: by) })

    emit:
    sorted
}

// All files (sorted by id) as one AnnData: a reference file into them, nothing copied; obs["input_id"] per cell.
workflow CONCAT {
    take:
    inputs: Channel<AnnDataView>

    main:
    concat = ANNDATA_VIRTUALCONCAT(inputs.collect().map { ss ->
        def sorted = ss.toSorted { a, b -> a.id <=> b.id }
        record(id: 'concat', meta: null, bases: sorted.collect { s -> s.base }.toList(), inputs: sorted)
    })

    emit:
    concat
}

// Demo of a miswired chain: UMAP with no PCA/neighbors before it. Fails at task creation, before anything is submitted.
workflow MISWIRED {
    take:
    inputs: Channel<AnnDataView>

    main:
    SCANPY_UMAP(inputs.map { s -> s + record(use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']) })
}
