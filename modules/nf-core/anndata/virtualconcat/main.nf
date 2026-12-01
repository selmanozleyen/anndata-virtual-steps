include { checkConcat; concatMeta } from 'plugin/nf-anndata'

// Samples with the same var_names -> one AnnData concatenated along obs, as kerchunk refs (VirtualiZarr#1111 idea:
// per-inner-chunk refs, re-encoded partial seams, rectilinear chunk grid). Takes bases only (no outputs).
process ANNDATA_VIRTUALCONCAT {
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(metas), path(bases, stageAs: 'in?/*')

    output:
    tuple val(concatMeta(metas)), path('concat.json'), val([]), emit: anndata

    script:
    checkConcat(metas)   // before submission: same n_vars, same shape for every concatenated field
    "virtual_concat.py concat.json ${bases}"
}
