// ADD_PCA writes an overlay (symlinks or Icechunk virtual refs) instead of a full copy.
params.n_obs        = 20000
params.subset_size  = 2000
params.mode         = 'symlink'   // symlink | icechunk | copy
params.publish_mode = 'copy'
params.outdir       = 'results'
params.input        = null        // optional: existing .zarr instead of MAKE_INPUT


process MAKE_INPUT {               // stands in for an upstream step: its output lives in work/
    input: val n_obs
    output: path 'input.zarr'
    script: "python ${projectDir}/../make_data.py ${n_obs} 2000 input.zarr"
}

process SUBSET {
    input: path adata; val n
    output: path 'subset.txt'
    script: "python -W ignore -c \"import anndata as ad, numpy as np; np.savetxt('subset.txt', np.random.default_rng(1).choice(ad.read_zarr('${adata}').obs_names, ${n}, replace=False), fmt='%s')\""
}

process ADD_PCA {
    publishDir params.outdir, mode: params.publish_mode
    input: path adata; path subset
    output: path 'pca.zarr'
    script: "python ${projectDir}/../add_pca.py ${adata} ${subset} pca.zarr --mode ${params.mode}"
}

process CHECK {                    // downstream consumer: gets the overlay staged as a symlink
    input: path adata
    output: stdout
    script: "python ${projectDir}/check.py ${adata} ${params.mode}"
}

workflow {
    adata = params.input ? channel.fromPath(params.input, type: 'dir') : MAKE_INPUT(params.n_obs)
    CHECK(ADD_PCA(adata, SUBSET(adata, params.subset_size))) | view
}
