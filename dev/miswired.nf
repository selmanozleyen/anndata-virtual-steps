// A miswired chain for the demo: UMAP before PCA/neighbors. Fails at task creation, before anything is submitted.
// usage: nextflow run dev/miswired.nf --input assets/samplesheet.csv --outdir results
include { anndataMeta } from 'plugin/nf-anndata'
include { SCANPY_UMAP } from '../modules/nf-core/scanpy/umap/main'

workflow {
    samples = channel.fromPath(params.input).splitCsv(header: true).map { r -> [[id: r.sample] + anndataMeta(file(r.anndata)), file(r.anndata), []] }
    SCANPY_UMAP(samples, [use: ['obsp', 'neighbors'], rep: ['obsm', 'pca'], out: ['obsm', 'umap']])
}
