include { paramsHelp; validateParameters; samplesheetToList } from 'plugin/nf-schema'
include { zarrMeta                                         } from 'plugin/nf-anndata'

workflow PIPELINE_INITIALISATION {
    take:
    input  // samplesheet: sample,anndata

    main:
    if (params.help) {
        log.info(paramsHelp())
        exit(0)
    }
    validateParameters()
    // rows -> [meta, base, outputs]; meta gets fields, shapes, n_obs, n_vars from the base's zarr metadata (no job)
    samples = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map { meta, anndata -> [meta + zarrMeta(anndata), anndata, []] }

    emit:
    samples
}
