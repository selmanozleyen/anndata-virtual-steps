nextflow.enable.types = true

include { paramsHelp; validateParameters; samplesheetToList } from 'plugin/nf-schema'
include { anndataMeta                                       } from 'plugin/nf-anndata'

// What flows between the AnnData modules: a base, the output stores written for it, and the fields they hold
// (field ids are anndata.acc JSON lists). Modules take it plus their own params, and return it.
record AnnDataView {
    id: String
    meta: Record?
    base: Path
    outputs: Set<Path>
    fields: List
    shapes: Map
    n_vars: Integer?
}

workflow PIPELINE_INITIALISATION {
    take:
    input: String  // samplesheet: sample,anndata

    main:
    if (params.help) {
        log.info(paramsHelp())
        exit(0, '')
    }
    validateParameters()
    // one record per sample: the base, no outputs yet, and its fields / shapes / n_vars from metadata (no job)
    samples = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json")).map { row ->
        def m = anndataMeta(row[1])
        record(id: row[0].id, meta: null, base: row[1], outputs: [].toSet(), fields: m.fields, shapes: m.shapes, n_vars: m.n_vars)
    }

    emit:
    samples
}
