nextflow.enable.types = true

include { paramsHelp; validateParameters; samplesheetToList } from 'plugin/nf-schema'

// What flows between the AnnData modules: a base, the output stores written for it, and the fields they hold
// (field ids are anndata.acc JSON lists). Modules take it plus their own params, and return it.
record AnnDataView {
    id: String
    meta: Record?
    base: Path
    outputs: Set<Path>
    fields: List
    names: Path?  // cell names, one per line: the input CSV's optional `names` column (--entry SELECT)
}

workflow PIPELINE_INITIALISATION {
    take:
    input: String  // CSV: id,anndata[,names]

    main:
    if (params.help) {
        log.info(paramsHelp())
        exit(0, '')
    }
    validateParameters()
    // one record per input file: the base, no outputs yet, and its fields from metadata (no job)
    inputs = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json")).map { row ->
        record(id: row[0].id, meta: null, base: row[1], outputs: [].toSet(), fields: AnnDataFields.anndataMeta(row[1]), names: row[2] ?: null)
    }

    emit:
    inputs
}
