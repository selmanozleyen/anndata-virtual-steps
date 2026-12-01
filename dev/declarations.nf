// Resolves module declarations with the nf-anndata plugin (the one resolver), for dev/test_declarations.py.
// usage: nextflow run dev/declarations.nf --cases CASES.json --out DECLS.json    (cases: [[module, params], ...])
include { declaration } from 'plugin/nf-anndata'

workflow {
    def cases = new groovy.json.JsonSlurper().parseText(file(params.cases).text)
    file(params.out).text = groovy.json.JsonOutput.toJson(cases.collect { c -> declaration(file("${projectDir}/../modules/nf-core/${c[0]}"), c[1]) })
}
