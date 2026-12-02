// lib/AnnDataFields.groovy driven from Python tests (tests/test_declarations.py): resolve declarations (or report
// their error) and read bases' metadata.
// usage: nextflow run tests/declarations.nf -lib lib --cases CASES.json --out OUT.json
//        cases: [["decl", module, params] | ["meta", base path], ...] -> one result (or [error: message]) per case
workflow {
    def cases = new groovy.json.JsonSlurper().parseText(file(params.cases).text)
    file(params.out).text = groovy.json.JsonOutput.toJson(cases.collect { c ->
        try {
            c[0] == 'meta' ? AnnDataFields.anndataMeta(file(c[1])) : AnnDataFields.declaration(file("${projectDir}/../modules/anndata-virtual-steps/${c[1]}"), c[2])
        }
        catch (IllegalArgumentException e) {
            [error: e.message]
        }
    })
}
