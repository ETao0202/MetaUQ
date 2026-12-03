nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'

workflow {
    validateParameters(monochrome_logs: true)
}
