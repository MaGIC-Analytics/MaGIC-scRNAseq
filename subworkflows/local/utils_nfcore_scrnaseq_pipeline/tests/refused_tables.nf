//
// The start-up checks on the input tables of a run without the stop, for refused_tables.nf.test
//

include { readInputTables } from '../main'
include { startupProblems } from '../main'

workflow REFUSED_TABLES {

    take:
    pipeline_params // map: params

    main:
    def result = startupProblems(pipeline_params, readInputTables(pipeline_params))

    emit:
    captures = channel.fromList(result.captures) // [ capture_meta, [ library, ... ] ]
    errors   = channel.fromList(result.errors)   // text, one per problem
}
