//
// The joins of captures and samples on plain values, for join_captures.nf.test. 'waited' is the
// time from the start of the workflow to the end of the joined channel, in milliseconds.
//

include { joinCaptures } from '../../subworkflows/local/utils_nfcore_scrnaseq_pipeline/main'
include { joinOptional } from '../../subworkflows/local/utils_nfcore_scrnaseq_pipeline/main'

workflow JOIN_CAPTURES {

    take:
    left     // list of [ meta, value, ... ]
    right    // list of [ meta, value ]
    optional // boolean: right may lack items

    main:
    def started  = System.currentTimeMillis()
    def ch_left  = channel.fromList(left)
    def ch_right = channel.fromList(right)
    def ch_joined = optional ? joinOptional(ch_left, ch_right) : joinCaptures(ch_left, ch_right)

    emit:
    joined = ch_joined
    waited = ch_joined.count().map { _items -> System.currentTimeMillis() - started }
}
