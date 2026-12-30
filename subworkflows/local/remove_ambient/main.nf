//
// REMOVE_AMBIENT: ambient RNA of each capture, by the method that resolveAmbient() gives it from
// --ambient_method, its chemistry and whether it has an unfiltered object.
//
//   cellbender  : 10x 3' and 5' captures with an unfiltered object under auto, or on request
//   soupx       : on request, for captures with an unfiltered object
//   decontx     : Parse captures under auto, or on request; the unfiltered object is optional
//   none        : the capture goes on with its counts as they are, and a small summary says why
//
// Every capture gets one ambient summary. A carrier (denoised counts) comes only from a method
// that ran and could estimate: a capture that is too poor for it ends its task without one.
//

include { SC_CELLBENDER as MAGIC_CELLBENDER } from '../../../modules/magic/sc/cellbender/main'
include { SC_DECONTX                        } from '../../../modules/magic/sc/decontx/main'
include { SC_SOUPX                          } from '../../../modules/magic/sc/soupx/main'
include { AMBIENT_SKIPPED                   } from '../../../modules/local/ambient_skipped/main'
include { resolveAmbient                    } from '../utils_nfcore_scrnaseq_pipeline'

workflow REMOVE_AMBIENT {

    take:
    ch_counts      // channel: [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]
    ambient_method // string: auto, cellbender, soupx, decontx or none

    main:
    def ch_resolved = ch_counts
        .map { capture_meta, filtered, unfiltered ->
            def step = resolveAmbient(ambient_method, capture_meta.chemistry, unfiltered ? true : false)
            [ step, capture_meta, filtered, unfiltered ]
        }
        .branch { step, capture_meta, filtered, unfiltered ->
            cellbender: step.method == 'cellbender'
                return [ capture_meta, filtered, unfiltered ]
            soupx: step.method == 'soupx'
                return [ capture_meta, filtered, unfiltered ]
            decontx: step.method == 'decontx'
                return [ capture_meta, filtered, unfiltered ]
            none: true
                return [ capture_meta, step.reason ]
        }

    MAGIC_CELLBENDER(ch_resolved.cellbender)
    SC_SOUPX(ch_resolved.soupx)
    SC_DECONTX(ch_resolved.decontx)
    AMBIENT_SKIPPED(ch_resolved.none)

    emit:
    denoised  = MAGIC_CELLBENDER.out.denoised.mix(SC_SOUPX.out.denoised, SC_DECONTX.out.denoised) // channel: [ capture_meta, denoised.h5ad ], only captures with a carrier
    summaries = MAGIC_CELLBENDER.out.summary.mix(SC_SOUPX.out.summary, SC_DECONTX.out.summary, AMBIENT_SKIPPED.out.summary) // channel: [ capture_meta, ambient_summary.json ], every capture
}
