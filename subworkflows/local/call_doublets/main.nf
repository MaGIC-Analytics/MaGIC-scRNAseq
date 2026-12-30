//
// CALL_DOUBLETS: doublets of each capture, called on its raw counts by scDblFinder and by the two
// Python callers (DoubletDetection, and SOLO on the GPU or Scrublet) side by side, then joined by
// barcode with their votes and the consensus. Nothing is filtered here. Floors, rates and thresholds
// are the modules' own.
//

include { SC_DOUBLETSPY as MAGIC_DOUBLETS_PY  } from '../../../modules/magic/sc/doubletspy/main'
include { SC_DOUBLETVOTE                      } from '../../../modules/magic/sc/doubletvote/main'
include { SC_SCDBLFINDER as MAGIC_SCDBLFINDER } from '../../../modules/magic/sc/scdblfinder/main'
include { joinCaptures                        } from '../utils_nfcore_scrnaseq_pipeline'

workflow CALL_DOUBLETS {

    take:
    ch_counts // channel: [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]

    main:
    def ch_filtered = ch_counts.map { capture_meta, filtered, _unfiltered -> [ capture_meta, filtered ] }

    // No doublets are known from elsewhere: hashtag multiplets exist only in pooled captures
    MAGIC_SCDBLFINDER(ch_filtered.map { capture_meta, filtered -> [ capture_meta, filtered, [] ] })
    MAGIC_DOUBLETS_PY(ch_filtered)
    SC_DOUBLETVOTE(
        joinCaptures(
            MAGIC_SCDBLFINDER.out.calls.join(MAGIC_SCDBLFINDER.out.summary, failOnMismatch: true, failOnDuplicate: true),
            MAGIC_DOUBLETS_PY.out.calls.join(MAGIC_DOUBLETS_PY.out.summary, failOnMismatch: true, failOnDuplicate: true)
        )
    )

    emit:
    doublets  = SC_DOUBLETVOTE.out.doublets // channel: [ capture_meta, doublets.tsv ]
    summaries = SC_DOUBLETVOTE.out.summary  // channel: [ capture_meta, doublet_summary.json ]
}
