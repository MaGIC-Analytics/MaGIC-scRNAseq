//
// DEMUX_OR_MERGE_SAMPLES: the boundary between captures and biological samples. It takes the
// per-capture channels, every item keyed by its capture_meta, and emits one item per biological
// sample: [ sample_meta, <sample>.sample.h5ad ], sample_meta = [ id, chemistry ] with the chemistry
// that the aligner detected, where it detects one.
//
// A capture that holds one sample passes through: its called cells with the denoised counts of the
// ambient step and the doublet calls attached. A capture without denoised counts goes on with its
// raw counts alone. Pools and samples from several captures are not supported yet; they do not
// reach this step.
//

include { SC_SAMPLES       } from '../../../modules/magic/sc/samples/main'
include { joinCaptures     } from '../utils_nfcore_scrnaseq_pipeline'
include { joinOptional     } from '../utils_nfcore_scrnaseq_pipeline'
include { sampleDefinition } from '../utils_nfcore_scrnaseq_pipeline'
include { sampleMeta       } from '../utils_nfcore_scrnaseq_pipeline'

workflow DEMUX_OR_MERGE_SAMPLES {

    take:
    ch_counts      // channel: [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]
    ch_denoised    // channel: [ capture_meta, carrier ]          ambient removal, per capture; absent for a capture without denoised counts
    ch_doublets    // channel: [ capture_meta, doublets.tsv ]     doublet callers, per capture
    ch_assignments // channel: [ capture_meta, assignments.tsv ]  pools only
    ch_splice      // channel: [ capture_meta, splice archive ]   only with --run_velocity
    ch_facts       // channel: [ capture_meta, [ sample, ... ], metrics.json, ambient_summary.json, doublet_summary.json ]   every capture

    main:
    // Every capture has counts, facts and doublet calls; the other three are there or not
    def ch_required = joinCaptures(joinCaptures(ch_counts, ch_facts), ch_doublets)
    def ch_captures = joinOptional(joinOptional(joinOptional(ch_required, ch_denoised), ch_assignments), ch_splice)
        .multiMap { capture_meta, filtered, unfiltered, samples, metrics, ambient_summary, doublet_summary, doublets, denoised, assignments, splice ->
            files: [ capture_meta, sampleDefinition(capture_meta, samples), filtered, unfiltered, denoised, ambient_summary, doublets, doublet_summary, assignments, splice ]
            sample_meta: [ capture_meta, sampleMeta(capture_meta, samples, metrics) ]
        }
    SC_SAMPLES(ch_captures.files)

    emit:
    samples = joinCaptures(SC_SAMPLES.out.sample, ch_captures.sample_meta)
        .map { _capture_meta, sample, sample_meta -> [ sample_meta, sample ] } // channel: [ sample_meta, sample.h5ad ]
}
