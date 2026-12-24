//
// DEMUX_OR_MERGE_SAMPLES: the boundary between captures and biological samples. It takes the
// per-capture channels, every item keyed by its capture_meta, and emits one item per biological
// sample: [ sample_meta, <sample>.sample.h5ad ].
//
// A capture that holds one sample passes through; a pool (hashtags, Flex probe barcodes, Parse
// wells) is split by its assignments and --sample_map; a sample with cells from several captures
// is merged. Ambient counts and splice counts are attached from their carriers.
//
// No step writes a sample object yet: every input is accepted and the emitted channel is empty.
//

workflow DEMUX_OR_MERGE_SAMPLES {

    take:
    ch_counts      // channel: [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]
    ch_denoised    // channel: [ capture_meta, carrier ]          ambient removal, per capture
    ch_doublets    // channel: [ capture_meta, doublets.tsv ]     doublet callers, per capture
    ch_assignments // channel: [ capture_meta, assignments.tsv ]  pools only
    ch_splice      // channel: [ capture_meta, splice archive ]   only with --run_velocity

    main:
    def ch_samples = ch_counts
        .mix(ch_denoised, ch_doublets, ch_assignments, ch_splice)
        .filter { _item -> false }

    emit:
    samples = ch_samples // channel: [ sample_meta, sample.h5ad ]
}
