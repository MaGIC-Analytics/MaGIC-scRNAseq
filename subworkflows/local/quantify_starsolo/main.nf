//
// STARsolo on the gene-expression library of each capture: alignment, barcode and UMI
// demultiplexing, counting and cell calling in one task per capture.
//
//   reads     : the lanes of the library as two comma-joined lists, the cDNA read (read 2) first;
//               no lane is concatenated or copied
//   whitelist : by the capture's chemistry. STAR reads a whitelist as plain text only, so a list
//               whose name ends in .gz is unpacked once per distinct list, whatever the number of
//               captures that use it; a plain list is used as it is
//   geometry  : barcode, UMI and strand by chemistry (starsoloGeometry), which reach the module's
//               ext.args as the key 'geometry' of the task's meta map; the emitted maps are the
//               capture_meta as given
//   counts    : Gene, GeneFull_Ex50pAS and Velocyto, each with its raw and filtered matrices. The
//               GTF is that of the index, so none is given at the alignment
//   BAM       : only when ext.args asks for one
//

include { GUNZIP as GUNZIP_WHITELIST } from '../../../modules/nf-core/gunzip/main'
include { STAR_STARSOLO              } from '../../../modules/nf-core/star/starsolo/main'
include { isUrl                      } from '../utils_nfcore_scrnaseq_pipeline'
include { starsoloGeometry           } from '../utils_nfcore_scrnaseq_pipeline'
include { whitelistProblem           } from '../utils_nfcore_scrnaseq_pipeline'

workflow QUANTIFY_STARSOLO {

    take:
    ch_reads      // channel: [ capture_meta, [ fastq_1, ... ], [ fastq_2, ... ] ], lanes in order; capture_meta has id and chemistry (a versioned 10x value)
    whitelists    // map: chemistry to whitelist path (text), one barcode per line, gzipped or not
    ch_star_index // value: [ meta, dir ], a STAR index built with a GTF

    main:

    //
    // One item per distinct whitelist of the run: [ path as text, plain file ]. The start-up checks
    // have looked at the first lines of a local list; a list given as a URL is checked here.
    //
    def ch_lists = ch_reads
        .map { capture_meta, _fastq_1, _fastq_2 -> whitelistOf(capture_meta, whitelists) }
        .unique()
        .branch { list ->
            gzipped: list.endsWith('.gz')
            plain: true
        }
    GUNZIP_WHITELIST(ch_lists.gzipped.map { list -> [ [ id: file(list).simpleName, list: list ], file(list, checkIfExists: true) ] })
    def ch_whitelists = ch_lists.plain
        .map { list -> [ list, file(list, checkIfExists: true) ] }
        .mix(GUNZIP_WHITELIST.out.gunzip.map { meta, unpacked -> [ meta.list, unpacked ] })
        .map { list, plain ->
            def problem = isUrl(list) ? whitelistProblem(plain) : null
            if (problem) {
                error("STARsolo whitelist '${list}' ${problem}")
            }
            [ list, plain ]
        }

    //
    // One STARsolo task per capture. STAR_STARSOLO takes the files in the order lane 1 read 1,
    // lane 1 read 2, lane 2 read 1, ... and gives STAR the read 2 list, then the read 1 list.
    //
    def ch_solo = ch_reads
        .map { capture_meta, fastq_1, fastq_2 -> [ whitelistOf(capture_meta, whitelists), capture_meta, [ fastq_1, fastq_2 ].transpose().flatten() ] }
        .combine(ch_whitelists, by: 0)
        .multiMap { _list, capture_meta, reads, whitelist ->
            reads: [ capture_meta + [ geometry: starsoloGeometry(capture_meta.chemistry) ], 'CB_UMI_Simple', reads, [] ]
            whitelist: [ capture_meta, whitelist ]
        }
    STAR_STARSOLO(
        ch_solo.reads,
        ch_solo.whitelist,
        ch_star_index,
        [ [:], [] ], // GTF: the index holds it
        [ [:], [] ]  // further splice junctions
    )

    emit:
    solo = captureKeyed(STAR_STARSOLO.out.counts)
        .join(captureKeyed(STAR_STARSOLO.out.log_final), failOnMismatch: true, failOnDuplicate: true) // channel: [ capture_meta, <id>.Solo.out, <id>.Log.final.out ]
    bam  = captureKeyed(STAR_STARSOLO.out.bam_sorted)    // channel: [ capture_meta, <id>.Aligned.sortedByCoord.out.bam ], only when a BAM is asked for
}

//
// The whitelist of a capture's chemistry; the run stops when there is none (a channel item of
// null would drop the capture without a word)
//
def whitelistOf(capture_meta, whitelists) {
    def list = whitelists[capture_meta.chemistry]
    if (!list) {
        error("Capture '${capture_meta.id}': no STARsolo barcode whitelist for chemistry ${capture_meta.chemistry}")
    }
    return list
}

//
// [ meta, item ] of a STARsolo task with the capture_meta as it was given
//
def captureKeyed(ch) {
    return ch.map { meta, item -> [ meta.findAll { key, _value -> key != 'geometry' }, item ] }
}
