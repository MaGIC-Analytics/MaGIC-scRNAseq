//
// Contaminant screening with Kraken2 and Bracken, one screen per library.
//
//   library selection: gex and parse_wt libraries; csp, hto, vdj_t and vdj_b libraries are not
//                      screened
//   read choice      : the cDNA read by chemistry, read 1 (fastq_1) of a parse_* library and read
//                      2 (fastq_2) of every other one (10x)
//   -> POOLED_SUBSAMPLE: one subsample of --kraken_subsample_n reads (seed --seed) over all
//                        lanes of the library together, without a pooled copy; an empty library
//                        gives an empty subsample, a library with fewer reads all its reads
//   -> read guard   : a library whose subsample holds no record never reaches Kraken2
//   -> KRAKEN2_KRAKEN2(reads, db, save_output_fastqs = false, save_reads_assignment = false),
//      single-end
//   -> Bracken guard: a report goes to Bracken only if one taxon at exactly rank bracken_level
//                     has a clade read count of at least Bracken's threshold
//   -> BRACKEN_BRACKEN
//
// MultiQC gets one file per screened library: the Bracken kraken-style report when Bracken ran,
// otherwise the Kraken2 report. Libraries removed by a guard get a log warning and still finish
// the pipeline. In stub runs both guards pass every library (stub files are empty by design).
//
// KRAKEN_SCREEN_TABLE (one task for all screened libraries) turns the screen into shares of the
// library: it reads each library's Kraken2 report (none when its subsample was empty), its
// Bracken table when Bracken ran and the subsample's counts (the lanes and the reads of the cDNA
// read over all lanes: pool and library), and writes two MultiQC custom-content files (emit
// screen_mqc).
//
// Krona: every screened library's Kraken2 report is converted
// (KRAKENTOOLS_KREPORT2KRONA, <id>.txt) and rendered twice with KRONA_KTIMPORTTEXT: one HTML per
// library (<id>.krona.html) and one combined HTML of all screened libraries (kraken2_krona.html,
// datasets sorted by library ID, so -resume holds). A report without classified reads gives a
// plot with only "Unclassified" (both tools exit 0 on it); such a library is in the combined file
// too.
//

include { POOLED_SUBSAMPLE                    } from '../../../modules/local/pooled_subsample/main'
include { KRAKEN2_KRAKEN2                     } from '../../../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN_BRACKEN                     } from '../../../modules/nf-core/bracken/bracken/main'
include { KRAKEN_SCREEN_TABLE                 } from '../../../modules/local/kraken_screen_table/main'
include { KRAKENTOOLS_KREPORT2KRONA           } from '../../../modules/nf-core/krakentools/kreport2krona/main'
include { KRONA_KTIMPORTTEXT as KRONA_SAMPLE  } from '../../../modules/nf-core/krona/ktimporttext/main'
include { KRONA_KTIMPORTTEXT as KRONA_COMBINED } from '../../../modules/nf-core/krona/ktimporttext/main'

//
// True when read 1 (the first file; the only one for single-end data) holds at least one FASTQ
// record. The reads element is a bare path (single end) or a list (paired end). Reads at most
// the first four lines through a gzip stream: this runs in the head process. A zero-byte gzip,
// a gzip without records or a blank line is no record.
//
def fastqHasRecord(reads) {
    def files = reads == null ? [] : [ reads ].flatten().findAll { item -> item != null }
    if (!files) {
        return false
    }
    def read1 = files[0] instanceof java.nio.file.Path ? files[0] : file(files[0].toString())
    def raw = java.nio.file.Files.newInputStream(read1)
    def lines = []
    try {
        def stream = read1.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        def reader = new java.io.BufferedReader(new java.io.InputStreamReader(stream))
        lines = (1..4).collect { _line_number -> reader.readLine() }.findAll { line -> line != null }
    } catch (java.io.EOFException _e) {
        // a zero-byte file, or a gzip stream that ends before its first record
        lines = []
    }
    raw.close()
    return lines.size() == 4 && lines[0].startsWith('@') && lines[1].length() > 0 && lines[2].startsWith('+')
}

//
// True when a Kraken2 report has a taxon whose rank code equals `level` exactly ('S' passes,
// 'S1' does not) and whose clade read count is at least `threshold`. Report columns are
// tab-separated: percentage, clade reads, direct reads, [two minimizer columns with
// --report-minimizer-data], rank code, taxid, name; the rank code is read as the third column
// from the end.
//
def krakenReportHasRank(report, level, threshold) {
    def report_path = report instanceof java.nio.file.Path ? report : file(report.toString())
    return report_path.readLines().any { line ->
        def fields = line.split('\t', -1)
        def clade  = fields.size() >= 6 ? fields[1].trim() : ''
        fields.size() >= 6 && fields[fields.size() - 3].trim() == level && clade.isLong() && clade.toLong() >= threshold
    }
}

//
// [ meta, item ] -> [ meta.id, item ], to join channels on the library ID
//
def keyedById(ch) {
    return ch.map { meta, item -> [ meta.id, item ] }
}

//
// The lane files of a library's cDNA read, or null for a library that is not screened. Only
// gene-expression libraries are screened (gex and parse_wt); csp, hto, vdj_t and vdj_b are not.
// The cDNA read follows the chemistry: read 1 for Parse (parse_*), whose read 2 holds the
// barcodes, and read 2 for 10x (10x_*, and auto, which only the 10x aligners accept), whose read
// 1 holds the barcode and UMI.
//
def cdnaReads(meta, fastq_1, fastq_2) {
    if (!(meta.modality in [ 'gex', 'parse_wt' ])) {
        return null
    }
    return meta.chemistry.toString().startsWith('parse_') ? fastq_1 : fastq_2
}

workflow CONTAMINANT_SCREEN {

    take:
    ch_libraries  // channel: [ library_meta, [ fastq_1, ... ], [ fastq_2, ... ] ], lanes in order; library_meta has id, sample, modality, chemistry, single_end
    ch_kraken_db  // value: [ [:], dir ], Kraken2 database with the Bracken kmer distributions
    bracken_level // string: Bracken rank code, e.g. 'S'

    main:

    def stub_run = workflow.stubRun

    // Bracken 3.1's wrapper passes -t 10 unless told otherwise; the pipeline passes no -t
    def bracken_threshold = 10

    //
    // Library selection and read choice: the cDNA read's lane files of every screened library
    //
    def ch_cdna = ch_libraries
        .map { meta, fastq_1, fastq_2 -> [ meta, cdnaReads(meta, fastq_1, fastq_2) ] }
        .filter { _meta, reads -> reads != null }

    //
    // One subsample over all lanes together. POOLED_SUBSAMPLE writes an empty FASTQ for a library
    // without reads, and every read of a library with fewer reads than asked for.
    //
    POOLED_SUBSAMPLE(ch_cdna)

    //
    // Read guard before Kraken2: a library whose subsample holds no record is dropped with one
    // warning line and never reaches Kraken2; it keeps its row in the screening table
    //
    def ch_kraken_input = POOLED_SUBSAMPLE.out.fastq.filter { meta, reads ->
        def keep = stub_run || fastqHasRecord(reads)
        if (!keep) {
            log.warn("Library '${meta.id}': no reads to screen for contaminants (its cDNA subsample is empty); Kraken2 and Bracken are skipped for this library")
        }
        keep
    }

    KRAKEN2_KRAKEN2(ch_kraken_input, ch_kraken_db, false, false)

    //
    // Bracken guard: Bracken exits non-zero when no taxon at the
    // requested rank reaches its threshold
    //
    def ch_bracken_input = KRAKEN2_KRAKEN2.out.report.filter { meta, report ->
        def keep = stub_run || krakenReportHasRank(report, bracken_level, bracken_threshold)
        if (!keep) {
            log.warn("Library '${meta.id}': no taxon at rank '${bracken_level}' with at least ${bracken_threshold} reads in the Kraken2 report; Bracken is skipped for this library")
        }
        keep
    }

    BRACKEN_BRACKEN(ch_bracken_input, ch_kraken_db)

    //
    // One MultiQC file per screened library: Bracken's kraken-style report, else Kraken2's
    //
    def ch_multiqc_files = KRAKEN2_KRAKEN2.out.report
        .join(BRACKEN_BRACKEN.out.txt, by: [0], remainder: true)
        .map { _meta, kraken_report, bracken_txt -> bracken_txt ?: kraken_report }

    //
    // Screening table: one row per subsampled library, joined on meta.id. A library whose
    // subsample was empty has no Kraken2 report and keeps its row (0 reads screened).
    //
    def ch_screen_rows = POOLED_SUBSAMPLE.out.counts
        .map { meta, counts -> [ meta.id, [ meta, counts ] ] }
        .join(keyedById(KRAKEN2_KRAKEN2.out.report), by: [0], remainder: true)
        .join(keyedById(BRACKEN_BRACKEN.out.reports), by: [0], remainder: true)
        .filter { row -> row[1] != null }

    def ch_screen_input = ch_screen_rows
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { rows -> rows.size() > 0 }
        .map { rows ->
            def samples = rows.collect { row ->
                [
                    id: row[0],
                    sample: row[1][0].sample,
                    kraken2: row[2] != null ? row[2].name : null,
                    bracken: row[3] != null ? row[3].name : null,
                    subsample: row[1][1].name
                ]
            }
            [
                [ id: 'kraken_screen' ],
                samples,
                rows.findAll { row -> row[2] != null }.collect { row -> row[2] },
                rows.findAll { row -> row[3] != null }.collect { row -> row[3] },
                rows.collect { row -> row[1][1] }
            ]
        }

    KRAKEN_SCREEN_TABLE(ch_screen_input, bracken_level)

    def ch_screen_mqc = KRAKEN_SCREEN_TABLE.out.mqc
        .flatMap { _meta, screening, library -> [ screening, library ] }

    //
    // Krona: one plot per screened library and one combined plot, from the Kraken2 reports
    //
    KRAKENTOOLS_KREPORT2KRONA(KRAKEN2_KRAKEN2.out.report)

    KRONA_SAMPLE(KRAKENTOOLS_KREPORT2KRONA.out.txt)

    KRONA_COMBINED(
        KRAKENTOOLS_KREPORT2KRONA.out.txt
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .filter { rows -> rows.size() > 0 }
            .map { rows -> [ [ id: 'kraken2_krona' ], rows.collect { _meta, txt -> txt } ] }
    )

    emit:
    subsample        = POOLED_SUBSAMPLE.out.fastq  // channel: [ meta, <id>.kraken_subsample.fastq.gz ]
    subsample_counts = POOLED_SUBSAMPLE.out.counts // channel: [ meta, <id>.kraken_subsample.subsample.json ]
    kraken_report    = KRAKEN2_KRAKEN2.out.report  // channel: [ meta, <id>.kraken2.report.txt ]
    bracken_report   = BRACKEN_BRACKEN.out.reports // channel: [ meta, <id>.tsv ]
    multiqc_files    = ch_multiqc_files            // channel: path, one Kraken-type report per screened library
    screen_mqc       = ch_screen_mqc               // channel: path, the screening table and the General Statistics file (custom content)
    screen_table     = KRAKEN_SCREEN_TABLE.out.mqc.map { _meta, screening, _library -> screening } // channel: path, the screening table alone; at most one item
    krona_html       = KRONA_SAMPLE.out.html.mix(KRONA_COMBINED.out.html) // channel: [ meta, html ], <id>.krona.html per library and kraken2_krona.html
}
