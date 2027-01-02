//
// Subworkflow with functionality specific to the magic/scrnaseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message
    pipeline_params   //     map: params, for the input tables and the start-up checks

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Read every input table (nf-schema validates each against its schema), normalise the
    // --input rows and run every start-up check synchronously, so that a wrong run stops
    // before any task starts. One message lists every problem found.
    //
    def tables  = readInputTables(pipeline_params)
    def startup = validateStartup(pipeline_params, tables)

    emit:
    captures = channel.fromList(startup.captures) // [ capture_meta, [ library, ... ] ]
    matrices = channel.fromList(startup.matrices) // [ capture_meta, matrix_row ]
    h5ad     = channel.fromList(startup.h5ad)     // [ meta, h5ad, vdj_h5mu | [], prot_h5ad | [] ]
    versions = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    //
    // Completion summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: values and text
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// A table cell or parameter as trimmed text; an empty cell (nf-schema gives []), an empty
// string or null is null
//
def textValue(value) {
    if (value == null || (value instanceof List && value.isEmpty())) {
        return null
    }
    def text = value.toString().trim()
    return text ? text : null
}

//
// Names are data: every value that reaches a message passes a character allow-list (other
// characters become '?') and a length cap
//
def printable(value, allowed, max_length) {
    def text = value == null ? '' : value.toString()
    def clean = text.collect { ch -> ch ==~ allowed ? ch : '?' }.join('')
    return clean.length() > max_length ? clean.substring(0, max_length) + '...' : clean
}

def idText(value) {
    return printable(value, /[A-Za-z0-9_.-]/, 128)
}

def pathText(value) {
    return printable(value, /[A-Za-z0-9_.\/:+=@,~-]/, 256)
}

def barcodeText(value) {
    return printable(value, /[A-Za-z0-9_.:,+-]/, 64)
}

//
// A value with a URL scheme (https://, s3://, ...) is left to Nextflow, so a start never
// depends on the network
//
def isUrl(value) {
    return value != null && value.toString() ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.*/
}

//
// A comma-separated list of paths or names as a list of trimmed, non-empty values
//
def splitList(value) {
    def text = textValue(value)
    return text ? text.tokenize(',').collect { item -> item.trim() }.findAll { item -> item } : []
}

//
// True when a local path exists; a URL counts as existing
//
def pathExists(value) {
    return isUrl(value) || file(value.toString()).exists()
}

//
// The key by which two FASTQ paths are compared: the absolute, normalised local path, or
// the URL as written
//
def pathKey(value) {
    if (isUrl(value)) {
        return value.toString()
    }
    return file(value.toString()).toAbsolutePath().normalize().toString()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: vocabularies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Sample-name endings that set the modality when the modality is auto. Matched exactly and
// in lowercase; parse_wt has none.
//
def modalitySuffixes() {
    return [ gex: '_gex', csp: '_csp', hto: '_hto', vdj_t: '_vdjt', vdj_b: '_vdjb' ]
}

//
// The 10x chemistries that name their version. STARsolo takes its barcode whitelist and
// UMI length from them, so it accepts no other value.
//
def versioned10xChemistries() {
    return [ '10x_3p_v2', '10x_3p_v3', '10x_3p_v4', '10x_5p_v2', '10x_5p_v3' ]
}

//
// Where STARsolo finds the barcode and the UMI on read 1 (start positions counted from 1, lengths
// in bases), and the strand of the cDNA read (read 2) relative to the transcript, for each
// versioned 10x chemistry. The values are those of the chemistry definitions of Cell Ranger
// 11.0.0 (chemistry_defs.json; offsets there count from 0): SC3Pv2, SC3Pv3-polyA and
// SC3Pv4-polyA for 3', SC5P-R2 and SC5P-R2-v3 for 5'. Another chemistry stops the run.
//
def starsoloGeometry(chemistry) {
    def geometries = [
        '10x_3p_v2': [ umi_length: 10, strand: 'Forward' ],
        '10x_3p_v3': [ umi_length: 12, strand: 'Forward' ],
        '10x_3p_v4': [ umi_length: 12, strand: 'Forward' ],
        '10x_5p_v2': [ umi_length: 10, strand: 'Reverse' ],
        '10x_5p_v3': [ umi_length: 12, strand: 'Reverse' ],
    ]
    def geometry = geometries.get(chemistry.toString())
    if (geometry == null) {
        error("STARsolo has no barcode geometry for chemistry '${chemistry}': it takes ${versioned10xChemistries().join(', ')}")
    }
    return [ barcode_start: 1, barcode_length: 16, umi_start: 17 ] + geometry
}

//
// 3' gene-expression chemistries: Cell Ranger runs V(D)J only beside 5' or Flex
//
def threePrimeChemistries() {
    return [ '10x_3p', '10x_3p_v2', '10x_3p_v3', '10x_3p_v4' ]
}

def parseChemistries() {
    return [ 'parse_v1', 'parse_v2', 'parse_v3', 'parse_v4' ]
}

//
// The enum of one column of a samplesheet schema (assets/schema_*.json)
//
def schemaEnum(schema_path, column) {
    def schema = new groovy.json.JsonSlurper().parseText(file(schema_path.toString()).text)
    return schema.items.properties[column].get('enum')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: input normalisation (--input), in the order they apply
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// 1. Modality. auto takes the modality from the sample-name ending (_gex, _csp, _hto, _vdjt,
// _vdjb). Without an ending, auto is parse_wt when the row's written chemistry is a Parse value
// or the run's aligner is split-pipe, and gex otherwise. A modality written in the table wins
// over the ending.
//
def resolveModality(sample, modality, chemistry, aligner) {
    def written = textValue(modality) ?: 'auto'
    if (written != 'auto') {
        return written
    }
    def name = textValue(sample) ?: ''
    def match = modalitySuffixes().find { _mod, suffix -> name.endsWith(suffix) }
    if (match) {
        return match.key
    }
    def parse = (textValue(chemistry) ?: '').startsWith('parse_') || textValue(aligner) == 'splitpipe'
    return parse ? 'parse_wt' : 'gex'
}

//
// 2. Canonical sample ID. The ending of the resolved modality is removed, for auto and for a
// written modality alike. Returns [ canonical, problem ]: the ending of another modality is not
// removed and is a problem, as is a name that is nothing but an ending.
//
def canonicalSample(sample, modality) {
    def name = textValue(sample) ?: ''
    def own = modalitySuffixes().get(modality)
    if (own && name == own) {
        return [ name, "is only the name ending '${own}' of modality ${modality}, which leaves no sample ID" ]
    }
    if (own && name.endsWith(own)) {
        return [ name.substring(0, name.length() - own.length()), null ]
    }
    def other = modalitySuffixes().find { mod, suffix -> mod != modality && name.endsWith(suffix) }
    if (other) {
        return [ name, "ends in '${other.value}', the name ending of modality ${other.key}, but its modality is ${modality}: rename the library or correct its modality" ]
    }
    return [ name, null ]
}

//
// 3. Chemistry. auto means 10x_flex when --flex_probe_set or --custom_probes_csv is given as
// a parameter, and is otherwise left to Cell Ranger's detection.
//
def resolveChemistry(chemistry, flex_given) {
    def written = textValue(chemistry) ?: 'auto'
    return written == 'auto' && flex_given ? '10x_flex' : written
}

//
// The aligner of a capture: the --aligner value, or with auto split-pipe for a Parse
// chemistry and Cell Ranger for every other
//
def resolveAligner(aligner, chemistry) {
    def chosen = textValue(aligner) ?: 'auto'
    if (chosen != 'auto') {
        return chosen
    }
    return (textValue(chemistry) ?: '').startsWith('parse_') ? 'splitpipe' : 'cellranger'
}

//
// 5. The capture ID: the canonical sample (with --sample_map, the pool), or
// <sample>__<capture> when the capture column is filled
//
def captureId(sample, capture) {
    def cap = textValue(capture)
    return cap ? "${sample}__${cap}".toString() : sample.toString()
}

//
// The pool type of each pool_id of --sample_map (its demux_type). Returns [ types, problems ]:
// a pool whose rows name more than one demux_type is a problem.
//
def samplemapPoolTypes(sample_map_rows) {
    def types = [:]
    def problems = []
    (sample_map_rows ?: []).groupBy { row -> textValue(row.pool_id) }.each { pool, rows ->
        def kinds = rows.collect { row -> textValue(row.demux_type) }.unique()
        if (kinds.size() > 1) {
            problems << "--sample_map: pool '${idText(pool)}' has rows of more than one demux_type (${kinds.collect { k -> idText(k) }.join(', ')}); a pool is split one way"
        }
        types[pool] = kinds[0]
    }
    return [ types, problems ]
}

//
// The --input rows normalised: rules 1 to 5 in order (modality, canonical sample, chemistry,
// lanes, captures). Each row is a map with the columns of assets/schema_input.json and its
// 1-based row number under the key 'row'. Returns
//   [ captures: [ [ capture_meta, [ library, ... ] ], ... ], problems: [ text, ... ] ]
// in order of first appearance. capture_meta is [ id, chemistry, aligner, pool_type ] and
// never changes after this point. A library is
//   [ sample, modality, chemistry, feature_ref, capture, lanes: [ [ row, fastq_1, fastq_2 ], ... ] ]
// with feature_ref the library's own cell, or for csp and hto libraries --feature_ref.
//
def normaliseInputRows(rows, pipeline_params, pool_types) {
    def flex_given = (textValue(pipeline_params.flex_probe_set) || textValue(pipeline_params.custom_probes_csv)) ? true : false
    def problems = []

    // Rules 1 to 3, row by row
    def resolved = (rows ?: []).collect { row ->
        def sample   = textValue(row.sample)
        def modality = resolveModality(sample, row.modality, row.chemistry, pipeline_params.aligner)
        def canonical_and_problem = canonicalSample(sample, modality)
        if (canonical_and_problem[1]) {
            problems << "--input row ${row.row}: sample '${idText(sample)}' ${canonical_and_problem[1]}"
        }
        def capture = textValue(row.capture)
        [
            row        : row.row,
            sample     : canonical_and_problem[0],
            modality   : modality,
            chemistry  : resolveChemistry(row.chemistry, flex_given),
            feature_ref: textValue(row.feature_ref),
            capture    : capture,
            capture_id : captureId(canonical_and_problem[0], capture),
            fastq_1    : row.fastq_1,
            fastq_2    : row.fastq_2,
        ]
    }

    // Rule 4: rows with the same canonical sample, modality and capture are the lanes of one
    // library; they must agree in chemistry and in feature_ref
    def libraries = resolved.groupBy { r -> [ r.sample, r.modality, r.capture ] }
    libraries.each { key, lanes ->
        def where = "sample '${idText(key[0])}', modality ${key[1]}" + (key[2] ? ", capture '${idText(key[2])}'" : '')
        def row_list = lanes.collect { lane -> lane.row }.join(', ')
        def chemistries = lanes.collect { lane -> lane.chemistry }.unique()
        if (chemistries.size() > 1) {
            problems << "--input rows ${row_list}: the lanes of one library (${where}) disagree in chemistry (${chemistries.collect { c -> idText(c) }.join(', ')}); the lanes of a library have one chemistry"
        }
        def refs = lanes.collect { lane -> lane.feature_ref ?: '' }.unique()
        if (refs.size() > 1) {
            problems << "--input rows ${row_list}: the lanes of one library (${where}) disagree in feature_ref (${refs.collect { f -> f ? "'${pathText(f)}'" : 'empty' }.join(', ')}); the lanes of a library have one feature reference"
        }
    }

    // Rule 5: captures, with an ID of at most 64 characters
    def captures = resolved.groupBy { r -> r.capture_id }.collect { capture_id, capture_rows ->
        if (capture_id.length() > 64) {
            problems << "--input rows ${capture_rows.collect { r -> r.row }.unique().join(', ')}: the capture ID '${idText(capture_id)}' (<sample>__<capture>) is ${capture_id.length()} characters; at most 64 are allowed"
        }
        def libs = capture_rows.groupBy { r -> [ r.sample, r.modality, r.capture ] }.collect { _key, lanes ->
            def first = lanes[0]
            [
                sample     : first.sample,
                modality   : first.modality,
                chemistry  : first.chemistry,
                feature_ref: first.feature_ref ?: (first.modality in [ 'csp', 'hto' ] ? textValue(pipeline_params.feature_ref) : null),
                capture    : first.capture,
                lanes      : lanes.collect { lane -> [ row: lane.row, fastq_1: lane.fastq_1, fastq_2: lane.fastq_2 ] },
            ]
        }
        // The capture's chemistry is that of its gene-expression library (gex or parse_wt);
        // a capture without one takes the chemistry of its first library
        def expression = libs.find { lib -> lib.modality in [ 'gex', 'parse_wt' ] } ?: libs[0]
        def capture_meta = [
            id       : capture_id,
            chemistry: expression.chemistry,
            aligner  : resolveAligner(pipeline_params.aligner, expression.chemistry),
            pool_type: pool_types.get(capture_rows[0].sample) ?: 'none',
        ]
        [ capture_meta, libs ]
    }
    return [ captures: captures, problems: problems ]
}

//
// The --input_matrices rows as [ capture_meta, row ]: one capture per row, its ID the sample
// (the pool with --sample_map), chemistry unknown when not given, aligner none
//
def normaliseMatrixRows(rows, pool_types) {
    return (rows ?: []).collect { row ->
        def sample = textValue(row.sample)
        def meta = [
            id       : sample,
            chemistry: textValue(row.chemistry) ?: 'unknown',
            aligner  : 'none',
            pool_type: pool_types.get(sample) ?: 'none',
        ]
        def values = row.findAll { key, _value -> key != 'row' }.collectEntries { key, value ->
            [ (key): value instanceof List && value.isEmpty() ? null : value ]
        }
        [ meta, values ]
    }
}

//
// The libraries of one capture as channel items, one per library, in the capture's order:
//   [ library_meta, [ fastq_1, ... ], [ fastq_2, ... ] ]
// with the lanes in their order in --input; nothing is concatenated or copied. library_meta is
// [ id, capture_id, sample, modality, chemistry, single_end ]: id is <capture_id>_<modality>,
// unique in the run because a capture holds at most one library per modality (the rows of one
// canonical sample, modality and capture are the lanes of one library), and single_end is true
// for the tools of the read QC, which read the files of one read at a time.
//
def captureLibraries(capture_meta, libraries) {
    return (libraries ?: []).collect { library ->
        def meta = [
            id        : "${capture_meta.id}_${library.modality}".toString(),
            capture_id: capture_meta.id,
            sample    : library.sample,
            modality  : library.modality,
            chemistry : library.chemistry,
            single_end: true,
        ]
        [ meta, library.lanes.collect { lane -> fastqFile(lane.fastq_1) }, library.lanes.collect { lane -> fastqFile(lane.fastq_2) } ]
    }
}

//
// A FASTQ cell of --input as a file: nf-schema gives a path, a plain map gives text
//
def fastqFile(value) {
    return value instanceof Path ? value : file(value.toString())
}

//
// The MultiQC sample names of the FastQC reports of one library. FastQC is given the files of
// all lanes in the order lane 1 read 1, lane 1 read 2, lane 2 read 1, ..., and names them
// <id>_1, <id>_2, ...; each line renames one of them <id>_lane<k>_R<r> (tab-separated), lanes
// counted in their order in --input
//
def fastqcSampleNames(library_id, lane_count) {
    return (1..(2 * lane_count)).collect { index ->
        "${library_id}_${index}\t${library_id}_lane${(index + 1).intdiv(2)}_R${2 - index % 2}".toString()
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: from captures to samples
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The captures of --input that this version cannot analyse, as [ capture ID: what is not supported ].
// The start-up refuses a run that has one.
//
def unsupportedCaptures(captures) {
    def captures_of = [:].withDefault { _sample -> [] }
    captures.each { capture_meta, libraries ->
        libraries.collect { lib -> lib.sample }.unique().each { sample -> captures_of[sample] << capture_meta.id }
    }
    return captures.collectEntries { capture_meta, libraries ->
        def others = libraries.collect { lib -> lib.modality }.unique().findAll { modality -> !(modality in [ 'gex', 'parse_wt' ]) }
        def subject = null
        if (capture_meta.chemistry in parseChemistries() || libraries.any { lib -> lib.modality == 'parse_wt' }) {
            subject = 'Parse libraries are'
        } else if (capture_meta.pool_type != 'none') {
            subject = "splitting a pool (${capture_meta.pool_type}) into its samples is"
        } else if (capture_meta.chemistry == '10x_flex') {
            subject = '10x Flex libraries are'
        } else if (others) {
            subject = "${others.join(', ')} libraries are"
        } else if (libraries.any { lib -> captures_of[lib.sample].size() > 1 }) {
            subject = 'merging the captures of one sample is'
        }
        [ (capture_meta.id): subject ? "${subject} not supported in this version".toString() : null ]
    }.findAll { _id, reason -> reason != null }
}

//
// The lanes of a capture for Cell Ranger: [ modalities, read 1 files, read 2 files ], one entry per
// lane, library by library in the order of --input
//
def cellrangerLanes(libraries) {
    def lanes = libraries.collectMany { lib -> lib.lanes.collect { lane -> [ lib.modality, fastqFile(lane.fastq_1), fastqFile(lane.fastq_2) ] } }
    return [ 0, 1, 2 ].collect { column -> lanes.collect { lane -> lane[column] } }
}

//
// The figures of Cell Ranger's metrics.json files as the text of a MultiQC table, one row per
// capture; shares are in percent, and a figure the file lacks is empty
//
def cellrangerTable(figures) {
    def counts = [ 'cells', 'mean_reads_per_cell', 'median_genes_per_cell', 'median_umi_counts_per_cell', 'number_of_reads' ]
    def shares = [ 'valid_barcodes', 'sequencing_saturation', 'mapped_to_genome', 'confidently_mapped_to_transcriptome', 'confidently_mapped_reads_in_cells' ]
    def rows = figures.collect { capture ->
        def values = (capture.cell_calling ?: [:]) + (capture.alignment ?: [:])
        [ capture.capture_id, capture.chemistry_detected ?: '' ] +
            counts.collect { key -> values[key] == null ? '' : values[key] } +
            shares.collect { key -> values[key] == null ? '' : String.format(Locale.ROOT, '%.2f', values[key].toDouble() * 100) }
    }
    return ([ [ 'capture', 'chemistry_detected' ] + counts + shares.collect { key -> "pct_${key}" } ] + rows).collect { row -> row.join('\t') }.join('\n') + '\n'
}

//
// A row of --input_matrices as the ingestion takes it: [ format, filtered, raw, velocity ], each
// matrix a path or []
//
def matrixSource(row) {
    return [ row.format.toString() ] + [ 'filtered_matrix', 'raw_matrix', 'velocity_matrix' ].collect { column ->
        def value = row.get(column)
        textValue(value) ? (value instanceof Path ? value : file(value.toString())) : []
    }
}

//
// The ambient-RNA step of a capture: [ method, reason ]. method is cellbender, soupx, decontx or
// none, and reason says why there is none:
//
//   disabled                  : --ambient_method none
//   default_skipped_chemistry : auto on 10x Flex, whose probes carry little ambient RNA
//   no_raw_matrix             : the method needs an unfiltered object and the capture has none
//
// auto gives CellBender to 10x 3' and 5' captures (auto and unknown chemistry included) and decontX
// to Parse captures. A method that is asked for by name is applied to every capture it can run on;
// decontX can do without the unfiltered object.
//
def resolveAmbient(ambient_method, chemistry, has_unfiltered) {
    def asked = textValue(ambient_method) ?: 'auto'
    def kind  = textValue(chemistry) ?: 'auto'
    if (!(asked in [ 'auto', 'cellbender', 'soupx', 'decontx', 'none' ])) {
        error("--ambient_method '${idText(asked)}' is not one of auto, cellbender, soupx, decontx, none")
    }
    if (asked == 'none') {
        return [ method: 'none', reason: 'disabled' ]
    }
    if (asked == 'auto' && kind == '10x_flex') {
        return [ method: 'none', reason: 'default_skipped_chemistry' ]
    }
    def method = asked != 'auto' ? asked : (kind in parseChemistries() ? 'decontx' : 'cellbender')
    if (method != 'decontx' && !has_unfiltered) {
        return [ method: 'none', reason: 'no_raw_matrix' ]
    }
    return [ method: method, reason: null ]
}

//
// Join two channels of the outputs of different processes on their whole meta map, every item of
// which must have its counterpart. An item without one stops the run, as join(failOnMismatch: true)
// does, but not when a task has failed already: the channels then end early, and that operator would
// stop the run a second time and with it the tasks of the other captures, which are to finish.
//
def joinCaptures(ch_left, ch_right) {
    return ch_left
        .join(ch_right, remainder: true, failOnDuplicate: true)
        .filter { item -> !item.contains(null) || unmatched(item[0]) }
}

//
// The same where ch_right may lack an item: [] takes its place. An item of ch_right without one in
// ch_left stops the run.
//
def joinOptional(ch_left, ch_right) {
    return ch_left
        .join(ch_right, remainder: true, failOnDuplicate: true)
        .filter { item -> item[1] != null || unmatched(item[0]) }
        .map { item -> item[-1] == null ? item[0..-2] + [ [] ] : item }
}

//
// An item without its counterpart: false once the run is ending on a failed task, an error
// otherwise. The channel of a process whose last task fails ends a moment before the run is marked
// as ending, so the mark is waited for.
//
def unmatched(meta) {
    def ending = (1..100).any { _attempt ->
        def marked = runIsEnding { -> nextflow.Global.session }
        if (!marked) {
            sleep(100)
        }
        marked
    }
    if (!ending) {
        error("'${meta.id}' has no counterpart in a join of two steps' results: ${meta}")
    }
    return false
}

//
// Whether the run is ending on a failed task, by the session that the closure gives. The session is
// internal to Nextflow: if it cannot be read, the answer is no, so that a mismatch is still reported.
//
def runIsEnding(session_of) {
    try {
        def session = session_of.call()
        return session.isCancelled() || session.isAborted()
    } catch (Throwable _error) {
        return false
    }
}

//
// The sample definition of a capture for SC_SAMPLES: one map per sample it holds cells from, its
// keys in one fixed order and the list sorted, so that the task hash is the same on every run
//
def sampleDefinition(capture_meta, samples) {
    return samples.collect { sample -> sample.toString() }.unique().sort().collect { sample ->
        [ sample: sample, capture_id: capture_meta.id.toString(), pool_id: null ]
    }
}

//
// The sample_meta of a capture that is one sample: [ id, chemistry ]. The chemistry is the one in the
// capture's metrics.json (detected by Cell Ranger, the generic form of the declared one for
// STARsolo), else the declared one.
//
def sampleMeta(capture_meta, samples, metrics) {
    def detected = readJson(metrics).chemistry_detected
    return [ id: samples[0].toString(), chemistry: detected && detected != 'unknown' ? detected.toString() : capture_meta.chemistry ]
}

//
// The content of a small JSON file
//
def readJson(path) {
    return new groovy.json.JsonSlurperClassic().parseText(path.text)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: references and site assets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Reference parameters whose value a params.genomes entry may supply
//
def referenceKeys() {
    return [
        'fasta', 'gtf', 'cellranger_index', 'cellranger_vdj_index', 'star_index',
        'splitpipe_index', 'flex_probe_set', 'kraken_db'
    ]
}

//
// The field of a params.genomes entry that supplies a reference parameter. The STARsolo index is
// the field starsolo_index: a site's star_index field is the bulk RNA-seq index, built on a GTF
// without the biotype filter, and is never used here.
//
def genomeField(key) {
    return key == 'star_index' ? 'starsolo_index' : key
}

//
// Resolve the reference keys: an explicitly set (non-null) parameter wins; otherwise the value
// of its field in params.genomes[params.genome]; otherwise null. Pure function of the map it is
// given.
//
def resolveReferences(pipeline_params) {
    def genomes = pipeline_params.genomes instanceof Map ? pipeline_params.genomes : [:]
    def genome  = textValue(pipeline_params.genome)
    def entry   = genome && genomes.get(genome) instanceof Map ? genomes.get(genome) : [:]
    return referenceKeys().collectEntries { key ->
        def value = textValue(pipeline_params.get(key))
        def field = genomeField(key)
        if (value == null && !(entry.get(field) instanceof Map)) {
            value = textValue(entry.get(field))
        }
        [ (key): value ]
    }
}

//
// The reference inputs of the reference preparation: the resolved reference keys and the extra
// records (--extra_fasta, --extra_gtf, --exogenous_features), each a trimmed text or null, and
// skip_gtf_filter (a Boolean)
//
def referenceInputs(pipeline_params) {
    return resolveReferences(pipeline_params) + [ 'extra_fasta', 'extra_gtf', 'exogenous_features' ].collectEntries { key ->
        [ (key): textValue(pipeline_params.get(key)) ]
    } + [ skip_gtf_filter: pipeline_params.skip_gtf_filter ? true : false ]
}

//
// The species of the run: --species if given, else the species of the --genome entry, else
// nothing. There is no default: every run needs the species (gene-name patterns of
// mitochondrial and other genes, cell-cycle lists), and the start-up checks stop a run without one.
//
def resolveSpecies(pipeline_params) {
    def explicit = textValue(pipeline_params.species)
    if (explicit) {
        return explicit
    }
    def genomes = pipeline_params.genomes instanceof Map ? pipeline_params.genomes : [:]
    def genome  = textValue(pipeline_params.genome)
    def entry   = genome && genomes.get(genome) instanceof Map ? genomes.get(genome) : [:]
    return textValue(entry.get('species'))
}

//
// Resolve an annotation asset (celltypist_model, singler_ref, azimuth_ref, popv_ref): the
// parameter of that name if given; else the field of the --sc_atlas entry; else the field of the
// entry <species>_<tissue_type>; else nothing. Returns [ value, source ] with source naming where
// the value came from, or [ null, null ].
//
def resolveAsset(pipeline_params, key) {
    def explicit = textValue(pipeline_params.get(key))
    if (explicit) {
        return [ explicit, "--${key}".toString() ]
    }
    def atlases = pipeline_params.sc_atlases instanceof Map ? pipeline_params.sc_atlases : [:]
    def atlas = textValue(pipeline_params.sc_atlas)
    def from_atlas = atlasEntryValue(atlases, atlas, key)
    if (from_atlas) {
        return [ from_atlas, "--sc_atlas ${atlas}".toString() ]
    }
    def default_entry = "${resolveSpecies(pipeline_params)}_${pipeline_params.tissue_type}".toString()
    def from_default = atlasEntryValue(atlases, default_entry, key)
    if (from_default) {
        return [ from_default, "atlas entry ${default_entry}".toString() ]
    }
    return [ null, null ]
}

//
// The field 'key' of the atlas entry 'name', or null
//
def atlasEntryValue(atlases, name, key) {
    def entry = name ? atlases.get(name) : null
    return entry instanceof Map ? textValue(entry.get(key)) : null
}

//
// The STARsolo whitelist of a chemistry: --starsolo_whitelist if given; else the entry of the
// chemistry in params.starsolo_whitelists; else nothing. Returns [ value, source ].
//
def resolveWhitelist(pipeline_params, chemistry) {
    def explicit = textValue(pipeline_params.starsolo_whitelist)
    if (explicit) {
        return [ explicit, '--starsolo_whitelist' ]
    }
    def whitelists = pipeline_params.starsolo_whitelists instanceof Map ? pipeline_params.starsolo_whitelists : [:]
    def value = textValue(whitelists.get(chemistry.toString()))
    return value ? [ value, "starsolo_whitelists entry ${chemistry}".toString() ] : [ null, null ]
}

//
// The whitelist of every versioned 10x chemistry that has one, as [ chemistry: path as text ]
//
def starsoloWhitelists(pipeline_params) {
    return versioned10xChemistries()
        .collectEntries { chemistry -> [ (chemistry): resolveWhitelist(pipeline_params, chemistry)[0] ] }
        .findAll { _chemistry, value -> value }
}

//
// A whitelist holds one barcode per line. STARsolo reads a file of two columns (a translation
// table) without complaint and takes the barcodes of both columns, so such a file is refused.
// The first 1,000 lines are read, through a gzip stream when the name ends in .gz. Returns the
// problem as text, or null.
//
def whitelistProblem(value) {
    def list = value instanceof Path ? value : file(value.toString())
    def lines = []
    try {
        def raw = java.nio.file.Files.newInputStream(list)
        def stream = list.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        lines = new java.io.BufferedReader(new java.io.InputStreamReader(stream)).withCloseable { reader -> reader.lines().limit(1000).toList() }
    } catch (java.io.IOException _e) {
        return list.name.endsWith('.gz') ? 'cannot be read as a gzipped text file' : 'cannot be read as a text file'
    }
    def number = lines.findIndexOf { line -> line.trim() ==~ /.*[\s,;].*/ }
    if (number >= 0) {
        return "has more than one column (line ${number + 1}): a STARsolo whitelist holds one barcode per line; a translation table is not one".toString()
    }
    return null
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: input tables
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Read a small CSV or TSV table (delimiter from the file extension) into a header list and
// a list of row maps. Values are kept as strings: design variables are factors, never numbers.
//
def readTable(path) {
    def table_file = file(path.toString(), checkIfExists: true)
    def delimiter = table_file.name.toLowerCase().endsWith('.tsv') ? '\t' : ','
    def lines = table_file.readLines().findAll { line -> line.trim() }
    if (!lines) {
        error("Table '${pathText(path)}' is empty")
    }
    def header = splitTableLine(lines[0], delimiter)
    def rows = lines.drop(1).collect { line ->
        def fields = splitTableLine(line, delimiter)
        def row = [:]
        header.eachWithIndex { column, idx -> row[column] = idx < fields.size() ? fields[idx] : '' }
        row
    }
    return [ header: header, rows: rows ]
}

def splitTableLine(line, delimiter) {
    return line
        .split(java.util.regex.Pattern.quote(delimiter), -1)
        .collect { field -> field.trim().replaceAll(/^"(.*)"$/, '$1') }
}

//
// A samplesheet read and validated by nf-schema against assets/<schema_name>, as row maps keyed
// by the schema's columns (in its order), with the 1-based row number under 'row'
//
def readSchemaTable(path, schema_name) {
    def schema_path = "${projectDir}/assets/${schema_name}"
    def schema = new groovy.json.JsonSlurper().parseText(file(schema_path).text)
    def columns = schema.items.properties.keySet() as List
    def rows = samplesheetToList(path.toString(), schema_path)
    return rows.withIndex().collect { values, idx ->
        def row = [ row: idx + 1 ]
        def list = values instanceof List ? values : [ values ]
        columns.eachWithIndex { column, i -> row[column] = i < list.size() ? list[i] : null }
        row
    }
}

//
// Every input table of the run: the rows of --input, --input_matrices, --sample_map, --contrasts
// and --subsets as maps, --metadata as header and rows (it has free covariate columns)
//
def readInputTables(pipeline_params) {
    def tables = [:]
    tables.input          = textValue(pipeline_params.input)          ? readSchemaTable(pipeline_params.input, 'schema_input.json')         : null
    tables.input_matrices = textValue(pipeline_params.input_matrices) ? readSchemaTable(pipeline_params.input_matrices, 'schema_matrices.json') : null
    tables.sample_map     = textValue(pipeline_params.sample_map)     ? readSchemaTable(pipeline_params.sample_map, 'schema_sample_map.json') : null
    tables.contrasts      = textValue(pipeline_params.contrasts)      ? readSchemaTable(pipeline_params.contrasts, 'schema_contrasts.json')   : null
    tables.subsets        = textValue(pipeline_params.subsets)        ? readSchemaTable(pipeline_params.subsets, 'schema_subsets.json')       : null
    if (textValue(pipeline_params.metadata)) {
        readSchemaTable(pipeline_params.metadata, 'schema_metadata.json')
        tables.metadata = readTable(pipeline_params.metadata)
    } else {
        tables.metadata = null
    }
    return tables
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: the run summary (pipeline_info/magic_summary.json)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The figures of the run summary for an assay type: assets/qc_metrics.yml with the pass and warn values
// of that preset, and over them those of the --qc_thresholds_json file, { "<key>": { "pass": <number>,
// "warn": <number> } } with either of the two. 'overrides' is the file's text, or null. Returns
//   [ sample_metrics: [ map, ... ], cohort_metrics: [ map, ... ], problems: [ text, ... ] ]
// where 'thresholds' of a cohort metric is [ pass: number, warn: number ] or null.
//
def qcMetrics(assay_type, overrides) {
    def definitions = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/assets/qc_metrics.yml").text)
    def problems    = []
    def given       = [:]
    if (overrides != null) {
        try {
            given = new groovy.json.JsonSlurperClassic().parseText(overrides)
        } catch (Exception _error) {
            given = null
        }
        if (!(given instanceof Map) || given.any { _key, values -> !(values instanceof Map) }) {
            problems << 'the file is not a JSON object of the form { "<metric>": { "pass": <number>, "warn": <number> } }'
            given = [:]
        }
    }
    def known = definitions.cohort_metrics.collect { metric -> metric.key }
    (given.keySet() - known).each { key ->
        problems << "'${idText(key)}' is not a metric with thresholds; these are ${known.join(', ')}"
    }
    def cohort = definitions.cohort_metrics.collect { metric ->
        def values = given.get(metric.key) ?: [:]
        (values.keySet() - [ 'pass', 'warn' ]).each { name ->
            problems << "${metric.key} has '${idText(name)}'; a metric takes pass and warn"
        }
        def wrong = [ 'pass', 'warn' ].findAll { name -> values.containsKey(name) && !(values[name] instanceof Number && Double.isFinite(values[name].toDouble())) }
        wrong.each { name -> problems << "${metric.key}: ${name} is not a number" }
        def limits = (metric.thresholds?.get(assay_type) ?: [:]) + (wrong ? [:] : values.subMap([ 'pass', 'warn' ].findAll { name -> values.containsKey(name) }))
        if (limits.size() == 1) {
            problems << "${metric.key} has no preset, so it needs both pass and warn"
        } else if (limits && (metric.direction == 'max' ? limits.warn < limits.pass : limits.warn > limits.pass)) {
            problems << "${metric.key}: warn (${limits.warn}) is ${metric.direction == 'max' ? 'below' : 'above'} pass (${limits.pass}), but ${metric.direction == 'max' ? 'lower' : 'higher'} is better"
        }
        metric + [ thresholds: limits ? [ pass: limits.pass, warn: limits.warn ] : null ]
    }
    return [ sample_metrics: definitions.sample_metrics, cohort_metrics: cohort, problems: problems ]
}

//
// The same for the parameters of the run. A file that does not exist is a problem of its own in the start-up
// checks and is left out here.
//
def resolvedQcMetrics(pipeline_params) {
    def path = textValue(pipeline_params.qc_thresholds_json)
    return qcMetrics(textValue(pipeline_params.assay_type) ?: 'scrna', path && pathExists(path) ? file(path).text : null)
}

//
// What SUMMARY_JSON needs to know beside the files: the entry mode and assay type of the run, the
// definitions of its figures, the reports it was meant to write, why a module has no result folder, and
// from the conventions file which warning codes are warnings and which are notes, and the words for a reason.
// 'run' is a map: entry_mode (fastq, matrices or h5ad), assay_type, metrics (qcMetrics()), skip_kraken and
// skip_report (Booleans)
//
def summarySettings(run, conventions) {
    def words   = new org.yaml.snakeyaml.Yaml().load(conventions.text).text
    def classed = [ 'warning', 'note' ].collectEntries { type ->
        [ (type): words.qc_warnings.values().findAll { box -> box.type == type }.collectMany { box -> box.codes } ]
    }
    def later = [ 'integration', 'annotation', 'composition', 'programs_tfs', 'communication', 'trajectory_velocity', 'cnv', 'vdj', 'pseudobulk', 'subsets' ]
    return [
        entry_mode: run.entry_mode,
        assay_type: run.assay_type,
        sample_metrics: run.metrics.sample_metrics,
        cohort_metrics: run.metrics.cohort_metrics,
        reports_expected: [ 'multiqc/multiqc_report.html' ] +
            (run.entry_mode != 'h5ad' && !run.skip_report ? [ 'secondary/report/index.html' ] : []) +
            (run.entry_mode == 'fastq' && !run.skip_kraken ? [ 'krona/kraken2_krona.html' ] : []),
        not_run: later.collectEntries { key -> [ (key): 'not available in this version' ] } +
            (run.entry_mode == 'h5ad' ? [ qc_doublets: 'a run from an .h5ad file has no quality control step' ] : [:]),
        // A dropped sample has a flag of its own
        warning_codes: classed.warning - 'sample_dropped',
        note_codes: classed.note + 'sample_dropped',
        reasons: words.status_reason,
        module_reasons: words.module_note,
    ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS: start-up checks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// A design column must exist in the metadata and hold only values matching ^[A-Za-z0-9_.-]+$
//
def designColumnProblems(meta_table, column, source) {
    if (!(column in meta_table.header)) {
        return [ "'${idText(column)}' (${source}) is not a column of --metadata" ]
    }
    return meta_table.rows
        .findAll { row -> !(row[column] ==~ /^[A-Za-z0-9_.-]+$/) }
        .collect { row -> "Metadata column '${idText(column)}' is used in a design (${source}), but sample '${idText(row.sample)}' has the value '${idText(row[column])}', which does not match ^[A-Za-z0-9_.-]+\$" }
}

//
// The MTX trios of a folder: the file-name prefixes before matrix.mtx, barcodes.tsv and
// features.tsv (or genes.tsv), each gzipped or not, mapped to the files of each part
//
def mtxTrios(folder) {
    def parts = [
        matrix  : ~/^(.*)matrix\.mtx(\.gz)?$/,
        barcodes: ~/^(.*)barcodes\.tsv(\.gz)?$/,
        features: ~/^(.*)(features|genes)\.tsv(\.gz)?$/,
    ]
    def found = [:]
    file(folder.toString()).listFiles().findAll { f -> !f.isDirectory() }.collect { f -> f.name }.sort().each { name ->
        parts.each { part, pattern ->
            def m = name =~ pattern
            if (m.matches()) {
                def prefix = m.group(1)
                if (!found.containsKey(prefix)) {
                    found[prefix] = [ matrix: [], barcodes: [], features: [] ]
                }
                found[prefix][part] << name
            }
        }
    }
    return found.findAll { _prefix, files -> files.values().every { names -> names } }
}

//
// A 10x MTX folder holds exactly one trio (one prefix, one file per part); returns the problem
// as text, or null. A value that is not a local folder (a URL, a file such as a feature table)
// is left alone.
//
def mtxFolderProblem(value) {
    def text = textValue(value)
    if (!text || isUrl(text) || !file(text).isDirectory()) {
        return null
    }
    def trios = mtxTrios(text)
    if (trios.size() == 0) {
        return "holds no MTX trio (matrix.mtx, barcodes.tsv and features.tsv or genes.tsv, gzipped or not, sharing one file-name prefix)"
    }
    if (trios.size() > 1) {
        return "holds ${trios.size()} MTX trios (prefixes ${trios.keySet().collect { prefix -> prefix ? "'${idText(prefix)}'" : 'none' }.join(', ')}); an MTX folder holds exactly one"
    }
    def doubled = trios.values().toList()[0].findAll { _part, names -> names.size() > 1 }
    if (doubled) {
        return "holds more than one file for one part of its trio (${doubled.values().flatten().collect { n -> idText(n) }.join(', ')}); an MTX folder holds exactly one trio"
    }
    return null
}

//
// The rows of a library, for messages: '1, 2'
//
def libraryRows(lib) {
    return lib.lanes.collect { lane -> lane.row }.join(', ')
}

//
// A library, for messages: sample, modality and capture
//
def libraryText(lib) {
    return "sample '${idText(lib.sample)}', modality ${lib.modality}" + (lib.capture ? ", capture '${idText(lib.capture)}'" : '')
}

//
// Every start-up check that nf-schema cannot express, on plain values, before any task is
// submitted. 'tables' is what readInputTables() returns. Returns
//   [ errors: [ text, ... ], warnings: [ text, ... ], captures, matrices, h5ad ]
// where captures, matrices and h5ad are the items of the three entry channels. Pure apart from
// the existence checks of local paths and the first lines of local STARsolo whitelists.
//
def startupProblems(pipeline_params, tables) {
    def errors   = []
    def warnings = []
    def input_rows   = tables.input ?: []
    def matrix_rows  = tables.input_matrices ?: []
    def map_rows     = tables.sample_map ?: []
    def fastq_mode   = textValue(pipeline_params.input) ? true : false
    def matrix_mode  = textValue(pipeline_params.input_matrices) ? true : false
    def h5ad_mode    = textValue(pipeline_params.input_h5ad) ? true : false

    // ---- Entry mode: exactly one of the three inputs; the .h5ad sidecars need --input_h5ad
    def entries = [ 'input', 'input_matrices', 'input_h5ad' ].findAll { key -> textValue(pipeline_params.get(key)) }
    if (entries.size() != 1) {
        errors << "Give exactly one of --input, --input_matrices and --input_h5ad (given: ${entries ? entries.collect { key -> "--${key}" }.join(', ') : 'none'})"
    }
    [ 'input_vdj_h5mu', 'input_prot_h5ad' ].each { key ->
        if (textValue(pipeline_params.get(key)) && !h5ad_mode) {
            errors << "--${key} belongs to an .h5ad run: it is used only with --input_h5ad"
        }
    }

    // ---- IDs of the run
    def analysis_id = textValue(pipeline_params.analysis_id) ?: ''
    if (analysis_id.length() > 40) {
        errors << "--analysis_id '${idText(analysis_id)}' is ${analysis_id.length()} characters; at most 40 are allowed (cell-type and subset IDs are appended to it)"
    }
    if (analysis_id.contains('__')) {
        errors << "--analysis_id '${idText(analysis_id)}' contains '__', which joins IDs and is not allowed inside one"
    }

    // ---- The sample map's pools
    def pool_types_and_problems = samplemapPoolTypes(map_rows)
    def pool_types = pool_types_and_problems[0]
    errors.addAll(pool_types_and_problems[1])

    // ---- Normalisation of --input (rules 1 to 5)
    def normalised = normaliseInputRows(input_rows, pipeline_params, pool_types)
    errors.addAll(normalised.problems)
    def normalisation_clean = normalised.problems.isEmpty()
    def captures = normalised.captures
    def matrices = normaliseMatrixRows(matrix_rows, pool_types)

    // ---- Reserved delimiter '__' inside IDs (the schemas check it too)
    input_rows.each { row ->
        if ((textValue(row.sample) ?: '').contains('__')) {
            errors << "--input row ${row.row}: sample '${idText(row.sample)}' contains '__', which joins IDs and is not allowed inside one"
        }
        if ((textValue(row.capture) ?: '').contains('__')) {
            errors << "--input row ${row.row}: capture '${idText(row.capture)}' contains '__', which joins IDs and is not allowed inside one"
        }
    }
    matrix_rows.each { row ->
        if ((textValue(row.sample) ?: '').contains('__')) {
            errors << "--input_matrices row ${row.row}: sample '${idText(row.sample)}' contains '__', which joins IDs and is not allowed inside one"
        }
    }
    map_rows.each { row ->
        [ 'pool_id', 'sample' ].each { column ->
            if ((textValue(row.get(column)) ?: '').contains('__')) {
                errors << "--sample_map row ${row.row}: ${column} '${idText(row.get(column))}' contains '__', which joins IDs and is not allowed inside one"
            }
        }
    }

    // ---- FASTQ entry: libraries, chemistries, aligners, whitelists, feature references
    def all_libraries = captures.collectMany { item -> item[1].collect { lib -> [ item[0], lib ] } }

    // Feature reference: a cell only on csp and hto rows; --feature_ref only with such rows
    input_rows.each { row ->
        def modality = resolveModality(row.sample, row.modality, row.chemistry, pipeline_params.aligner)
        if (textValue(row.feature_ref) && !(modality in [ 'csp', 'hto' ])) {
            errors << "--input row ${row.row}: a feature_ref cell is allowed only on csp and hto rows; this row is ${modality}"
        }
    }
    if (fastq_mode && textValue(pipeline_params.feature_ref) && !all_libraries.any { item -> item[1].modality in [ 'csp', 'hto' ] }) {
        errors << "--feature_ref is given, but --input has no csp or hto library to use it"
    }

    // No FASTQ path twice: within a row, and across all rows of each column and of both columns
    def seen = [:]
    input_rows.each { row ->
        def key_1 = row.fastq_1 != null ? pathKey(row.fastq_1) : null
        def key_2 = row.fastq_2 != null ? pathKey(row.fastq_2) : null
        if (key_1 != null && key_1 == key_2) {
            errors << "--input row ${row.row}: fastq_1 and fastq_2 are the same file '${pathText(row.fastq_1)}'"
        }
        [ [ 'fastq_1', key_1, row.fastq_1 ], [ 'fastq_2', key_2, row.fastq_2 ] ].each { column, key, value ->
            if (key == null) {
                return
            }
            def earlier = seen.get(key)
            if (earlier && !(earlier.row == row.row && earlier.column != column)) {
                errors << "--input: '${pathText(value)}' is ${earlier.column} of row ${earlier.row} and ${column} of row ${row.row}; no FASTQ file may appear twice"
            }
            if (!earlier) {
                seen[key] = [ row: row.row, column: column ]
            }
        }
    }

    // Parse: a parse chemistry on parse_wt rows, a parse_wt row with a parse chemistry, and a kit
    all_libraries.each { item ->
        def lib = item[1]
        if (lib.modality == 'parse_wt' && !(lib.chemistry in parseChemistries())) {
            errors << "--input rows ${libraryRows(lib)} (${libraryText(lib)}): Parse libraries need the chemistry parse_v1, parse_v2, parse_v3 or parse_v4, not ${idText(lib.chemistry)}"
        }
        if (lib.chemistry in parseChemistries() && lib.modality != 'parse_wt') {
            errors << "--input rows ${libraryRows(lib)} (${libraryText(lib)}): chemistry ${lib.chemistry} is a Parse chemistry, used only with modality parse_wt"
        }
    }
    if (all_libraries.any { item -> item[1].modality == 'parse_wt' || item[1].chemistry in parseChemistries() } && !textValue(pipeline_params.parse_kit)) {
        errors << "--parse_kit is required for a run from Parse FASTQ files (for example --parse_kit WT_mini)"
    }

    // V(D)J beside an explicit 3' gene-expression chemistry of the same sample
    all_libraries.groupBy { item -> item[1].sample }.each { sample, items ->
        def has_vdj = items.any { item -> item[1].modality in [ 'vdj_t', 'vdj_b' ] }
        def three_prime = items.findAll { item -> item[1].modality == 'gex' && item[1].chemistry in threePrimeChemistries() }
        if (has_vdj && three_prime) {
            errors << "--input: sample '${idText(sample)}' has a V(D)J library beside a gene-expression library with the 3' chemistry ${three_prime[0][1].chemistry}; Cell Ranger runs V(D)J only with 5' or Flex chemistry (auto is left to detection)"
        }
    }

    // Aligner and chemistry
    all_libraries.each { item ->
        def meta = item[0]
        def lib = item[1]
        def where = "--input rows ${libraryRows(lib)} (${libraryText(lib)})"
        if (meta.aligner == 'starsolo') {
            if (lib.modality != 'gex') {
                errors << "${where}: --aligner starsolo takes gene-expression libraries only, not ${lib.modality}; use --aligner cellranger (or splitpipe for Parse)"
            } else if (!(lib.chemistry in versioned10xChemistries())) {
                errors << "${where}: --aligner starsolo needs a versioned 10x chemistry (${versioned10xChemistries().join(', ')}), not ${idText(lib.chemistry)}; it takes the whitelist and UMI length from it"
            }
        }
        if (meta.aligner == 'cellranger' && lib.chemistry in parseChemistries()) {
            errors << "${where}: --aligner cellranger does not take Parse libraries; use --aligner splitpipe or auto"
        }
        if (meta.aligner == 'splitpipe' && !(lib.chemistry in parseChemistries())) {
            errors << "${where}: --aligner splitpipe takes Parse libraries only, not chemistry ${idText(lib.chemistry)}; use --aligner cellranger or auto"
        }
        if (meta.aligner == 'cellranger' && lib.modality in [ 'csp', 'hto' ] && !lib.feature_ref) {
            errors << "${where}: a ${lib.modality} library needs a feature reference: fill its feature_ref cell or give --feature_ref"
        }
    }

    // STARsolo whitelists: --starsolo_whitelist is one file, so all rows share one chemistry
    def versioned = input_rows.collect { row -> resolveChemistry(row.chemistry, false) }.findAll { c -> c in versioned10xChemistries() }.unique()
    if (textValue(pipeline_params.starsolo_whitelist) && versioned.size() > 1) {
        errors << "--starsolo_whitelist is one file for one chemistry, but --input holds the versioned 10x chemistries ${versioned.join(', ')}; leave it out and use the site's whitelists by chemistry (params.starsolo_whitelists)"
    }
    def used_whitelists = [:]
    all_libraries.findAll { item -> item[0].aligner == 'starsolo' && item[1].modality == 'gex' && item[1].chemistry in versioned10xChemistries() }.each { item ->
        def lib = item[1]
        def whitelist = resolveWhitelist(pipeline_params, lib.chemistry)
        if (!whitelist[0]) {
            errors << "--input rows ${libraryRows(lib)} (${libraryText(lib)}): no STARsolo barcode whitelist resolves for chemistry ${lib.chemistry}: give --starsolo_whitelist, or set the entry '${lib.chemistry}' of params.starsolo_whitelists in the site configuration"
        } else {
            used_whitelists[whitelist[0]] = whitelist[1]
        }
    }
    used_whitelists.findAll { value, _source -> !isUrl(value) && pathExists(value) }.each { value, source ->
        def problem = whitelistProblem(value)
        if (problem) {
            errors << "${source} '${pathText(value)}' ${problem}"
        }
    }

    // STARsolo's task links all files of a library into one folder, under their own names
    all_libraries.findAll { item -> item[0].aligner == 'starsolo' && item[1].modality == 'gex' }.each { item ->
        def lib = item[1]
        def repeated = lib.lanes
            .collectMany { lane -> [ lane.fastq_1, lane.fastq_2 ] }
            .findAll { fastq -> fastq != null }
            .collect { fastq -> fastq.toString().tokenize('/')[-1] }
            .countBy { name -> name }
            .findAll { _name, count -> count > 1 }
        if (repeated) {
            errors << "--input rows ${libraryRows(lib)} (${libraryText(lib)}): --aligner starsolo needs a different file name for every FASTQ file of a library, but ${repeated.keySet().collect { name -> "'${pathText(name)}'" }.join(', ')} is the name of more than one; rename the files, or give links with different names"
        }
    }

    // Captures this version cannot analyse: they stop the run instead of being half analysed
    unsupportedCaptures(captures).each { capture_id, reason ->
        errors << "--input: capture '${idText(capture_id)}': ${reason}"
    }

    // ---- A sample keeps at least one cell; the schema says so too, and can be switched off
    if (pipeline_params.min_cells_per_sample != null && pipeline_params.min_cells_per_sample.toString().toInteger() < 1) {
        errors << "--min_cells_per_sample ${pipeline_params.min_cells_per_sample} is below 1: a sample without cells cannot go on"
    }

    // ---- Ambient RNA: the denoised counts are those of the aligner's cells, to which the doublet
    // calls and the cell QC are keyed
    if (pipeline_params.cellbender_use_called_cells == false) {
        errors << "--cellbender_use_called_cells false is not supported yet: the denoised counts would hold other cells than the aligner called, and the doublet calls and the cell QC are made on the aligner's cells"
    }

    // ---- Species: --species, else the --genome entry; no default
    def species = resolveSpecies(pipeline_params)
    if (!species) {
        errors << "The species of the run is not known: set --species (human, mouse or other), or --genome with an entry that defines species"
    } else if (!(species in [ 'human', 'mouse', 'other' ])) {
        errors << "--genome ${idText(pipeline_params.genome)}: species '${idText(species)}' is not one of human, mouse, other"
    }

    // ---- References
    def refs = resolveReferences(pipeline_params)
    def genomes = pipeline_params.genomes instanceof Map ? pipeline_params.genomes : [:]
    def genome = textValue(pipeline_params.genome)
    if (genome && !genomes.containsKey(genome)) {
        errors << "--genome '${idText(genome)}' is not defined in params.genomes. Load the genome definitions of the site configuration (-c <site config>) or choose a defined key."
    }
    def used_refs = [:]
    if (fastq_mode) {
        def aligners = captures.collect { item -> item[0].aligner }.unique()
        def builds = refs.fasta && refs.gtf
        def index_keys = [ cellranger: 'cellranger_index', starsolo: 'star_index', splitpipe: 'splitpipe_index' ]
        def names = [ cellranger: 'Cell Ranger', starsolo: 'STARsolo', splitpipe: 'split-pipe' ]
        aligners.findAll { a -> index_keys.containsKey(a) }.each { aligner ->
            def key = index_keys[aligner]
            if (refs.get(key)) {
                used_refs[key] = refs.get(key)
                // A given STAR index needs the GTF: the gene table and the check of the index
                // against the biotype filter are made from it
                if (aligner == 'starsolo') {
                    if (refs.gtf) {
                        used_refs.gtf = refs.gtf
                    } else {
                        def index_source = textValue(pipeline_params.star_index) ? "--star_index" : "--genome ${idText(genome)}: starsolo_index"
                        errors << "${index_source} '${pathText(refs.star_index)}' is given for STARsolo, so a GTF is needed: set --gtf (genome field gtf); the gene table and the check of the index against the biotype filter are made from it"
                    }
                }
            } else if (!builds) {
                errors << "${names[aligner]} needs a reference: set --${key} (genome field ${genomeField(key)}), or --fasta and --gtf (genome fields fasta and gtf) so that one is built"
            }
        }
        if (builds) {
            used_refs.fasta = refs.fasta
            used_refs.gtf = refs.gtf
        }
        // Extra FASTA records are added to the genome, so every index is built from it
        if (textValue(pipeline_params.extra_fasta) && !builds) {
            errors << "--extra_fasta adds records to the genome, from which the aligner index is then built: set --fasta and --gtf (genome fields fasta and gtf)"
        }
        if (textValue(pipeline_params.extra_gtf) && !textValue(pipeline_params.extra_fasta)) {
            errors << "--extra_gtf holds the GTF records of the --extra_fasta records: set --extra_fasta as well"
        }
        def on_cellranger = all_libraries.findAll { item -> item[0].aligner == 'cellranger' }
        if (on_cellranger.any { item -> item[1].chemistry == '10x_flex' }) {
            if (refs.flex_probe_set) {
                used_refs.flex_probe_set = refs.flex_probe_set
            } else {
                errors << "10x_flex libraries on Cell Ranger need a probe set: set --flex_probe_set (genome field flex_probe_set)"
            }
        }
        if (on_cellranger.any { item -> item[1].modality in [ 'vdj_t', 'vdj_b' ] }) {
            if (refs.cellranger_vdj_index) {
                used_refs.cellranger_vdj_index = refs.cellranger_vdj_index
            } else if (!builds) {
                errors << "vdj_t and vdj_b libraries on Cell Ranger need a V(D)J reference: set --cellranger_vdj_index (genome field cellranger_vdj_index), or --fasta and --gtf (genome fields fasta and gtf) so that one is built"
            }
        }
        // The contaminant screen is never skipped silently
        if (!pipeline_params.skip_kraken) {
            if (!refs.kraken_db) {
                errors << "--kraken_db (genome field kraken_db) is required for a run from FASTQ files unless --skip_kraken is set"
            } else {
                used_refs.kraken_db = refs.kraken_db
            }
        }
    } else if (refs.gtf) {
        used_refs.gtf = refs.gtf
    }
    if ((matrix_mode || h5ad_mode) && pipeline_params.run_cnv && !refs.gtf) {
        warnings << "--run_cnv true without --gtf: copy-number inference needs the genomic position of each gene. It is taken from the input's gene annotation (var) if present there; that is checked when the step runs, which stops if neither source has it."
    }

    // ---- Matrix entry: MTX folders, hashed deliveries and Parse well maps
    matrix_rows.findAll { row -> textValue(row.format) == '10x_mtx' }.each { row ->
        [ 'filtered_matrix', 'raw_matrix', 'adt_matrix', 'hto_matrix' ].each { column ->
            def problem = mtxFolderProblem(row.get(column))
            if (problem) {
                errors << "--input_matrices row ${row.row}: ${column} '${pathText(row.get(column))}' ${problem}"
            }
        }
    }
    matrix_rows.each { row ->
        def pool = textValue(row.sample)
        def hto_map = map_rows.any { m -> textValue(m.pool_id) == pool && textValue(m.demux_type) == 'hto' }
        def hto_matrix = textValue(row.hto_matrix) ? true : false
        if (hto_map || hto_matrix) {
            if (!hto_map) {
                errors << "--input_matrices row ${row.row}: the delivery '${idText(pool)}' is hashed (its hto_matrix is filled), but --sample_map has no hto rows for pool '${idText(pool)}'"
            }
            if (!textValue(row.assignments)) {
                errors << "--input_matrices row ${row.row}: the delivery '${idText(pool)}' is hashed (" + (hto_map ? "--sample_map has hto rows for it" : "its hto_matrix is filled") + "), but its assignments cell is empty: give Cell Ranger's assignment_confidence_table.csv"
            }
        }
    }
    // Deliveries this version cannot take: they stop the run instead of being half analysed
    matrix_rows.each { row ->
        def where = "--input_matrices row ${row.row}"
        def delivery = textValue(row.sample)
        def pool_type = pool_types.get(delivery)
        def hashed = pool_type == 'hto' || textValue(row.hto_matrix)
        if (hashed) {
            errors << "${where}: the delivery '${idText(delivery)}' is hashed, and splitting a hashed pool into its samples is not supported in this version"
        }
        if (!hashed && textValue(row.assignments)) {
            errors << "${where}: assignments is filled, and splitting a hashed pool into its samples is not supported in this version"
        }
        if (!hashed && pool_type && pool_type != 'parse_well') {
            errors << "${where}: the delivery '${idText(delivery)}' is a pool of --sample_map (${idText(pool_type)}), and splitting a pool into its samples is not supported in this version"
        }
        if (textValue(row.adt_matrix)) {
            errors << "${where}: adt_matrix is filled, and surface-protein matrices are not supported in this version; empty the cell to analyze the gene expression alone"
        }
        if (textValue(row.format) == 'parse_dge') {
            errors << "${where}: format parse_dge (a Parse DGE_filtered folder) is not supported in this version"
        }
        if (textValue(row.vdj_dir)) {
            errors << "${where}: vdj_dir is filled, and V(D)J results are not supported in this version; empty the cell to analyze the gene expression alone"
        }
        // auto needs to know what the matrix comes from; a 10x .h5 or MTX folder says so itself
        if (textValue(row.raw_matrix) && textValue(row.format) in [ 'h5ad', 'counts_tsv' ] && (textValue(row.chemistry) ?: 'unknown') == 'unknown' && (textValue(pipeline_params.ambient_method) ?: 'auto') == 'auto') {
            errors << "${where}: --ambient_method auto cannot choose a method for a ${row.format} delivery with a raw_matrix and an unknown chemistry: fill the chemistry cell, or name the method (--ambient_method cellbender, soupx, decontx or none)"
        }
    }
    if (matrix_mode && map_rows.any { m -> textValue(m.demux_type) == 'parse_well' }) {
        errors << "--sample_map has parse_well rows, which --input_matrices does not take: a parse_dge row is one biological sample (its DGE_filtered folder)"
    }

    // ---- Sample map: known pools, unique (pool_id, barcode_id) pairs
    def canonical_samples = (captures.collectMany { item -> item[1].collect { lib -> lib.sample } } + matrices.collect { item -> item[0].id }).unique()
    if (normalisation_clean && map_rows) {
        map_rows.collect { row -> textValue(row.pool_id) }.unique().findAll { pool -> !(pool in canonical_samples) }.each { pool ->
            errors << "--sample_map: pool '${idText(pool)}' is not a sample of " + (matrix_mode ? '--input_matrices' : '--input') + " (after the modality ending is removed)"
        }
    }
    map_rows.groupBy { row -> [ textValue(row.pool_id), textValue(row.barcode_id) ] }.findAll { _key, rows -> rows.size() > 1 }.each { key, rows ->
        errors << "--sample_map rows ${rows.collect { row -> row.row }.join(', ')}: the pair of pool_id '${idText(key[0])}' and barcode_id '${barcodeText(key[1])}' appears more than once; each pair is unique"
    }

    // ---- Metadata, contrasts, subsets
    if (textValue(pipeline_params.contrasts) && !textValue(pipeline_params.metadata)) {
        errors << "--contrasts requires --metadata"
    }
    def meta_table = tables.metadata
    if (meta_table && normalisation_clean && !h5ad_mode) {
        def expected = canonical_samples.collectMany { sample ->
            def pooled = map_rows.findAll { row -> textValue(row.pool_id) == sample }
            pooled ? pooled.collect { row -> textValue(row.sample) } : [ sample ]
        }.unique()
        def named = meta_table.rows.collect { row -> textValue(row.sample) }
        def missing = expected.findAll { sample -> !(sample in named) }
        if (missing) {
            errors << "Samples of the run missing from --metadata: ${missing.collect { s -> idText(s) }.join(', ')}" + (map_rows ? " (with --sample_map, --metadata names the samples of the map)" : '')
        }
        def extra = named.findAll { sample -> !(sample in expected) }
        if (extra) {
            errors << "Samples in --metadata that the run does not have: ${extra.collect { s -> idText(s) }.join(', ')}" + (map_rows ? " (with --sample_map, --metadata names the samples of the map, not the pools)" : " (--metadata names the samples after the modality ending is removed)")
        }
    }
    if (meta_table) {
        if (textValue(pipeline_params.batch_col)) {
            errors.addAll(designColumnProblems(meta_table, pipeline_params.batch_col, '--batch_col'))
        }
        (tables.contrasts ?: []).each { row ->
            def source = "contrast '${idText(row.contrast_id)}'"
            def variable_problems = designColumnProblems(meta_table, row.variable, "variable of ${source}")
            errors.addAll(variable_problems)
            if (textValue(row.formula)) {
                row.formula.toString()
                    .replaceAll(/[~+*:]/, ' ')
                    .trim()
                    .split(/\s+/)
                    .findAll { word -> word }
                    .each { word -> errors.addAll(designColumnProblems(meta_table, word, "formula of ${source}")) }
            }
            if (!textValue(row.comparison) && !variable_problems) {
                def levels = meta_table.rows.collect { meta_row -> meta_row[row.variable] }.unique()
                [ row.reference, row.target ].each { level ->
                    if (!(level in levels)) {
                        errors << "'${idText(level)}' (${source}) is not a level of metadata column '${idText(row.variable)}'"
                    }
                }
            }
        }
    }
    (tables.subsets ?: []).each { row ->
        def subset = textValue(row.subset_id) ?: ''
        if (subset.contains('__')) {
            errors << "--subsets row ${row.row}: subset_id '${idText(subset)}' contains '__', which joins IDs and is not allowed inside one"
        }
        def joined = "${analysis_id}__${subset}".toString()
        if (joined.length() > 64) {
            errors << "--subsets row ${row.row}: '${idText(joined)}' (<analysis_id>__<subset_id>) is ${joined.length()} characters; at most 64 are allowed"
        }
    }

    // ---- Annotation assets of the site configuration
    def atlases = pipeline_params.sc_atlases instanceof Map ? pipeline_params.sc_atlases : [:]
    def atlas = textValue(pipeline_params.sc_atlas)
    if (atlas && !atlases.containsKey(atlas)) {
        errors << "--sc_atlas '${idText(atlas)}' is not defined in params.sc_atlases. Load the atlas definitions of the site configuration (-c <site config>) or choose a defined key."
    }
    def used_assets = [:]
    [ 'celltypist_model', 'singler_ref', 'azimuth_ref', 'popv_ref' ].each { key ->
        def asset = resolveAsset(pipeline_params, key)
        if (asset[0]) {
            splitList(asset[0]).each { value -> used_assets[value] = "${key} (${asset[1]})".toString() }
        }
    }

    // ---- Every local path that the chosen options use exists (one line per missing path)
    def used_paths = [:]
    used_refs.each { key, value ->
        used_paths[value] = textValue(pipeline_params.get(key)) ? "--${key}".toString() : "--genome ${genome}: ${genomeField(key)}".toString()
    }
    used_whitelists.each { value, source -> used_paths[value] = source }
    used_assets.each { value, source -> used_paths[value] = source }
    [ 'extra_fasta', 'extra_gtf', 'custom_probes_csv', 'exogenous_features', 'module_gmt', 'pathway_gmt', 'qc_thresholds_json', 'input_h5ad', 'input_vdj_h5mu', 'input_prot_h5ad', 'popv_ontology' ].each { key ->
        def value = textValue(pipeline_params.get(key))
        if (value) {
            used_paths[value] = "--${key}".toString()
        }
    }
    if (fastq_mode && textValue(pipeline_params.feature_ref)) {
        used_paths[textValue(pipeline_params.feature_ref)] = '--feature_ref'
    }
    used_paths.findAll { value, _source -> !pathExists(value) }.each { value, source ->
        errors << "${source} '${pathText(value)}' does not exist"
    }

    // The thresholds of the run summary
    resolvedQcMetrics(pipeline_params).problems.each { problem -> errors << "--qc_thresholds_json: ${problem}" }

    // The Kraken2 database holds Bracken's k-mer distribution for --bracken_read_length
    // (directory form only; an archive is checked after unpacking)
    def kraken_db = used_refs.kraken_db
    if (kraken_db && !isUrl(kraken_db) && !kraken_db.endsWith('.tar.gz') && pathExists(kraken_db)) {
        def distrib = "database${pipeline_params.bracken_read_length}mers.kmer_distrib"
        if (!file(kraken_db).resolve(distrib).exists()) {
            errors << "Kraken2 database '${pathText(kraken_db)}' has no ${distrib}: Bracken cannot run with --bracken_read_length ${pipeline_params.bracken_read_length}. Use a read length the database was built for, or rebuild it."
        }
    }

    // ---- --species other: no species-specific default applies
    if (species == 'other') {
        if (pipeline_params.run_programs) {
            warnings << "--species other: transcription-factor and pathway activities (CollecTRI, PROGENy) have no data for this species and will not run"
        }
        if (pipeline_params.score_hallmark && !textValue(pipeline_params.module_gmt)) {
            warnings << "--species other: the hallmark gene sets are human and mouse only; no module is scored unless --module_gmt is given"
        }
        if (!resolveAsset(pipeline_params, 'celltypist_model')[0] && !resolveAsset(pipeline_params, 'singler_ref')[0]) {
            warnings << "--species other: no CellTypist model or SingleR reference resolves, so cells are not annotated by these tools; give --celltypist_model or --singler_ref, or the cell types are the primary clusters"
        }
    }

    // ---- The items of the .h5ad entry channel
    def h5ad = []
    if (h5ad_mode) {
        def vdj  = textValue(pipeline_params.input_vdj_h5mu)
        def prot = textValue(pipeline_params.input_prot_h5ad)
        h5ad = [ [
            [ id: analysis_id ],
            file(pipeline_params.input_h5ad.toString()),
            vdj ? file(vdj) : [],
            prot ? file(prot) : [],
        ] ]
    }

    return [ errors: errors.unique(), warnings: warnings, captures: captures, matrices: matrices, h5ad: h5ad ]
}

//
// Run the start-up checks: every warning is logged, and every problem is reported in one message
// that stops the run before any task starts. Returns the items of the three entry channels.
//
def validateStartup(pipeline_params, tables) {
    def result = startupProblems(pipeline_params, tables)
    result.warnings.each { text -> log.warn(text) }
    if (result.errors) {
        error("The run cannot start; ${result.errors.size()} problem(s) found:\n" + result.errors.collect { text -> "  - ${text}" }.join('\n'))
    }
    return [ captures: result.captures, matrices: result.matrices, h5ad: result.h5ad ]
}
