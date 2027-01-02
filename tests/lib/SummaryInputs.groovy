import groovy.json.JsonOutput

// Synthetic inputs of SUMMARY_JSON, written as the steps before it write them: QC summaries, a
// qc_doublets bundle with its manifest and the table of the aligner's figures, the table of the dropped
// samples and the contaminant screen; and the settings as the workflow gives them.
class SummaryInputs {

    // A QC summary. 'changes' replaces figures: called, kept, genes, umis, mito, doublets, callers (how many gave
    // calls), status, capture (its ID; that of the sample unless given)
    static Map summary(String sample, Map changes = [:]) {
        def f = [ called: 2000, kept: 1500, pass: 1600, genes: 2500.0, umis: 6000.0, mito: 4.0, doublets: 100, callers: 3, status: 'ok', capture: sample ] + changes
        return [
            sample: sample, status: f.status, status_reason: f.status == 'ok' ? null : 'too_few_cells',
            cells: [ called: f.called, ambient_emptied: 0, qc_pass: f.pass, consensus_doublets: f.doublets, consensus_doublets_passing_qc: 0, kept: f.kept ],
            medians: [ called: [ n_counts: 1, n_genes: 1, pct_counts_mito: f.mito ], kept: [ n_counts: f.umis, n_genes: f.genes, pct_counts_mito: 0.5 ] ],
            captures: [ [
                capture_id: f.capture, pool_id: null, called_cells: f.called,
                ambient: [ method: 'cellbender', skipped: false, skip_reason: null, counts_before: 1000, counts_after: 900, warnings: [] ],
                doublets: [ cells: f.called, callers_that_ran: f.callers, consensus_doublets: f.doublets, warnings: [] ],
            ] ],
            warnings: [],
        ]
    }

    static File write(Object folder, String name, Object content) {
        def file = new File(new File(folder.toString()), name)
        file.parentFile.mkdirs()
        file.text = content instanceof String ? content : JsonOutput.prettyPrint(JsonOutput.toJson(content)) + '\n'
        return file
    }

    static void summaries(Object folder, List<Map> all) {
        all.each { s -> write(folder, "qc/${s.sample}.qc_summary.json", s) }
    }

    // The bundle PRJ042.qc_doublets; 'figures' has lines of capture, figure and value
    static void bundle(Object folder, List<String> warnings, List<List> figures = [], Map changes = [:]) {
        def name = 'PRJ042.qc_doublets'
        write(folder, "${name}/manifest.json", [
            schema_version: '1.2', module: 'qc_doublets', analysis_id: 'PRJ042', status: 'ok', status_reason: null, params: [:],
            artifacts: [ [ id: 'qc_doublets.capture_metrics', type: 'table', format: 'tsv', path: 'tables/PRJ042.capture_metrics.tsv', kind: 'capture_metrics' ] ],
            metrics: [:], warnings: warnings ] + changes)
        write(folder, "${name}/tables/PRJ042.capture_metrics.tsv", ([ [ 'capture_id', 'block', 'figure', 'value' ] ] +
            figures.collect { capture, figure, value -> [ capture, 'alignment', figure, value ] }).collect { row -> row.join('\t') }.join('\n') + '\n')
    }

    static void dropped(Object folder, List<String> samples) {
        write(folder, 'failed_samples.tsv', ([ 'sample\tstage\treason\tcells_called' ] + samples.collect { s -> "${s}\tqc\ttoo_few_cells\t12" }).join('\n') + '\n')
    }

    // The screen's table: library to row
    static void screen(Object folder, Map rows) {
        write(folder, 'kraken_screen_screening_mqc.json', [ id: 'kraken_screening', data: rows ])
    }

    // The settings of the module, from the files of the repository: the presets of an assay type and the
    // codes and words of the conventions file
    static String settings(Object folder, Map changes = [:]) {
        def yaml = { String path -> new org.yaml.snakeyaml.Yaml().load(new File(path).text) }
        def metrics = yaml('assets/qc_metrics.yml')
        def words = yaml('assets/notebooks/magic_conventions.yml').text
        def codes = { String type -> words.qc_warnings.values().findAll { box -> box.type == type }.collectMany { box -> box.codes } }
        def assay = changes.assay_type ?: 'scrna'
        return write(folder, 'settings.json', [
            entry_mode: 'fastq', assay_type: assay, sample_metrics: metrics.sample_metrics,
            cohort_metrics: metrics.cohort_metrics.collect { m -> m + [ thresholds: m.thresholds?.get(assay) ] },
            reports_expected: [ 'multiqc/multiqc_report.html', 'krona/kraken2_krona.html' ], not_run: [ integration: 'not available in this version' ],
            warning_codes: codes('warning') - 'sample_dropped', note_codes: codes('note') + 'sample_dropped',
            reasons: words.status_reason, module_reasons: words.module_note ] + changes).path
    }

    // The inputs as Nextflow code: everything in 'folder' that was written; 'groups' is [ [ names ], [ paths ] ]
    static String code(Object folder, List groups = [ [], [] ]) {
        def here = new File(folder.toString()).canonicalFile
        def one = { String name -> new File(here, name).exists() ? "file('${here}/${name}')" : '[]' }
        def bundles = here.listFiles().findAll { f -> f.directory && f.name != 'qc' }.sort { f -> f.name }
        return """
            input[0] = [
                [ id: 'PRJ042' ],
                files('${here}/qc/*.json').sort { f -> f.name },
                ${bundles.collect { f -> "file('${f}')" }},
                ${one('failed_samples.tsv')},
                ${one('kraken_screen_screening_mqc.json')}
            ]
            input[1] = [ ${groups[0].inspect()}, ${groups[1].collect { path -> "file('${path}')" }} ]
            input[2] = new groovy.json.JsonSlurperClassic().parseText(file('${here}/settings.json').text)
        """
    }
}
