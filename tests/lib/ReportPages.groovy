// Reading the pages of a run's report in tests, and running the scripts that make them again outside
// Nextflow, in the images of the pipeline.
class ReportPages {

    static final String STAGE_IMAGE = 'ghcr.io/magic-analytics/magic-py-sc-core:1.0.0'
    static final String ASSEMBLY_IMAGE = 'ghcr.io/magic-analytics/magic-quarto-assemble:1.0.0'

    static String page(Object secondary, String stage) {
        return new File(secondary.toString(), "report/${stage}.html").text
    }

    // The headline numbers of a page (or of the frozen result of one): name to number
    static Map<String, Integer> numbers(String text) {
        def found = text.replace('\\"', '"') =~ /data-magic-value="([a-z_]+)">([0-9,]+)</
        return found.collect { hit -> [ hit[1].toString(), hit[2].replace(',', '').toInteger() ] }.collectEntries()
    }

    // What the headline numbers must be, from the bundle's table of samples
    static Map<String, Map<String, Integer>> expected(List<Map> samples) {
        def sum = { rows, column -> rows.sum(0) { row -> row[column].toInteger() } }
        def retained = samples.findAll { row -> row.status == 'ok' }
        def called = sum(samples, 'cells_called')
        return [
            '00_summary': [ samples: samples.size(), cells_called: called, cells_kept: sum(retained, 'cells_kept'), doublets: sum(samples, 'consensus_doublets') ],
            '10_qc_doublets': [ samples: samples.size(), cells_called: called, cells_failed: called - sum(samples, 'cells_qc_pass'), cells_kept: sum(samples, 'cells_kept') ]
        ]
    }

    // The boxes of a page by name, one entry per box
    static List<String> boxes(String text) {
        return (text =~ /data-magic-warning="([a-z_]+)"/).collect { hit -> hit[1].toString() }
    }

    // Run a command in an image without a network, as the calling user, in 'folder'; the folders of
    // 'read' are mounted read only. Returns what was printed; a failure stops the test.
    static String run(String image, Object folder, List read, List command) {
        def id = { option -> [ 'id', option ].execute().text.trim() }
        def work = new File(folder.toString()).canonicalPath
        def mounts = read.collectMany { path -> def p = new File(path.toString()).canonicalPath; [ '-v', "${p}:${p}:ro".toString() ] }
        def line = [ 'docker', 'run', '--rm', '--network', 'none', '-u', "${id('-u')}:${id('-g')}".toString() ] + mounts +
            [ '-v', "${work}:${work}".toString(), '-w', work, '-e', "HOME=${work}".toString(), image ] + command
        def process = new ProcessBuilder(line).redirectErrorStream(true).start()
        def printed = process.inputStream.text
        assert process.waitFor() == 0 : printed
        return printed
    }

    // Rebuild the report of a copy of the published secondary/ folder with the published script; returns the copy
    static File rebuilt(Object secondary, Object target) {
        def copy = new File(target.toString())
        copy.mkdirs()
        assert [ 'cp', '-R', "${secondary}/.".toString(), copy.path ].execute().waitFor() == 0
        new File(copy, 'report').deleteDir()
        run(ASSEMBLY_IMAGE, copy, [], [ 'bash', '-c',
            'export HOME=$PWD/.home TMPDIR=$PWD/.home XDG_CACHE_HOME=$PWD/.home XDG_DATA_HOME=$PWD/.home XDG_RUNTIME_DIR=$PWD/.home; mkdir -p .home; cd notebooks && bash _magic_theme/rebuild_report.sh' ])
        return copy
    }

    // The task of a page once more: its script on its inputs in a new folder, after 'change' (a bash
    // command run there first, or null). Returns the new freeze entry, the text of html.json.
    static String renderedAgain(Object work, String stage, Object target, List read, String change = null) {
        def task = QcBundle.found(work, "${stage}.params.yml").collect { f -> f.parentFile.parentFile.parentFile }.find { f -> new File(f, '.magic_shared').isDirectory() }
        def copy = new File(target.toString())
        copy.mkdirs()
        assert [ 'cp', '-a', "${task}/.".toString(), copy.path ].execute().waitFor() == 0
        new File(copy, 'secondary/notebooks').deleteDir()
        run(STAGE_IMAGE, copy, read, [ 'bash', '-c', (change ? "${change} && ".toString() : '') + 'bash .command.sh' ])
        return new File(copy, "secondary/notebooks/_freeze/${stage}/execute-results/html.json").text
    }
}
