// Reading the qc_doublets bundle of a run in tests: its manifest, its tables and the per-cell table
// of a sample in the work folder.
class QcBundle {

    static File folder(Object outdir, String analysis = 'magic_scrnaseq') {
        return new File(outdir.toString(), "secondary/${analysis}.qc_doublets")
    }

    static Map manifest(Object outdir, String analysis = 'magic_scrnaseq') {
        return new groovy.json.JsonSlurper().parse(new File(folder(outdir, analysis), 'manifest.json'))
    }

    // A table of the bundle as a list of maps (text values)
    static List<Map> table(Object outdir, String kind, String analysis = 'magic_scrnaseq') {
        return rows(new File(folder(outdir, analysis), "tables/${analysis}.${kind}.tsv"))
    }

    // Any tab-separated file with a header, gzipped or not
    static List<Map> rows(Object tsv) {
        def file = new File(tsv.toString())
        def lines = file.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(new FileInputStream(file)).readLines() : file.readLines()
        def header = lines[0].split('\t', -1) as List
        return lines.drop(1).collect { line -> [ header, line.split('\t', -1) as List ].transpose().collectEntries { kv -> [ (kv[0]): kv[1] ] } }
    }

    // The files of a run's work folder with the given name, links left out
    static List<File> found(Object work, String name) {
        def files = []
        new File(work.toString()).eachFileRecurse(groovy.io.FileType.FILES) { f ->
            if (f.name == name && !java.nio.file.Files.isSymbolicLink(f.toPath())) {
                files << f
            }
        }
        return files
    }

    // The one file of that name
    static File one(Object work, String name) {
        def files = found(work, name)
        assert files.size() == 1 : "${files.size()} files are named ${name}"
        return files[0]
    }

    // The ingestion's summary of a capture's object: key to value for 'filtered' or 'unfiltered'
    static Map<String, String> ingested(Object work, String capture, String object = 'filtered') {
        return rows(one(work, "${capture}.ingest_summary.tsv")).findAll { row -> row.object == object }.collectEntries { row -> [ (row.key): row.value ] }
    }

    // A JSON file of the work folder by its name
    static Object json(Object work, String name) {
        return new groovy.json.JsonSlurper().parse(one(work, name))
    }

    // The per-cell table of a sample
    static List<Map> cells(Object work, String sample) {
        return rows(one(work, "${sample}.qc.tsv.gz"))
    }

    // The relative paths of every file below a folder, sorted
    static List<String> tree(Object folder) {
        def root = new File(folder.toString())
        def names = []
        root.eachFileRecurse(groovy.io.FileType.FILES) { f -> names << root.toPath().relativize(f.toPath()).toString() }
        return names.sort()
    }
}
