// A further Nextflow run inside a pipeline test: the command of the test's own run (the first line of
// its nextflow.log), launched again from the same folder with other parameters, with -resume, or both.
// Its log, parameter file and trace stay beside those of the first run, in meta/.
class NextRun {

    // outputDir: the test's; name: a word for the files of this run; options: 'resume' (Boolean),
    // 'params' (a map laid over the parameters of the first run) and 'work' (another work folder).
    // Returns the exit status, what was printed, the log and the trace rows as maps (name, status, ...).
    static Map launch(Object outputDir, String name, Map options = [:]) {
        def folder = new File(outputDir.toString()).parentFile
        def meta = new File(folder, 'meta')
        def first = new File(meta, 'nextflow.log').readLines()[0]
        def command = first.substring(first.indexOf('$> ') + 3).split(' ') as List
        def after = { String option, Object value -> command[command.indexOf(option) + 1] = value.toString() }

        def parameters = new groovy.json.JsonSlurper().parse(new File(command[command.indexOf('-params-file') + 1]))
        def params_file = new File(meta, "${name}.params.json")
        params_file.text = groovy.json.JsonOutput.toJson(parameters + (options.params ?: [:]))
        def log = new File(meta, "${name}.nextflow.log")
        def trace = new File(meta, "${name}.trace.csv")
        after('-log', log.path)
        after('-params-file', params_file.path)
        after('-with-trace', trace.path)
        if (options.work) {
            after('-w', options.work)
        }
        if (options.resume) {
            command << '-resume'
        }

        def process = new ProcessBuilder(command).directory(folder).redirectErrorStream(true).start()
        def printed = process.inputStream.text
        def status = process.waitFor()
        def lines = trace.exists() ? trace.readLines().findAll { line -> line.trim() } : []
        def header = lines ? lines[0].split('\t') as List : []
        def rows = lines.drop(1).collect { line -> [ header, line.split('\t', -1) as List ].transpose().collectEntries { kv -> [ (kv[0]): kv[1] ] } }
        return [ status: status, printed: printed, log: log.exists() ? log.text : '', tasks: rows ]
    }

    // The process names (without the workflows and the tag) of the trace rows with one of the given
    // states, sorted: CACHED for a task taken from the cache, COMPLETED for one that ran
    static List<String> processes(Map run, String state) {
        return run.tasks.findAll { row -> row.status == state }.collect { row -> row.name.tokenize(' ')[0].tokenize(':')[-1] }.sort()
    }
}
