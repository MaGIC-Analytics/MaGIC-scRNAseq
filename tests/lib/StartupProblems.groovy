// The problems a run reports when it stops at start-up, one per line of its message.
class StartupProblems {

    // The text of every problem in the standard error of a run (a list of lines)
    static List<String> of(List<String> stderr) {
        def text = stderr.join('\n')
        assert text.contains('The run cannot start; ') : "the run was not stopped by the start-up checks:\n${text}"
        def problems = text.readLines().findAll { line -> line.startsWith('  - ') }.collect { line -> line.substring(4) }
        assert text.contains("The run cannot start; ${problems.size()} problem(s) found:")
        return problems
    }

    // A run that is refused only because this version does not support its input yet: it failed, no
    // task started, the table passed every other rule, and these are the refusals
    static void onlyUnsupported(Object workflow, List<String> refusals) {
        assert workflow.failed
        assert workflow.trace.tasks().size() == 0
        def problems = of(workflow.stderr)
        assert problems.every { problem -> problem.endsWith('not supported in this version') || problem.contains('not supported in this version;') }
        assert problems == refusals
    }
}
