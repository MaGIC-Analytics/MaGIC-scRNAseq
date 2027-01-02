// The run summary (pipeline_info/magic_summary.json) in tests: read, and held against
// assets/summary.schema.json and the rules that the schema states in words.
class RunSummary {

    // The summary of a run, valid, and the only file of that name below the output folder
    static Map of(Object outdir) {
        def expected = new File(outdir.toString(), 'pipeline_info/magic_summary.json')
        def found = QcBundle.found(outdir, 'magic_summary.json')
        assert found.collect { f -> f.canonicalPath } == [ expected.canonicalPath ]
        return valid(expected)
    }

    // The content of a summary file, after every check
    static Map valid(Object path) {
        def file = new File(path.toString())
        def text = file.text
        def summary = new groovy.json.JsonSlurper().parseText(text) as Map
        def problems = problems(summary)
        assert problems == [] : problems.take(5).join('\n')
        // Strict JSON, plain ASCII, below 2 MiB, no path of this machine
        assert !(text =~ /\b(NaN|Infinity)\b/) && text.every { ch -> (ch as char) < 128 } && file.length() < 2 * 1024 * 1024
        assert !text.contains(new File('.').canonicalPath)
        assert summary.qc.with { qc -> qc.n_pass + qc.n_warn + qc.n_fail + qc.n_na } == summary.sample_count
        assert summary.samples.size() + summary.omitted.samples == summary.sample_count
        assert summary.samples.collect { s -> s.id } == summary.samples.collect { s -> s.id }.sort(false)
        summary.samples.each { s ->
            assert s.qc_status == [ 'fail', 'warn', 'na', 'pass' ].find { flag -> flag in s.flags.values() }
            assert s.metrics.collect { m -> m.key }.toSet().size() == s.metrics.size()
        }
        assert summary.notice_metrics.collect { m -> m.key }.toSet().size() == summary.notice_metrics.size()
        return summary
    }

    static Map sample(Map summary, String id) {
        return summary.samples.find { s -> s.id == id }
    }

    // The figures of a sample: key to value
    static Map figures(Map summary, String id) {
        return sample(summary, id).metrics.collectEntries { m -> [ (m.key): m.value ] }
    }

    // The headline figures as they are printed: key to [ display, flag ]
    static Map notice(Map summary) {
        return summary.notice_metrics.collectEntries { m -> [ (m.key): [ m.display, m.flag ] ] }
    }

    static List<String> problems(Object value) {
        def schema = new groovy.json.JsonSlurper().parse(new File('assets/summary.schema.json')) as Map
        return check(value, schema, schema, '')
    }

    // The part of JSON Schema 2020-12 that the schema uses; a keyword that is not here stops the test
    private static List<String> check(Object value, Map rule, Map root, String where) {
        def problems = []
        def no = { String what -> problems << "${where ?: '/'}: ${what}".toString() }
        rule.each { word, arg ->
            switch (word) {
                case [ '$schema', '$defs', 'title', 'description' ]: break
                case '$ref': problems.addAll(check(value, root['$defs'][arg.tokenize('/')[-1]] as Map, root, where)); break
                case 'anyOf': if (!arg.any { option -> !check(value, option as Map, root, where) }) { no('fits none of anyOf') }; break
                case 'type': if (![ arg ].flatten().any { type -> isType(value, type) }) { no("is no ${arg}") }; break
                case 'const': if (value != arg) { no("is not ${arg}") }; break
                case 'enum': if (!(value in arg)) { no("${value} is not in ${arg}") }; break
                case 'pattern': if (value instanceof String && !(value =~ arg)) { no("'${value}' does not match ${arg}") }; break
                case 'minLength': if (value instanceof String && value.length() < arg) { no('is too short') }; break
                case 'maxLength': if (value instanceof String && value.length() > arg) { no('is too long') }; break
                case 'minimum': if (value instanceof Number && value < arg) { no('is too small') }; break
                case 'required': if (value instanceof Map && !value.keySet().containsAll(arg)) { no("lacks ${arg - value.keySet()}") }; break
                case 'properties': if (value instanceof Map) { value.each { k, v -> if (arg[k]) { problems.addAll(check(v, arg[k] as Map, root, "${where}/${k}")) } } }; break
                case 'additionalProperties':
                    if (value instanceof Map) {
                        value.findAll { k, _v -> !(rule.properties?.containsKey(k)) }.each { k, v ->
                            if (arg == false) { no("has the key ${k}") } else { problems.addAll(check(v, arg as Map, root, "${where}/${k}")) }
                        }
                    }
                    break
                case 'propertyNames': if (value instanceof Map) { value.keySet().each { k -> problems.addAll(check(k, arg as Map, root, "${where}/${k}")) } }; break
                case 'maxProperties': if (value instanceof Map && value.size() > arg) { no('has too many keys') }; break
                case 'items': if (value instanceof List) { value.eachWithIndex { v, i -> problems.addAll(check(v, arg as Map, root, "${where}/${i}")) } }; break
                case 'maxItems': if (value instanceof List && value.size() > arg) { no('has too many items') }; break
                case 'uniqueItems': if (value instanceof List && value.toSet().size() != value.size()) { no('has an item twice') }; break
                default: throw new IllegalArgumentException("the schema uses ${word}, which this check does not know")
            }
        }
        return problems
    }

    private static boolean isType(Object value, String type) {
        switch (type) {
            case 'null': return value == null
            case 'string': return value instanceof String
            case 'number': return value instanceof Number
            case 'integer': return value instanceof Integer || value instanceof Long || value instanceof BigInteger
            case 'array': return value instanceof List
            case 'object': return value instanceof Map
        }
        throw new IllegalArgumentException(type)
    }
}
