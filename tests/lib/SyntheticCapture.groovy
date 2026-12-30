// A delivered count table of synthetic cells with doublets among them, for the tests that need
// doublets: the real tiny fixture has none that two callers agree on. Three cell types of 100 cells
// with 40 marker genes each beside 180 common genes, and 30 doublets, each the sum of two shallow
// cells of different types, so that no gate on the counts takes them first. Counts are Poisson
// draws; the seed is fixed, so the table is the same on every run.
class SyntheticCapture {

    static final int COMMON = 180
    static final int MARKERS = 40
    static final int CELLS = 100
    static final int DOUBLETS = 30

    // Write the table (feature-by-cell, gene IDs and symbols) and return its path; the barcodes of the
    // doublets start with DOUBLET
    static String write(Object target) {
        def random = new Random(42)
        def genes = COMMON + 3 * MARKERS
        def means = (0..2).collect { type ->
            (0..<genes).collect { gene ->
                gene < COMMON ? 0.5d + 5d * ((gene * 7919) % COMMON) / COMMON : (gene - COMMON).intdiv(MARKERS) == type ? 8d : 0.05d
            }
        }
        def cell = { int type, double depth -> means[type].collect { mean -> poisson(random, mean * depth) } }
        def columns = [:]
        (0..2).each { type -> (0..<CELLS).each { n -> columns["TYPE${type}CELL${n}".toString()] = cell(type, 0.6d + 0.8d * random.nextDouble()) } }
        (0..<DOUBLETS).each { n ->
            def type = n % 3
            columns["DOUBLET${n}".toString()] = [ cell(type, 0.6d), cell((type + 1) % 3, 0.6d) ].transpose().collect { a, b -> a + b }
        }
        def lines = [ ([ 'gene_id', 'gene_symbol' ] + columns.keySet()).join('\t') ]
        (0..<genes).each { gene ->
            lines << ([ String.format('SYNG%05d', gene), String.format('SYNTH%d', gene) ] + columns.values().collect { counts -> counts[gene] }).join('\t')
        }
        def file = new File(target.toString())
        file.parentFile.mkdirs()
        file.text = lines.join('\n') + '\n'
        return file.path
    }

    // Knuth's method; every mean here is small
    static int poisson(Random random, double mean) {
        def limit = Math.exp(-mean)
        def product = random.nextDouble()
        def count = 0
        while (product > limit) {
            count++
            product *= random.nextDouble()
        }
        return count
    }
}
