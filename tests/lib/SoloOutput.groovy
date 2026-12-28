// Reading STARsolo output in tests: files that may be gzipped, the matrices of a Solo.out folder,
// Summary.csv, and the truth table of magic-testdata/scrnaseq/pbmc_tiny/.
class SoloOutput {

    // The lines of a text file, or of its gzipped copy '<path>.gz'
    static List<String> lines(Object path) {
        def plain = new File(path.toString())
        if (plain.exists()) {
            return plain.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(new FileInputStream(plain)).readLines() : plain.readLines()
        }
        return new java.util.zip.GZIPInputStream(new FileInputStream("${plain.path}.gz")).readLines()
    }

    static List<String> barcodes(Object folder) {
        return lines("${folder}/barcodes.tsv")
    }

    // Feature IDs (versioned gene IDs), the first column of features.tsv
    static List<String> features(Object folder) {
        return lines("${folder}/features.tsv").collect { line -> line.split('\t')[0] }
    }

    // Summary.csv as a map
    static Map<String, String> summary(Object csv) {
        return lines(csv).collectEntries { line ->
            def cut = line.lastIndexOf(',')
            [ (line.substring(0, cut)): line.substring(cut + 1) ]
        }
    }

    // Every file of a folder by relative path ('.gz' left out) with the md5 of its bytes, those of
    // a gzipped file after unpacking (the gzip header holds a time)
    static Map<String, String> checksums(Object folder) {
        def root = new File(folder.toString())
        def sums = new TreeMap<String, String>()
        root.eachFileRecurse(groovy.io.FileType.FILES) { f ->
            def name = root.toPath().relativize(f.toPath()).toString().replaceFirst(/\.gz$/, '')
            assert !sums.containsKey(name) : "${name} is in ${root} both plain and gzipped"
            sums[name] = (f.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(new FileInputStream(f)).bytes : f.bytes).md5()
        }
        return sums
    }

    // The called cells (or, with role 'background', the other barcodes) of a pbmc_tiny sample
    static List<String> truth(String sample, String role) {
        def rows = lines(FixtureTables.path('expected/truth/barcodes.tsv', 'pbmc_tiny')).collect { line -> line.split('\t', -1) as List }
        def column = { String name -> rows[0].indexOf(name) }
        return rows.drop(1).findAll { row -> row[column('sample')] == sample && row[column('role')] == role }.collect { row -> row[column('barcode')] }.sort()
    }
}
