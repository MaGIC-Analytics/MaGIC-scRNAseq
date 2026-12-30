// Fixture tables of magic-testdata/scrnaseq/ for the pipeline tests: the folder pipeline/ unless
// another one (pbmc_tiny) is named. Their paths are relative to their own folder, and a samplesheet path is resolved against the launch directory, so a
// test passes a copy of the table in which every relative path is prefixed with the folder.
class FixtureTables {

    // The fixture folder: MAGIC_TESTDATA_BASE (nfx and the CI export it) or the sibling checkout
    static String base(String folder = 'pipeline') {
        def root = System.getenv('MAGIC_TESTDATA_BASE') ?: new File('../magic-testdata').canonicalPath
        return "${root}/scrnaseq/${folder}".toString()
    }

    // The absolute path of a fixture file
    static String path(String relative, String folder = 'pipeline') {
        return "${base(folder)}/${relative}".toString()
    }

    // Write a copy of the fixture table 'relative' beside the test's output folder 'dir' (in
    // <dir>/../tables/, so that it is not part of the published output), every cell that is a
    // relative path (it holds a '/') resolved against the fixture folder; returns the copy's path
    static String copy(String relative, Object dir, String folder = 'pipeline') {
        def source = new File(path(relative, folder))
        def target = new File(new File(dir.toString()).parentFile, "tables/${source.name}")
        target.parentFile.mkdirs()
        def lines = source.readLines()
        def resolved = [ lines[0] ] + lines.drop(1).findAll { line -> line.trim() }.collect { line ->
            line.split(',', -1).collect { cell ->
                cell.contains('/') && !cell.startsWith('/') && !cell.contains('://') ? "${base(folder)}/${cell}".toString() : cell
            }.join(',')
        }
        target.text = resolved.join('\n') + '\n'
        return target.path
    }

    // The matrices of a pbmc_tiny sample as an --input_matrices row of format 10x_mtx: the called cells
    // of its STARsolo output 'solo' (the fixture's expected one unless another folder is given) and,
    // unless raw is false, every barcode
    static String matrixRow(String sample, boolean raw = true, Object solo = null) {
        def counts = "${solo ?: path("expected/${sample}/Solo.out", 'pbmc_tiny')}/GeneFull_Ex50pAS"
        return "${sample},10x_mtx,${counts}/filtered,${raw ? "${counts}/raw" : ''},10x_3p_v3".toString()
    }

    // An MTX folder of a delivery in which no cell was called: the features of the fixture and no
    // barcode; returns its path
    static String emptyMatrix(Object dir) {
        def folder = new File(new File(dir.toString()).parentFile, 'tables/no_cells')
        folder.mkdirs()
        def features = new File(path('expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/filtered/features.tsv', 'pbmc_tiny')).text
        new File(folder, 'features.tsv').text = features
        new File(folder, 'barcodes.tsv').text = ''
        new File(folder, 'matrix.mtx').text = "%%MatrixMarket matrix coordinate integer general\n%\n${features.readLines().size()} 0 0\n"
        return folder.path
    }

    // Write a table given as lines of text (for a case with no fixture file), resolving its
    // relative paths the same way; returns the copy's path
    static String write(String name, List<String> lines, Object dir) {
        def target = new File(new File(dir.toString()).parentFile, "tables/${name}")
        target.parentFile.mkdirs()
        def resolved = [ lines[0] ] + lines.drop(1).collect { line ->
            line.split(',', -1).collect { cell ->
                cell.contains('/') && !cell.startsWith('/') && !cell.contains('://') ? "${base()}/${cell}".toString() : cell
            }.join(',')
        }
        target.text = resolved.join('\n') + '\n'
        return target.path
    }
}
