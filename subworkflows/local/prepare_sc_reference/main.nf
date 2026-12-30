//
// Prepare the reference of a run from FASTQ files.
//
// An index is built when an aligner of the run has none, or when extra FASTA records
// (transgenes, reporters) are given: a given index lacks them, so it is built again. For a build
// the host GTF is filtered by biotype (unless skip_gtf_filter), the extra records are appended
// after the filter, and the final FASTA and GTF give the index of each aligner of the run and the
// gene table.
//
// When every aligner of the run uses a given index, nothing is filtered or built. The gene table
// then comes from the given Cell Ranger reference's own GTF, or else from the GTF as given; a
// given STAR index is compared with the table by its geneInfo.tab.
//
// Inputs are plain values except the aligners of the run; every emit is a value channel.
//

include { GTF_FILTER                      } from '../../../modules/local/gtf_filter/main'
include { TRANSGENE_APPEND                } from '../../../modules/local/transgene_append/main'
include { GENE_TABLE                      } from '../../../modules/local/gene_table/main'
include { CELLRANGER_BUILDREF             } from '../../../modules/magic/cellranger/buildref/main'
include { STAR_GENOMEGENERATE             } from '../../../modules/nf-core/star/genomegenerate/main'
include { UNTAR as UNTAR_STAR_INDEX       } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_CELLRANGER_INDEX } from '../../../modules/nf-core/untar/main'

workflow PREPARE_SC_REFERENCE {

    take:
    fasta              // string or null: genome FASTA, may be gzipped
    gtf                // string or null: GTF, may be gzipped
    extra_fasta        // string or null: extra FASTA records, may be gzipped
    extra_gtf          // string or null: GTF records of the extra FASTA records
    exogenous_features // string or null: further exogenous feature IDs, one per line
    star_index         // string or null: STAR index directory or .tar.gz
    cellranger_index   // string or null: Cell Ranger reference directory or .tar.gz
    skip_gtf_filter    // boolean: use the GTF unfiltered
    aligners           // value channel: list of the aligners of the run's captures

    main:

    def meta      = [ id: 'genome' ]
    def transgene = extra_fasta ? true : false
    def gtf_given = gtf ? true : false
    def skip_filter = skip_gtf_filter ? true : false

    // A given index is used unless extra records must be added to it
    def use_given_star       = star_index && !transgene
    def use_given_cellranger = cellranger_index && !transgene
    if (transgene && star_index) {
        log.warn("--extra_fasta is given, so the STAR index is built again from --fasta, --gtf and the extra records; the given --star_index '${star_index}' is not used")
    }
    if (transgene && cellranger_index) {
        log.warn("--extra_fasta is given, so the Cell Ranger reference is built again from --fasta, --gtf and the extra records; the given --cellranger_index '${cellranger_index}' is not used")
    }

    // What this run does, from its aligners: which indices are built and used as given, whether
    // the genome is assembled (filtered GTF and extra records), and where the gene table comes
    // from: 'built' (the final GTF), 'cellranger' (the given reference's GTF), 'gtf' (the GTF as
    // given, beside a given STAR index) or 'none'.
    def ch_plan = aligners.map { names ->
        def star_given       = 'starsolo' in names && use_given_star
        def cellranger_given = 'cellranger' in names && use_given_cellranger
        def build_star       = 'starsolo' in names && !use_given_star
        def build_cellranger = 'cellranger' in names && !use_given_cellranger
        def genome           = transgene || build_star || build_cellranger
        def table            = genome ? 'built' : cellranger_given ? 'cellranger' : star_given && gtf_given ? 'gtf' : 'none'
        [ star_given: star_given, cellranger_given: cellranger_given, build_star: build_star,
          build_cellranger: build_cellranger, genome: genome, table: table ]
    }

    //
    // Given indices, unpacked when they are archives and used by an aligner of the run
    //
    def ch_star_given = channel.empty()                 // [ meta, dir ]
    if (use_given_star) {
        def ch_used = whenPlan(channel.value([ meta, file(star_index, checkIfExists: true) ]), ch_plan, { plan -> plan.star_given })
        if (star_index.toString().endsWith('.tar.gz')) {
            ch_star_given = UNTAR_STAR_INDEX(ch_used).untar
        } else {
            ch_star_given = ch_used
        }
    }
    def ch_cellranger_given = channel.empty()           // [ meta, dir ]
    if (use_given_cellranger) {
        def ch_used = whenPlan(channel.value([ meta, file(cellranger_index, checkIfExists: true) ]), ch_plan, { plan -> plan.cellranger_given })
        if (cellranger_index.toString().endsWith('.tar.gz')) {
            ch_cellranger_given = UNTAR_CELLRANGER_INDEX(ch_used).untar
        } else {
            ch_cellranger_given = ch_used
        }
    }

    //
    // Genome FASTA and GTF for a build: the GTF filtered by biotype (unless skip_gtf_filter),
    // then the extra records appended, which are never filtered
    //
    def ch_fasta     = channel.empty()                  // [ meta, fasta ]
    def ch_built_gtf = channel.empty()                  // [ meta, gtf ]
    def ch_added     = channel.empty()                  // [ meta, added_features ]
    if (fasta && gtf) {
        def genome_fasta = file(fasta, checkIfExists: true)
        def ch_host_gtf  = whenPlan(channel.value([ meta, file(gtf, checkIfExists: true) ]), ch_plan, { plan -> plan.genome })
        if (!skip_filter) {
            GTF_FILTER(ch_host_gtf)
            ch_host_gtf = GTF_FILTER.out.gtf
        }
        TRANSGENE_APPEND(
            ch_host_gtf.map { gtf_meta, gtf_file -> [ gtf_meta, genome_fasta, gtf_file ] },
            extra_fasta ? file(extra_fasta, checkIfExists: true) : [],
            extra_gtf ? file(extra_gtf, checkIfExists: true) : []
        )
        TRANSGENE_APPEND.out.notes.subscribe { _notes_meta, notes ->
            notes.readLines().each { line -> log.warn(line) }
        }
        ch_fasta     = TRANSGENE_APPEND.out.fasta
        ch_built_gtf = TRANSGENE_APPEND.out.gtf
        ch_added     = TRANSGENE_APPEND.out.added
    }

    //
    // Gene table and exogenous features. Exactly one source applies (ch_plan.table); a given
    // STAR index that an aligner uses is compared with the table. When the table serves that
    // index alone (source 'gtf') it is cut to the index's genes, and, unless skip_gtf_filter,
    // the biotype filter is applied to the GTF in memory, so that the table equals the one of
    // the build that made the index. Otherwise (the table also serves Cell Ranger) it stays
    // whole and genes the index lacks give a warning. The two settings reach the module as
    // meta keys (star_comparison, filter_in_memory) that its ext.args reads.
    //
    def ch_table_gtf = ch_built_gtf
        .join(ch_added, failOnMismatch: true, failOnDuplicate: true)
        .mix(
            ch_cellranger_given
                // the reference folder itself: the gene-table task finds genes/genes.gtf(.gz) in it
                .map { index_meta, reference -> [ index_meta, reference, [] ] }
                .combine(ch_plan)
                .filter { _index_meta, _gtf_file, _added, plan -> plan.table == 'cellranger' }
                .map { index_meta, gtf_file, added, _plan -> [ index_meta, gtf_file, added ] }
        )
    if (gtf) {
        ch_table_gtf = ch_table_gtf.mix(
            channel.value([ meta, file(gtf, checkIfExists: true), [] ])
                .combine(ch_plan)
                .filter { _gtf_meta, _gtf_file, _added, plan -> plan.table == 'gtf' }
                .map { gtf_meta, gtf_file, added, _plan -> [ gtf_meta, gtf_file, added ] }
        )
    }
    def ch_gene_info = ch_star_given
        .map { index_meta, index -> [ index_meta, starGeneInfo(index) ] }
        .mix(whenPlan(channel.value([ meta, [] ]), ch_plan, { plan -> !plan.star_given }))
    def exogenous_file = exogenous_features ? file(exogenous_features, checkIfExists: true) : []
    GENE_TABLE(
        ch_table_gtf
            .join(ch_gene_info, failOnDuplicate: true)
            .combine(ch_plan)
            .map { table_meta, gtf_file, added, gene_info, plan ->
                def settings = [
                    star_comparison: gene_info ? (plan.table == 'gtf' ? 'cut' : 'warn') : null,
                    filter_in_memory: plan.table == 'gtf' && !skip_filter
                ]
                [ table_meta + settings, gtf_file, added, gene_info ]
            },
        exogenous_file
    )
    // Notes of the comparison: information lines and warnings, kept apart
    GENE_TABLE.out.notes.subscribe { _notes_meta, notes ->
        notes.readLines().each { line ->
            if (line.startsWith('info: ')) {
                log.info(line.substring(6))
            } else {
                log.warn(line.startsWith('warning: ') ? line.substring(9) : line)
            }
        }
    }

    //
    // STAR index: given (directory or .tar.gz), or built from the final FASTA and GTF.
    // STAR_GENOMEGENERATE sets --genomeSAindexNbases to min(14, floor(log2(length) / 2 - 1))
    // from the length of the FASTA it is given, the extra records included.
    //
    def ch_star_index = ch_star_given
    if (fasta && gtf) {
        def ch_star_input = ch_fasta
            .join(ch_built_gtf, failOnDuplicate: true)
            .combine(ch_plan)
            .filter { _index_meta, _fasta_file, _gtf_file, plan -> plan.build_star }
        STAR_GENOMEGENERATE(
            ch_star_input.map { index_meta, fasta_file, _gtf_file, _plan -> [ index_meta, fasta_file ] },
            ch_star_input.map { index_meta, _fasta_file, gtf_file, _plan -> [ index_meta, gtf_file ] }
        )
        ch_star_index = ch_star_index.mix(STAR_GENOMEGENERATE.out.index)
    }

    //
    // Cell Ranger reference: given (directory or .tar.gz), or built from the same final FASTA and
    // GTF as the STAR index, so that both aligners count the same genes
    //
    def ch_cellranger_index = ch_cellranger_given
    if (fasta && gtf) {
        CELLRANGER_BUILDREF(
            ch_fasta
                .join(ch_built_gtf, failOnDuplicate: true)
                .combine(ch_plan)
                .filter { _index_meta, _fasta_file, _gtf_file, plan -> plan.build_cellranger }
                .map { index_meta, fasta_file, gtf_file, _plan -> [ index_meta, fasta_file, gtf_file ] }
        )
        ch_cellranger_index = ch_cellranger_index.mix(CELLRANGER_BUILDREF.out.reference)
    }

    emit:
    fasta              = ch_fasta.map { _fasta_meta, fasta_file -> fasta_file }.first()              // value: path; empty when no genome is assembled
    gtf                = ch_table_gtf
        .map { _gtf_meta, gtf_file, _added -> annotationFile(gtf_file) }
        .filter { gtf_file -> gtf_file != null }
        .first()                                                                                     // value: path, the GTF of the gene table; empty without one
    genes              = GENE_TABLE.out.genes.map { _genes_meta, genes -> genes }.ifEmpty([]).first() // value: path to genes.tsv, or [] when there is no table
    exogenous_features = GENE_TABLE.out.exogenous_features.map { _genes_meta, features -> features }
        .ifEmpty(exogenous_file).first()                                                             // value: path to exogenous_features.txt, or the given list, or []
    star_index         = ch_star_index.first()                                                       // value: [ meta, dir ]
    cellranger_index   = ch_cellranger_index.map { _index_meta, reference -> reference }.first()     // value: path (directory)
}

//
// The items of a channel of [ meta, value ] that the run's plan admits
//
def whenPlan(ch_items, ch_plan, condition) {
    return ch_items
        .combine(ch_plan)
        .filter { _item_meta, _value, plan -> condition.call(plan) }
        .map { item_meta, value, _plan -> [ item_meta, value ] }
}

//
// The GTF of a gene-table source: the file itself, or the genes/genes.gtf(.gz) of a Cell Ranger
// reference folder when it has one (the gene-table task stops on a folder without one), else null
//
def annotationFile(source) {
    if (!source.isDirectory()) {
        return source
    }
    return [ 'genes/genes.gtf.gz', 'genes/genes.gtf' ].collect { rel -> source.resolve(rel) }.find { candidate -> candidate.exists() }
}

//
// The gene list of a STAR index (geneInfo.tab, written when the index is built with a GTF)
//
def starGeneInfo(index) {
    def found = index.resolve('geneInfo.tab')
    if (!found.exists()) {
        error("The STAR index '${index}' has no geneInfo.tab: it was built without a GTF, and STARsolo needs one")
    }
    return found
}
