/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                    } from '../modules/nf-core/fastqc/main'
include { MULTIQC                   } from '../modules/nf-core/multiqc/main'
include { UNTAR as UNTAR_KRAKEN_DB  } from '../modules/nf-core/untar/main'
include { CONTAMINANT_SCREEN        } from '../subworkflows/local/contaminant_screen'
include { DEMUX_OR_MERGE_SAMPLES    } from '../subworkflows/local/demux_or_merge_samples'
include { PREPARE_SC_REFERENCE      } from '../subworkflows/local/prepare_sc_reference'
include { QUANTIFY_STARSOLO         } from '../subworkflows/local/quantify_starsolo'
include { captureLibraries          } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { fastqcSampleNames         } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { paramsSummaryMultiqc      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML    } from '../subworkflows/nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Three entry branches meet in the per-capture channels: reads (--input), matrices
    (--input_matrices) and an .h5ad file (--input_h5ad, which joins at integration). Every
    per-capture item is keyed by its capture_meta = [ id, chemistry, aligner, pool_type ],
    which never changes after start-up; joins are on the whole map. DEMUX_OR_MERGE_SAMPLES
    turns captures into biological samples, keyed by sample_meta = [ id, chemistry ].
*/

workflow SCRNASEQ {

    take:
    ch_captures    // channel: [ capture_meta, [ library, ... ] ]     FASTQ entry
    ch_matrices    // channel: [ capture_meta, matrix_row ]           matrix entry
    ch_h5ad        // channel: [ meta, h5ad, vdj_h5mu | [], prot_h5ad | [] ]   .h5ad entry
    references     // map: fasta, gtf, extra_fasta, extra_gtf, exogenous_features, kraken_db and the aligner indices, each a path or null; skip_gtf_filter
    fastq_mode     // boolean: the run starts from FASTQ files (--input)
    read_qc        // map: skip_kraken (boolean), bracken_level (rank code), bracken_read_length (integer)
    starsolo_whitelists // map: versioned 10x chemistry to STARsolo whitelist path; empty without one
    multiqc_config
    multiqc_logo
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    log.info "magic/scrnaseq ${workflow.manifest.version}: no analysis step exists in this version yet, so the run ends after the start-up checks, the reference preparation, read QC, contaminant screen and STARsolo alignment (--aligner starsolo) of a run from FASTQ files, and MultiQC."

    // ======================================================================== ENTRY A: FASTQ
    // Reference preparation, read QC, the contaminant screen and quantification (Cell Ranger,
    // STARsolo, split-pipe) take ch_captures and fill the per-capture channels below.
    // The gene table and the exogenous features: value channels holding [] in runs without a
    // reference preparation (from matrices or an .h5ad file), so an optional input never waits
    def ch_reference_genes     = channel.value([]) // value: genes.tsv or []
    def ch_exogenous_features  = channel.value([]) // value: exogenous_features.txt or []
    def ch_fastqc_names        = channel.value([]) // value: MultiQC sample names of the FastQC reports, or []
    def ch_starsolo            = channel.empty()   // [ capture_meta, <id>.Solo.out, <id>.Log.final.out ]
    if (fastq_mode) {
        // The aligners of the run decide which indices are built
        def ch_aligners = ch_captures
            .map { capture_meta, _libraries -> capture_meta.aligner }
            .unique()
            .toSortedList()
        PREPARE_SC_REFERENCE (
            references.fasta,
            references.gtf,
            references.extra_fasta,
            references.extra_gtf,
            references.exogenous_features,
            references.star_index,
            references.cellranger_index,
            references.skip_gtf_filter,
            ch_aligners
        )
        ch_reference_genes    = PREPARE_SC_REFERENCE.out.genes
        ch_exogenous_features = PREPARE_SC_REFERENCE.out.exogenous_features

        // One item per library: [ library_meta, [ fastq_1, ... ], [ fastq_2, ... ] ], its lanes
        // in order. The read QC reads the files where they are; nothing is concatenated or copied.
        def ch_libraries = ch_captures
            .flatMap { capture_meta, libraries -> captureLibraries(capture_meta, libraries) }

        // FastQC, one task per library on all its lane files and both reads (no trimming), in the
        // order lane 1 read 1, lane 1 read 2, lane 2 read 1, ...; MultiQC names each report
        // <library>_lane<k>_R<r> from the list below
        FASTQC(ch_libraries.map { meta, fastq_1, fastq_2 -> [ meta, [ fastq_1, fastq_2 ].transpose().flatten() ] })
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map { _meta, zips -> zips })
        ch_fastqc_names = ch_libraries
            .flatMap { meta, fastq_1, _fastq_2 -> fastqcSampleNames(meta.id, fastq_1.size()) }
            .collectFile(name: 'fastqc_sample_names.tsv', newLine: true, sort: true)
            .ifEmpty([])

        // Contaminant screen on the cDNA read of each gene-expression library. A database given
        // as an archive is unpacked and then checked for Bracken's file of the read length (a
        // folder is checked at start-up).
        if (!read_qc.skip_kraken) {
            def ch_kraken_db = channel.empty()
            if (references.kraken_db.toString().endsWith('.tar.gz')) {
                ch_kraken_db = UNTAR_KRAKEN_DB([ [:], file(references.kraken_db, checkIfExists: true) ]).untar
                    .map { meta, db ->
                        def distrib = "database${read_qc.bracken_read_length}mers.kmer_distrib"
                        if (!db.resolve(distrib).exists()) {
                            error("Kraken2 database '${references.kraken_db}' has no ${distrib}: Bracken cannot run with --bracken_read_length ${read_qc.bracken_read_length}. Use a read length the database was built for, or rebuild it.")
                        }
                        [ meta, db ]
                    }
            } else {
                ch_kraken_db = channel.value([ [:], file(references.kraken_db, checkIfExists: true) ])
            }
            CONTAMINANT_SCREEN(ch_libraries, ch_kraken_db, read_qc.bracken_level)
            ch_multiqc_files = ch_multiqc_files
                .mix(CONTAMINANT_SCREEN.out.multiqc_files)
                .mix(CONTAMINANT_SCREEN.out.screen_mqc)
        }

        // STARsolo, for the captures whose aligner it is: such a capture holds one library, its
        // gene-expression library (the start-up checks refuse any other)
        def ch_starsolo_reads = ch_captures
            .filter { capture_meta, _libraries -> capture_meta.aligner == 'starsolo' }
            .flatMap { capture_meta, libraries ->
                captureLibraries(capture_meta, libraries).collect { _meta, fastq_1, fastq_2 -> [ capture_meta, fastq_1, fastq_2 ] }
            }
        QUANTIFY_STARSOLO(ch_starsolo_reads, starsolo_whitelists, PREPARE_SC_REFERENCE.out.star_index)
        ch_starsolo = QUANTIFY_STARSOLO.out.solo
        ch_multiqc_files = ch_multiqc_files.mix(ch_starsolo.map { _capture_meta, _solo, log_final -> log_final })
    }

    // The matrices of each aligner become the pipeline's objects HERE: the ingestion module takes
    // ch_starsolo (with ch_reference_genes and ch_exogenous_features) and fills ch_from_fastq.
    // Until it exists no capture of a FASTQ run goes further.
    def ch_from_fastq = ch_captures.filter { _item -> false }

    // ===================================================================== ENTRY B: MATRICES
    // Matrix ingestion takes ch_matrices and fills the per-capture channels below.
    def ch_from_matrices = ch_matrices.filter { _item -> false }

    // =========================================================== PER-CAPTURE CHANNELS
    // The same from every source; items appear only where the source has them.
    def ch_counts      = ch_from_fastq.mix(ch_from_matrices) // [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]
    def ch_adt         = channel.empty() // [ capture_meta, adt.filtered.h5ad, adt.unfiltered.h5ad | [] ]
    def ch_assignments = channel.empty() // [ capture_meta, assignments.tsv ]   pools only
    def ch_splice      = channel.empty() // [ capture_meta, splice archive ]    only with --run_velocity
    def ch_vdj         = channel.empty() // [ capture_meta, vdj_dir ]
    def ch_metrics     = channel.empty() // [ capture_meta, metrics.json ]
    def ch_web_summary = channel.empty() // [ capture_meta, [ html, ... ] ]   Cell Ranger only

    // ======================================================= AMBIENT RNA AND DOUBLETS
    // Per capture, on the raw counts of ch_counts.
    def ch_denoised = channel.empty() // [ capture_meta, carrier ]
    def ch_doublets = channel.empty() // [ capture_meta, doublets.tsv ]

    // ===================================================== CAPTURES TO SAMPLES
    DEMUX_OR_MERGE_SAMPLES (
        ch_counts,
        ch_denoised,
        ch_doublets,
        ch_assignments,
        ch_splice
    )
    def ch_samples = DEMUX_OR_MERGE_SAMPLES.out.samples // [ sample_meta, sample.h5ad ]

    // ======================================================================== PER-SAMPLE QC

    // ======================================= ENTRY C (.h5ad), INTEGRATION AND CLUSTERING
    // ch_h5ad joins here: it skips everything above.

    // ======================================================= ANNOTATION AND MARKERS

    // ================================================ COMPOSITION AND PSEUDOBULK

    // ===================================================== DOWNSTREAM MODULES

    // ========================================================== SUBSETS

    // ====================================================== NOTEBOOKS AND REPORT

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_versions_yaml = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)

    // The same content twice: the copy MultiQC reads (*_mqc_versions.yml) and
    // pipeline_info/software_versions.yml. MULTIQC's own version is not on
    // the topic: the collated file is one of its inputs.
    def ch_collated_versions = ch_versions_yaml
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'scrnaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    ch_versions_yaml
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'software_versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC. Files: the read QC, contaminant screen and STARsolo logs of a run from FASTQ
    // files, the collated versions and the workflow summary. Configs: the pipeline's, then
    // --multiqc_config, so a file given there overrides the pipeline's. Sample names: the
    // FastQC reports are renamed by lane and read (--replace-names; [] in the other modes).
    // Branding: assets/multiqc_branding/ (logos, favicon, CSS) is the first file of the list, so
    // the module stages it as 1/multiqc_branding, beside 1/multiqc_config.yml, whose paths are
    // relative to its own folder.
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def multiqc_configs = [ file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true) ] +
        (multiqc_config ? [ file(multiqc_config, checkIfExists: true) ] : [])
    def multiqc_branding = file("${projectDir}/assets/multiqc_branding", checkIfExists: true)
    MULTIQC(
        ch_multiqc_files.flatten().collect()
            .map { files -> [ files ] }
            .combine(ch_fastqc_names.map { names -> [ names ] })
            .map { files, fastqc_names ->
                [
                    [id: 'multiqc'],
                    [ multiqc_branding ] + files,
                    multiqc_configs,
                    multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                    fastqc_names,
                    [],
                ]
            }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
    samples        = ch_samples                  // channel: [ sample_meta, sample.h5ad ]
    adt            = ch_adt                      // channel: [ capture_meta, adt.filtered.h5ad, adt.unfiltered.h5ad | [] ]
    vdj            = ch_vdj                      // channel: [ capture_meta, vdj_dir ]
    metrics        = ch_metrics                  // channel: [ capture_meta, metrics.json ]
    web_summary    = ch_web_summary              // channel: [ capture_meta, [ html, ... ] ]
    h5ad           = ch_h5ad                     // channel: [ meta, h5ad, vdj_h5mu | [], prot_h5ad | [] ]
    starsolo           = ch_starsolo             // channel: [ capture_meta, <id>.Solo.out, <id>.Log.final.out ], captures aligned with STARsolo
    genes              = ch_reference_genes      // value: genes.tsv, or [] without a reference preparation
    exogenous_features = ch_exogenous_features   // value: exogenous_features.txt, or []
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
