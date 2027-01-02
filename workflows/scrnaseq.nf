/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { CELLRANGER_COUNT                   } from '../modules/magic/cellranger/count/main'
include { FASTQC                             } from '../modules/nf-core/fastqc/main'
include { MULTIQC                            } from '../modules/nf-core/multiqc/main'
include { QUARTO_ASSEMBLE                    } from '../modules/magic/quarto/assemble/main'
include { QUARTO_STAGE as STAGE_SC_CORE      } from '../modules/magic/quarto/stage/main'
include { SC_INGEST as MAGIC_INGEST_MATRICES } from '../modules/magic/sc/ingest/main'
include { SC_QC as MAGIC_SC_QC               } from '../modules/magic/sc/qc/main'
include { SC_QCBUNDLE                        } from '../modules/magic/sc/qcbundle/main'
include { SUMMARY_JSON                       } from '../modules/local/summary_json/main'
include { UNTAR as UNTAR_KRAKEN_DB           } from '../modules/nf-core/untar/main'
include { CALL_DOUBLETS                      } from '../subworkflows/local/call_doublets'
include { CONTAMINANT_SCREEN                 } from '../subworkflows/local/contaminant_screen'
include { DEMUX_OR_MERGE_SAMPLES             } from '../subworkflows/local/demux_or_merge_samples'
include { PREPARE_SC_REFERENCE               } from '../subworkflows/local/prepare_sc_reference'
include { QUANTIFY_STARSOLO                  } from '../subworkflows/local/quantify_starsolo'
include { REMOVE_AMBIENT                     } from '../subworkflows/local/remove_ambient'
include { captureLibraries                   } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { cellrangerLanes                    } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { cellrangerTable                    } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { fastqcSampleNames                  } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { joinCaptures                       } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { matrixSource                       } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { readJson                           } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { summarySettings                    } from '../subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { paramsSummaryMap                   } from 'plugin/nf-schema'
include { paramsSummaryMultiqc               } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML             } from '../subworkflows/nf-core/utils_nfcore_pipeline'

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
    analysis       // map: id (the analysis ID), species, ambient_method (text), create_bam (boolean: Cell Ranger writes a BAM), skip_report (boolean: no notebooks and no report), assay_type (text), entry_mode (fastq, matrices or h5ad), qc_metrics (map: qcMetrics())

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    // The kernels file of this version (the images the stage notebooks are rendered in and opened
    // with after the run), unchanged, in every run
    file("${projectDir}/assets/magic_kernels.json", checkIfExists: true).copyTo("${outdir}/pipeline_info/magic_kernels.json")

    log.info "magic/scrnaseq ${workflow.manifest.version}: a run from FASTQ files or matrices ends after the quality control of each sample, its bundle${analysis.skip_report ? ' and MultiQC, without a report (--skip_report)' : ', the report and MultiQC'}; integration, annotation and the steps after them do not exist in this version yet, so a run from an .h5ad file ends after the start-up checks and MultiQC."

    // ======================================================================== ENTRY A: FASTQ
    // Reference preparation, read QC, the contaminant screen and quantification (Cell Ranger or
    // STARsolo) take ch_captures and fill the per-capture channels below.
    // The gene table and the exogenous features: value channels, so an optional input never waits.
    // A run without a reference preparation (from matrices or an .h5ad file) has no gene table, and
    // of the exogenous features the list that is given (--exogenous_features), if any
    def ch_reference_genes     = channel.value([]) // value: genes.tsv or []
    def ch_exogenous_features  = channel.value(references.exogenous_features ? file(references.exogenous_features, checkIfExists: true) : []) // value: exogenous_features.txt or []
    def ch_fastqc_names        = channel.value([]) // value: MultiQC sample names of the FastQC reports, or []
    def ch_starsolo            = channel.empty()   // [ capture_meta, <id>.Solo.out, <id>.Log.final.out ]
    def ch_screen              = channel.value([]) // value: the table of the contaminant screen (JSON), or []
    def ch_web_summary         = channel.empty()   // [ capture_meta, [ html, ... ] ]   Cell Ranger only
    // What the ingestion takes: [ capture_meta, source, matrix, raw matrix | [], velocity matrix | [], metrics.json | [] ]
    def ch_sources             = channel.empty()
    // The canonical samples a capture holds: [ capture_meta, [ sample, ... ] ]
    def ch_capture_samples     = channel.empty()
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
            ch_screen = CONTAMINANT_SCREEN.out.screen_table.ifEmpty([])
        }

        ch_capture_samples = ch_captures
            .map { capture_meta, libraries -> [ capture_meta, libraries.collect { library -> library.sample }.unique() ] }

        // Cell Ranger: one task per capture, its lanes linked under the names Cell Ranger expects
        CELLRANGER_COUNT(
            ch_captures
                .filter { capture_meta, _libraries -> capture_meta.aligner == 'cellranger' }
                .map { capture_meta, libraries -> [ capture_meta ] + cellrangerLanes(libraries) + [ [], [] ] },
            PREPARE_SC_REFERENCE.out.cellranger_index,
            [],  // Flex probe set
            [],  // V(D)J reference
            analysis.create_bam
        )
        ch_web_summary = CELLRANGER_COUNT.out.web_summary
        // MultiQC does not read the files of this Cell Ranger version, so it gets a table of the figures
        ch_multiqc_files = ch_multiqc_files.mix(
            CELLRANGER_COUNT.out.metrics
                .map { _capture_meta, metrics -> readJson(metrics) }
                .toSortedList { a, b -> a.capture_id <=> b.capture_id }
                .filter { figures -> figures }
                .map { figures -> cellrangerTable(figures) }
                .collectFile(name: 'cellranger_metrics.tsv')
        )
        ch_sources = ch_sources.mix(
            CELLRANGER_COUNT.out.filtered_h5
                .join(CELLRANGER_COUNT.out.raw_h5, failOnMismatch: true, failOnDuplicate: true)
                .join(CELLRANGER_COUNT.out.metrics, failOnMismatch: true, failOnDuplicate: true)
                .map { capture_meta, filtered, raw, metrics -> [ capture_meta, 'cellranger', filtered, raw, [], metrics ] }
        )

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

    // ===================================================================== ENTRY B: MATRICES
    // One capture per row, its ID the sample; the format of the row is the source of the ingestion
    ch_capture_samples = ch_capture_samples.mix(ch_matrices.map { capture_meta, _row -> [ capture_meta, [ capture_meta.id ] ] })
    ch_sources = ch_sources
        .mix(ch_starsolo.map { capture_meta, solo, _log_final -> [ capture_meta, 'starsolo', solo, [], [], [] ] })
        .mix(ch_matrices.map { capture_meta, row -> [ capture_meta ] + matrixSource(row) + [ [] ] })

    // =========================================================== PER-CAPTURE CHANNELS
    // Every source gives the same objects. Its name and the species reach the module's ext.args as
    // the key 'ingest' of the task's meta map; the emitted maps are the capture_meta as given.
    MAGIC_INGEST_MATRICES(
        ch_sources.map { capture_meta, source, matrix, raw_matrix, velocity_matrix, metrics ->
            [ capture_meta + [ ingest: [ source: source, species: analysis.species ] ], matrix, raw_matrix, velocity_matrix, metrics ]
        },
        ch_reference_genes,
        ch_exogenous_features,
        file("${projectDir}/modules/magic/sc/ingest/assets/feature_name_rules.tsv", checkIfExists: true)
    )
    // The unfiltered object exists where the source has every barcode
    def ch_counts = ingested(MAGIC_INGEST_MATRICES.out.filtered)
        .join(ingested(MAGIC_INGEST_MATRICES.out.unfiltered), remainder: true, failOnDuplicate: true)
        .map { capture_meta, filtered, unfiltered -> [ capture_meta, filtered, unfiltered ?: [] ] } // [ capture_meta, filtered.h5ad, unfiltered.h5ad | [] ]
    def ch_metrics     = ingested(MAGIC_INGEST_MATRICES.out.metrics) // [ capture_meta, metrics.json ]
    // Items appear in these only where the source has them; no source of this version does
    def ch_adt         = channel.empty() // [ capture_meta, adt.filtered.h5ad, adt.unfiltered.h5ad | [] ]
    def ch_assignments = channel.empty() // [ capture_meta, assignments.tsv ]   pools only
    def ch_splice      = channel.empty() // [ capture_meta, splice archive ]    only with --run_velocity
    def ch_vdj         = channel.empty() // [ capture_meta, vdj_dir ]

    // ======================================================= AMBIENT RNA AND DOUBLETS
    // Per capture and side by side: the doublet callers score the raw counts, whatever the ambient
    // step gives
    REMOVE_AMBIENT(ch_counts, analysis.ambient_method)
    CALL_DOUBLETS(ch_counts)

    // ===================================================== CAPTURES TO SAMPLES
    DEMUX_OR_MERGE_SAMPLES (
        ch_counts,
        REMOVE_AMBIENT.out.denoised,
        CALL_DOUBLETS.out.doublets,
        ch_assignments,
        ch_splice,
        joinCaptures(joinCaptures(joinCaptures(ch_capture_samples, ch_metrics), REMOVE_AMBIENT.out.summaries), CALL_DOUBLETS.out.summaries)
    )
    def ch_samples = DEMUX_OR_MERGE_SAMPLES.out.samples // [ sample_meta, sample.h5ad ]

    // ======================================================================== PER-SAMPLE QC
    MAGIC_SC_QC(ch_samples)

    // A sample with too few cells left is dropped here: it is in the bundle, in
    // pipeline_info/failed_samples.tsv and in MultiQC, and goes no further. In a stub run every
    // sample passes.
    def ch_qc_status = joinCaptures(ch_samples, MAGIC_SC_QC.out.cells.join(MAGIC_SC_QC.out.summary, failOnMismatch: true, failOnDuplicate: true))
        .branch { sample_meta, sample, cells, summary ->
            passing: workflow.stubRun || readJson(summary).status == 'ok'
                return [ sample_meta, sample, cells ]
            dropped: true
                return [ sample_meta.id, readJson(summary) ]
        }
    ch_qc_status.dropped.subscribe { id, qc ->
        log.warn("Sample '${id}' is dropped from the analysis (${qc.status_reason}): ${qc.cells.kept} of ${qc.cells.called} cells are kept, and --min_cells_per_sample asks for ${qc.min_cells_per_sample}; it is listed in pipeline_info/failed_samples.tsv")
    }
    ch_qc_status.passing
        .count()
        .combine(ch_samples.count())
        .subscribe { passing, all ->
            if (all > 0 && passing == 0) {
                log.warn("No sample is left after the quality control (${all} of ${all} dropped), so no later step has anything to analyze")
            }
        }

    // One bundle per analysis, on every sample, the dropped ones included. Each list is sorted by
    // file name, so that the task is the same on every run.
    SC_QCBUNDLE(
        channel.value([ id: analysis.id ])
            .combine(sortedFiles(MAGIC_SC_QC.out.cells))
            .combine(sortedFiles(MAGIC_SC_QC.out.summary))
            .combine(sortedFiles(MAGIC_SC_QC.out.embedding))
            .combine(sortedFiles(MAGIC_SC_QC.out.markers))
            .combine(sortedFiles(CALL_DOUBLETS.out.summaries))
            .combine(sortedFiles(REMOVE_AMBIENT.out.summaries))
            .combine(sortedFiles(ch_metrics))
            .filter { item -> item[1] }, // no sample: a run from an .h5ad file
        file("${projectDir}/modules/magic/sc/qcbundle/assets/magic_sc_qc_plots.py", checkIfExists: true),
        file("${projectDir}/assets/notebooks/magic_conventions.yml", checkIfExists: true)
    )
    def ch_dropped_samples = SC_QCBUNDLE.out.dropped.map { _meta, table -> table }
    // The table of the bundle, under the name every pipeline of the core gives it: a row per
    // dropped sample, only its header when none is dropped
    ch_dropped_samples.collectFile(name: 'failed_samples.tsv', storeDir: "${outdir}/pipeline_info")
    ch_multiqc_files = ch_multiqc_files
        .mix(SC_QCBUNDLE.out.samples.map { _meta, table -> table })
        .mix(ch_dropped_samples)

    // ======================================= ENTRY C (.h5ad), INTEGRATION AND CLUSTERING
    // ch_h5ad joins here: it skips everything above.

    // ======================================================= ANNOTATION AND MARKERS

    // ================================================ COMPOSITION AND PSEUDOBULK

    // ===================================================== DOWNSTREAM MODULES

    // ========================================================== SUBSETS

    // ====================================================== NOTEBOOKS AND REPORT
    // Each stage notebook of assets/notebooks/ is rendered in the image of the tier it names
    // (STAGE_SC_CORE: magic-py-sc-core), from the bundles it reads, with the conventions file, the
    // helper and the figure code it imports beside it. A page is rendered when every bundle it reads
    // exists, the summary when any does; a bundle with status empty or skipped exists. Without a
    // bundle (a run from an .h5ad file) there is no page and no report, and with --skip_report none is
    // rendered. Nothing here reads a MultiQC output.
    def ch_report = channel.empty() // [ [ id: analysis ID, menus: [...] ], secondary/report ]
    if (!analysis.skip_report) {
        def notebooks_dir = "${projectDir}/assets/notebooks"
        def shared_files  = [ 'magic_conventions.yml', 'magic_notebook.py' ].collect { name -> file("${notebooks_dir}/${name}", checkIfExists: true) }
        // The figure code of the analysis modules, by file name
        def figure_code   = [ file("${projectDir}/modules/magic/sc/qcbundle/assets/magic_sc_qc_plots.py", checkIfExists: true) ]
        // [ [ id: analysis ID ], [ bundle, ... ] ]
        def ch_bundles = SC_QCBUNDLE.out.bundle.groupTuple(sort: { a, b -> a.name <=> b.name })
        def ch_pages = ch_bundles.flatMap { meta, bundles ->
            renderedStages(notebookStages(), bundles.collect { bundle -> bundle.name.tokenize('.').last() }).collect { page ->
                [ page.tier, meta, file("${notebooks_dir}/${page.stage}.qmd", checkIfExists: true),
                  bundles.findAll { bundle -> page.reads == null || bundle.name.tokenize('.').last() in page.reads },
                  shared_files + figure_code.findAll { code -> code.name in page.code } ]
            }
        }
        def ch_sc_core = ch_pages
            .filter { page -> page[0] == 'sc_core' }
            .multiMap { _tier, meta, notebook, bundles, shared ->
                notebook: [ meta, notebook ]
                bundles: bundles
                shared: shared
            }
        STAGE_SC_CORE(ch_sc_core.notebook, ch_sc_core.bundles, [], ch_sc_core.shared, [ [], [] ])

        // The report from the frozen results of every page. Each list is sorted by file name, so that the
        // task does not depend on which page finished first. The menus of the conventions file travel as
        // the key 'menus' of the task's meta map; its ext.args keep the pages that were rendered.
        def menus = conventionsMenus(shared_files[0])
        QUARTO_ASSEMBLE(
            STAGE_SC_CORE.out.stage
                .groupTuple(sort: { a, b -> a.name <=> b.name })
                .map { meta, notebooks, params_files, freezes -> [ meta + [ menus: menus ], notebooks, params_files, freezes ] },
            file("${projectDir}/modules/magic/quarto/assemble/assets/theme", checkIfExists: true),
            shared_files + figure_code
        )
        ch_report = QUARTO_ASSEMBLE.out.report
    }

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
    // MODULE: MultiQC. Files: the read QC, contaminant screen and STARsolo logs and the Cell Ranger
    // figures of a run from FASTQ files, the tables of the samples and of the dropped samples, the
    // collated versions and the workflow summary. Configs: the pipeline's, then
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

    //
    // MODULE: pipeline_info/magic_summary.json, once at the end of every run, also when every sample was
    // dropped and when there is none (a run from an .h5ad file). It reads the QC summaries, the bundles, the
    // dropped samples and the contaminant screen as the steps wrote them; of MultiQC it only awaits the
    // end. Its versions.yml is not on the versions topic and nothing reads it: the topic has to close
    // before MultiQC starts, so a process after MultiQC that emitted on it would deadlock the run.
    // There is no bundle that belongs to a group (pseudobulk, subsets) yet.
    //
    SUMMARY_JSON(
        MULTIQC.out.data
            .map { _meta, _data -> [ [ id: analysis.id ] ] }
            .combine(sortedFiles(MAGIC_SC_QC.out.summary))
            .combine(sortedFiles(SC_QCBUNDLE.out.bundle))
            .combine(sortedFiles(SC_QCBUNDLE.out.dropped))
            .combine(ch_screen.map { table -> [ table ] }),
        [ [], [] ],
        summarySettings(
            [
                entry_mode: analysis.entry_mode,
                assay_type: analysis.assay_type,
                metrics: analysis.qc_metrics,
                skip_kraken: read_qc.skip_kraken,
                skip_report: analysis.skip_report
            ],
            file("${projectDir}/assets/notebooks/magic_conventions.yml", checkIfExists: true)
        )
    )

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
    samples        = ch_samples                  // channel: [ sample_meta, sample.h5ad ], every sample
    passing        = ch_qc_status.passing        // channel: [ sample_meta, sample.h5ad, qc.tsv.gz ], the samples that go on
    qc_bundle      = SC_QCBUNDLE.out.bundle      // channel: [ [ id: analysis ID ], <analysis_id>.qc_doublets ]
    report         = ch_report                   // channel: [ [ id: analysis ID, menus: [...] ], secondary/report ]; empty with --skip_report
    adt            = ch_adt                      // channel: [ capture_meta, adt.filtered.h5ad, adt.unfiltered.h5ad | [] ]
    vdj            = ch_vdj                      // channel: [ capture_meta, vdj_dir ]
    metrics        = ch_metrics                  // channel: [ capture_meta, metrics.json ]
    web_summary    = ch_web_summary              // channel: [ capture_meta, [ html, ... ] ]
    summary        = SUMMARY_JSON.out.json       // channel: [ [ id: analysis ID ], <analysis ID>.json ]
    h5ad           = ch_h5ad                     // channel: [ meta, h5ad, vdj_h5mu | [], prot_h5ad | [] ]
    starsolo           = ch_starsolo             // channel: [ capture_meta, <id>.Solo.out, <id>.Log.final.out ], captures aligned with STARsolo
    genes              = ch_reference_genes      // value: genes.tsv, or [] without a reference preparation
    exogenous_features = ch_exogenous_features   // value: exogenous_features.txt, or []
}

//
// [ meta, file ] of an ingestion task with the capture_meta as it was given
//
def ingested(ch) {
    return ch.map { meta, item -> [ meta.findAll { key, _value -> key != 'ingest' }, item ] }
}

//
// One item, the files of a channel of [ meta, file ] as a list sorted by name, wrapped so that
// combine() keeps it a list
//
def sortedFiles(ch) {
    return ch.map { _meta, item -> item }.toSortedList { a, b -> a.name <=> b.name }.map { files -> [ files ] }
}

//
// The stage notebooks of assets/notebooks/: the tier whose image renders each one (sc_core:
// magic-py-sc-core), the module keys of the bundles it reads (null: every bundle of the analysis)
// and the figure code it imports beside the two shared files
//
def notebookStages() {
    return [
        [ stage: '00_summary',     tier: 'sc_core', reads: null,              code: [] ],
        [ stage: '10_qc_doublets', tier: 'sc_core', reads: [ 'qc_doublets' ], code: [ 'magic_sc_qc_plots.py' ] ]
    ]
}

//
// The stages of a run that has the bundles with these module keys
//
def renderedStages(stages, keys) {
    return stages.findAll { page -> page.reads == null ? !keys.isEmpty() : page.reads.every { key -> key in keys } }
}

//
// The menus of the report's navigation bar as the conventions file has them: [ [ label, stages ], ... ]
//
def conventionsMenus(conventions) {
    def content = new org.yaml.snakeyaml.Yaml().load(conventions.text)
    return content.menus.collect { menu -> [ label: menu.label.toString(), stages: menu.stages.collect { stage -> stage.toString() } ] }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
