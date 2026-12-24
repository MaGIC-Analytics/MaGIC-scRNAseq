/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { DEMUX_OR_MERGE_SAMPLES } from '../subworkflows/local/demux_or_merge_samples'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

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
    multiqc_config
    multiqc_logo
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    log.info "magic/scrnaseq ${workflow.manifest.version}: no analysis step exists in this version yet, so the run ends after the start-up checks and MultiQC."

    // ======================================================================== ENTRY A: FASTQ
    // Reference preparation, read QC, the contaminant screen and quantification (Cell Ranger,
    // STARsolo, split-pipe) take ch_captures and fill the per-capture channels below.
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
    // MODULE: MultiQC. Files: the collated versions and the workflow summary. Configs: the
    // pipeline's, then --multiqc_config, so a file given there overrides the pipeline's.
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
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'multiqc'],
                [ multiqc_branding ] + files,
                multiqc_configs,
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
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
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
