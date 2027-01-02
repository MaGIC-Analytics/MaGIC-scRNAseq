#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    magic/scrnaseq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/MaGIC-Analytics/MaGIC-scRNAseq
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SCRNASEQ                } from './workflows/scrnaseq'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { referenceInputs         } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { resolvedQcMetrics       } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { resolveSpecies          } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'
include { starsoloWhitelists      } from './subworkflows/local/utils_nfcore_scrnaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMETER TYPES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Types only: the defaults stay in nextflow.config. Under the strict syntax parser a value
    given on the command line arrives as text (`--skip_kraken false` would be the truthy
    string 'false'); Nextflow converts it to the type declared here, and a value that cannot
    be converted stops the run at start-up with a message naming the parameter. Every
    boolean, integer and number parameter of nextflow_schema.json is listed (Float for the
    schema type number; Integer? and Float? where the default is null); `help` (boolean or string) is left
    out on purpose.
*/

params {
    // Reference
    skip_gtf_filter: Boolean
    save_reference: Boolean

    // Contaminant screen
    skip_kraken: Boolean
    kraken_subsample_n: Integer
    bracken_read_length: Integer

    // Ambient RNA and surface protein
    cellbender_fpr: Float
    cellbender_epochs: Integer
    cellbender_use_called_cells: Boolean

    // Doublets and cell QC
    qc_nmads: Float
    qc_min_genes: Integer?
    qc_min_counts: Integer?
    qc_max_mito: Float?
    qc_max_ribo: Float?
    qc_max_hb: Float?
    min_cells_per_sample: Integer

    // Integration and clustering
    n_top_hvgs: Integer
    exclude_exogenous_hvg: Boolean
    exclude_cc_mito_hvg: Boolean
    combat_max_cells: Integer
    scib_max_cells: Integer
    primary_resolution: Float
    skip_integration: Boolean

    // Composition and pseudobulk
    comp_min_replicates: Integer
    pb_min_cells: Integer
    de_min_replicates: Integer
    de_alpha: Float
    de_lfc: Float
    pathway_ora_min_degs: Integer
    run_gsva: Boolean
    run_string_ppi: Boolean
    run_pb_wgcna: Boolean

    // Downstream modules
    run_programs: Boolean
    score_hallmark: Boolean
    run_ccc: Boolean
    run_velocity: Boolean
    run_cnv: Boolean
    run_dandelion: Boolean

    // Publishing and determinism
    seed: Integer
    use_gpu: Boolean
    save_bam: Boolean
    save_align_intermeds: Boolean
    save_qc_files: Boolean
    skip_report: Boolean

    // Boilerplate options
    monochrome_logs: Boolean
    help_full: Boolean
    show_hidden: Boolean
    version: Boolean
    validate_params: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow MAGIC_SCRNASEQ {

    take:
    captures // channel: FASTQ entry, one item per capture: [ capture_meta, [ library, ... ] ]
    matrices // channel: matrix entry, one item per capture: [ capture_meta, matrix_row ]
    h5ad     // channel: .h5ad entry, at most one item: [ meta, h5ad, vdj_h5mu | [], prot_h5ad | [] ]

    main:

    //
    // WORKFLOW: Run pipeline
    //
    SCRNASEQ (
        captures,
        matrices,
        h5ad,
        referenceInputs(params),
        params.input ? true : false,
        [ skip_kraken: params.skip_kraken, bracken_level: params.bracken_level, bracken_read_length: params.bracken_read_length ],
        starsoloWhitelists(params),
        params.multiqc_config,
        params.multiqc_logo,
        params.outdir,
        [
            id: params.analysis_id,
            species: resolveSpecies(params),
            ambient_method: params.ambient_method,
            create_bam: params.run_velocity || params.save_bam,
            skip_report: params.skip_report,
            assay_type: params.assay_type,
            entry_mode: params.input ? 'fastq' : (params.input_matrices ? 'matrices' : 'h5ad'),
            qc_metrics: resolvedQcMetrics(params)
        ],
    )
    emit:
    multiqc_report = SCRNASEQ.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks: parameter validation, the input tables, their
    // normalisation and every start-up check, before any task is submitted
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.help,
        params.help_full,
        params.show_hidden,
        params
    )

    //
    // WORKFLOW: Run main workflow
    //
    MAGIC_SCRNASEQ (
        PIPELINE_INITIALISATION.out.captures,
        PIPELINE_INITIALISATION.out.matrices,
        PIPELINE_INITIALISATION.out.h5ad
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.monochrome_logs,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
