/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                      } from '../modules/nf-core/fastqc/main'
include { MULTIQC                     } from '../modules/nf-core/multiqc/main'
include { SPACERANGER_COUNT           } from '../modules/nf-core/spaceranger/count/main'
include { COLLECT_SPACERANGER_METRICS } from '../modules/local/collect_spaceranger_metrics/main'
include { SPACERANGER_TO_ZARR         } from '../modules/local/spaceranger_to_zarr/main'
include { UNTAR as UNTAR_SPACERANGER_OUTS } from '../modules/nf-core/untar/main'
include { SPATIAL_QUALITY_CONTROL     } from '../modules/local/spatial_quality_control/main'
include { SPATIAL_QC_PLOTS            } from '../modules/local/spatial_qc_plots/main'
include { COLLECT_QC                  } from '../modules/local/collect_qc/main'
include { CELL2LOCATION_REFERENCE     } from '../modules/local/cell2location/reference/main'
include { CELL2LOCATION_DECONVOLUTION } from '../modules/local/cell2location/deconvolution/main'
include { CELL2LOCATION_REINSERT      } from '../modules/local/cell2location/reinsert/main'
include { CELL2LOCATION_PLOTS         } from '../modules/local/cell2location/plots/main'
include { CZI_TO_SPACERANGER_TIFF     } from '../modules/local/czi_to_spaceranger_tiff/main'
include { PREPARE_SEGMENTATION_IMAGE  } from '../modules/local/prepare_segmentation_image/main'
include { EXTRACT_VISIUM_REGION       } from '../modules/local/extract_visium_region/main'
include { IMPORT_ROI_ANNOTATIONS      } from '../modules/local/import_roi_annotations/main'
include { ROI_PSEUDOBULK             } from '../modules/local/roi_pseudobulk/aggregate/main'
include { COMBINE_ROI_PSEUDOBULK     } from '../modules/local/roi_pseudobulk/combine/main'
include { CELLPOSE_SEGMENTATION       } from '../modules/local/cellpose_segmentation/main'
include { SKIMAGE_WATERSHED_SEGMENTATION } from '../modules/local/skimage_watershed_segmentation/main'
include { SPATIALDATA_AUGMENT_WITH_SEGMENTATION } from '../modules/local/spatialdata_augment_with_segmentation/main'
include { EXTRACT_FINAL_SPATIALDATA   } from '../modules/local/extract_final_spatialdata/main'
include { SPATIAL_IMAGE_REPORTS       } from '../modules/local/spatial_image_reports/main'
include { ASSEMBLE_SPATIAL_MULTIQC    } from '../modules/local/assemble_spatial_multiqc/main'
include { PLOT_PCA                    } from '../modules/local/plot_pca/main'
include { BIN2CELL                    } from '../modules/local/bin2cell/main'
include { ANNOTATE_ANNDATA as ANNOTATE_ROI_PSEUDOBULK; ANNOTATE_ANNDATA as ANNOTATE_BIN2CELL } from '../modules/local/annotate_anndata/main'

include { PREPARE_FASTQ          } from '../subworkflows/local/prepare_fastq'
include { PSEUDOBULK_PREPROCESS  } from '../subworkflows/local/pseudobulk_preprocess'

include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_spatialomics_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SPATIALOMICS {

    take:
    ch_samplesheet        // channel: samplesheet read in from --input
    ch_spaceranger_outs   // channel: spaceranger output paths read in from --input
    ch_roi_annotations    // channel: optional per-sample ROI GeoJSON files
    ch_sample_metadata    // channel: [sample ID, sample-level annotations]
    ch_spaceranger_index  // value channel: prepared Space Ranger index
    ch_reference_versions // channel: software versions from reference preparation
    ch_probeset           // value channel: path(probeset) (optional)
    ch_single_cell_reference // value channel: optional single-cell reference AnnData
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    multiqc_extra_content
    outdir

    main:

    def ch_versions = ch_reference_versions
    def ch_multiqc_files = channel.empty()
    def ch_deconvolution_multiqc_plots = channel.empty()

    // Keep plot settings out of the metadata hashed by analytical tasks.
    ch_crop_areas = ch_samplesheet.mix(ch_spaceranger_outs)
        .filter { meta, _input -> meta.image }
        .map { meta, _input -> [meta.id, meta.crop_areas ?: ''] }

    // Pre-computed Space Ranger inputs may be supplied either as an existing
    // outs directory or as a .tar.gz archive (including a remote URL). Extract
    // archives once and expose the same [meta, directory] tuple downstream.
    ch_spaceranger_outs
        .map { meta, outs -> [meta - [crop_areas: meta.crop_areas], outs] }
        .branch { _meta, spaceranger_outs ->
            archive: spaceranger_outs.name.toLowerCase().endsWith('.tar.gz')
            directory: true
        }
        .set { ch_spaceranger_inputs }

    UNTAR_SPACERANGER_OUTS (
        ch_spaceranger_inputs.archive
    )

    UNTAR_SPACERANGER_OUTS.out.untar
        .mix(ch_spaceranger_inputs.directory)
        .set { ch_prepared_spaceranger_outs }

    //
    // SUBWORKFLOW: Prepare FastQ files
    //
    PREPARE_FASTQ (
        ch_samplesheet.map { meta, reads -> [meta - [crop_areas: meta.crop_areas], reads] }
    )
    ch_reads = PREPARE_FASTQ.out.reads
    ch_versions = ch_versions.mix(PREPARE_FASTQ.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(PREPARE_FASTQ.out.multiqc_files)

    // Space Ranger does not accept CZI directly. Convert CZI images once and reuse the
    // resulting full-resolution RGB BigTIFF throughout the rest of the workflow.
    ch_images_to_prepare = ch_reads.map { meta, _fastq -> [["id": meta.id], meta.image] }
    // Also prepare images supplied with pre-computed Space Ranger outputs for
    // capture-area extraction and any other image-dependent downstream processing.
    ch_images_to_prepare = ch_images_to_prepare.mix(
        ch_prepared_spaceranger_outs.map { meta, _out -> [["id": meta.id], meta.image] }
    )

    // Select only CZI images for conversion to Space Ranger-compatible TIFF, and pass through any other image formats unchanged
    ch_images_to_prepare
        .branch { _meta, image ->
            czi: image && image.toString().toLowerCase().endsWith('.czi')
            passthrough: true
        }
        .set { ch_images_by_format }

    CZI_TO_SPACERANGER_TIFF(
        ch_images_by_format.czi
    )

    CZI_TO_SPACERANGER_TIFF.out.tiff
        .mix(ch_images_by_format.passthrough)
        .set { ch_prepared_microscopy_images }

    ch_reads
        .map { meta, fastq -> [["id": meta.id], meta, fastq] }
        .join(ch_prepared_microscopy_images)
        .multiMap { sample_meta, meta, fastq, image ->
            reads: [ sample_meta, fastq ]
            slide_and_img: [ sample_meta, image, meta.slide, meta.area, meta.cytaimage, meta.darkimage, meta.colorizedimage, meta.alignment, meta.slidefile ]
        }
        .set { ch_reads_with_meta }

    //
    // MODULE: Align and quantify with Space Ranger
    //
    SPACERANGER_COUNT(
        ch_reads_with_meta.reads,
        ch_reads_with_meta.slide_and_img,
        ch_spaceranger_index,
        ch_probeset
    )
    ch_versions = ch_versions.mix(SPACERANGER_COUNT.out.versions)

    // Collect Space Ranger output paths for downstream processing
    SPACERANGER_COUNT.out.outs
        .mix(ch_prepared_spaceranger_outs) // Add prepared Space Ranger outputs provided via --input
        .set { ch_all_spaceranger_outs }

    //
    // MODULE: Collect Space Ranger metrics across samples
    //
    COLLECT_SPACERANGER_METRICS (
        ch_all_spaceranger_outs
            .collect{ _meta, folder -> folder }
    )
    ch_versions = ch_versions.mix(COLLECT_SPACERANGER_METRICS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(COLLECT_SPACERANGER_METRICS.out.metrics)

    //
    // MODULE: Convert Space Ranger output to Zarr and compress it
    //
    SPACERANGER_TO_ZARR (
        ch_all_spaceranger_outs,
        "True"
    )
    ch_versions = ch_versions.mix(SPACERANGER_TO_ZARR.out.versions.first())

    //
    // MODULE: Spatial quality control
    //
    SPATIAL_QUALITY_CONTROL (
        SPACERANGER_TO_ZARR.out.archive,
        params.bin_analysis_bin_size,
        params.bin_analysis_min_counts,
        params.bin_analysis_min_genes,
        params.bin_analysis_max_mt
    )
    ch_versions = ch_versions.mix(SPATIAL_QUALITY_CONTROL.out.versions.first())

    SPATIAL_QC_PLOTS (
        SPATIAL_QUALITY_CONTROL.out.archive,
        params.bin_analysis_bin_size
    )
    ch_versions = ch_versions.mix(SPATIAL_QC_PLOTS.out.versions.first())

    COLLECT_QC (
        SPATIAL_QUALITY_CONTROL.out.annotated_obs.collect{ _meta, path -> path },
        SPATIAL_QUALITY_CONTROL.out.metrics.collect{ _meta, path -> path },
        params.bin_analysis_min_counts,
        params.bin_analysis_min_genes,
        params.bin_analysis_max_mt
    )
    ch_versions = ch_versions.mix(COLLECT_QC.out.versions.first())

    ch_multiqc_files = ch_multiqc_files.mix(COLLECT_QC.out.metrics)
    ch_multiqc_files = ch_multiqc_files.mix(COLLECT_QC.out.distributions)

    // Use the QC-annotated SpatialData as the canonical input for downstream
    // transformations. If a single-cell reference is provided, replace it with
    // the deconvolved SpatialData; otherwise keep the QC output unchanged.
    if ( params.single_cell_reference_h5ad ) {
        //
        // MODULE: Train the Cell2location reference model once per pipeline run
        //
        CELL2LOCATION_REFERENCE (
            ch_single_cell_reference.map { h5ad -> [["id": h5ad.simpleName], h5ad] },
            params.single_cell_reference_cell_type_key,
            params.single_cell_reference_batch_key,
            params.single_cell_reference_counts_layer,
            params.single_cell_reference_gene_key
        )

        // Convert the single signatures output to a value channel so that the same
        // reference can be reused by every spatial sample.
        CELL2LOCATION_REFERENCE.out.signatures
            .map { _meta, signatures -> signatures }
            .first()
            .set { ch_cell2location_signatures }

        // Canonically order the sample/SpatialData pairs before concatenation so
        // seeded minibatching and task hashes remain reproducible.
        SPATIAL_QUALITY_CONTROL.out.archive
            .toSortedList { left, right -> left[0].id <=> right[0].id }
            .map { samples ->
                [
                    samples.collect { entry -> entry[0].id },
                    samples.collect { entry -> entry[1] }
                ]
            }
            .set { ch_cell2location_sample_set }

        //
        // MODULE: Train one joint spatial model and export one posterior per sample
        //
        CELL2LOCATION_DECONVOLUTION (
            ch_cell2location_sample_set,
            ch_cell2location_signatures
        )

        // Reinsert all posterior results in one lightweight task and then restore
        // the per-sample [meta, archive] tuples by sample ID.
        CELL2LOCATION_REINSERT (
            ch_cell2location_sample_set,
            CELL2LOCATION_DECONVOLUTION.out.posteriors,
            CELL2LOCATION_DECONVOLUTION.out.manifest,
            CELL2LOCATION_DECONVOLUTION.out.training_history,
            CELL2LOCATION_DECONVOLUTION.out.diagnostics
        )

        CELL2LOCATION_REINSERT.out.archive
            .flatten()
            .map { archive ->
                [archive.name.replaceFirst(/_cell2location\.zarr\.tar$/, ''), archive]
            }
            .join(
                SPATIAL_QUALITY_CONTROL.out.archive.map { meta, _archive -> [meta.id, meta] },
                failOnDuplicate: true,
                failOnMismatch: true
            )
            .map { _sample_id, archive, meta -> [meta, archive] }
            .set { ch_cell2location_archive }

        // Generate complete per-sample result plots and MultiQC inputs.
        CELL2LOCATION_PLOTS (
            ch_cell2location_archive,
            params.bin_analysis_bin_size,
            params.cell2location_abundance_statistic,
            params.cell2location_uncertainty_min_abundance,
            params.cell2location_multiqc_cell_types ?: ''
        )

        ch_deconvolution_multiqc_plots = CELL2LOCATION_PLOTS.out.mqc_plot
        ch_multiqc_files = ch_multiqc_files.mix(
            CELL2LOCATION_PLOTS.out.composition_mqc.map { _meta, path -> path }
        )
        ch_multiqc_files = ch_multiqc_files.mix(
            CELL2LOCATION_PLOTS.out.summary_mqc.map { _meta, path -> path }
        )

        ch_analysis_archive = ch_cell2location_archive
    } else {
        ch_analysis_archive = SPATIAL_QUALITY_CONTROL.out.archive
    }

    //
    // MODULE: Extract the full-resolution Visium capture area from the RGB microscopy image
    //

    ch_microscopy_images = ch_prepared_microscopy_images
        .filter { _meta, image -> image }

    SPACERANGER_TO_ZARR.out.archive
        .map { meta, archive -> [["id": meta.id], archive] }
        .join(ch_microscopy_images)
        .set { ch_extract_visium_region_inputs }

    EXTRACT_VISIUM_REGION (
        ch_extract_visium_region_inputs,
        params.zarr_downsample_factor,
        params.capture_area_image_padding,
        params.capture_area_image_downsample_factor
    )
    ch_versions = ch_versions.mix(EXTRACT_VISIUM_REGION.out.versions.first())

    // Import optional ROI annotations without adding their paths to the shared sample metadata.
    ch_analysis_archive
        .map { meta, archive -> [meta.id, meta, archive] }
        .join(ch_roi_annotations.map { meta, annotations -> [meta.id, meta, annotations] })
        .join(EXTRACT_VISIUM_REGION.out.bounds.map { meta, bounds -> [meta.id, bounds] })
        .join(EXTRACT_VISIUM_REGION.out.crop.map { meta, crop -> [meta.id, crop] })
        .map { _id, meta, archive, annotation_meta, annotations, bounds, crop ->
            [meta + annotation_meta, archive, annotations, bounds, crop]
        }
        .set { ch_import_roi_annotations_inputs }

    IMPORT_ROI_ANNOTATIONS (
        ch_import_roi_annotations_inputs
    )

    ROI_PSEUDOBULK(
        IMPORT_ROI_ANNOTATIONS.out.archive,
        params.roi_pseudobulk_bin_size
    )
    ch_roi_pseudobulk = ROI_PSEUDOBULK.out.h5ad
    if (params.sample_metadata) {
        ANNOTATE_ROI_PSEUDOBULK(
            ch_roi_pseudobulk
                .map { meta, h5ad -> [meta.id, meta, h5ad] }
                .join(ch_sample_metadata)
                .map { _id, meta, h5ad, attrs -> [meta, h5ad, attrs] }
        )
        ch_roi_pseudobulk = ANNOTATE_ROI_PSEUDOBULK.out.h5ad
    }
    COMBINE_ROI_PSEUDOBULK(ch_roi_pseudobulk.collect(sort: true) { _meta, h5ad -> h5ad })

    // Downstream analysis of the pseudobulk dataset
    PSEUDOBULK_PREPROCESS(
        COMBINE_ROI_PSEUDOBULK.out.h5ad.map { h5ad -> [["id": "pseudobulk"], h5ad] },
        params.roi_pseudobulk_min_counts,
        channel.value(""),
        "classification_name",
        ['sample_id', 'metadata_patient_id', 'classification_name', 'slide', 'area', 'roi_status'],
        ['roi_id', 'obs_id']
    )
    PLOT_PCA(
        PSEUDOBULK_PREPROCESS.out.multiqc_scores
            .join(PSEUDOBULK_PREPROCESS.out.explained_variance, failOnDuplicate: true, failOnMismatch: true)
    )
    ch_multiqc_files = ch_multiqc_files.mix(PSEUDOBULK_PREPROCESS.out.multiqc_outcomes.map { _meta, path -> path })
        .mix(PSEUDOBULK_PREPROCESS.out.multiqc_table.map { _meta, path -> path })
        .mix(PLOT_PCA.out.html.map { _meta, path -> path })

    ch_analysis_archive
        .map { meta, archive -> [meta.id, meta, archive] }
        .join(
            IMPORT_ROI_ANNOTATIONS.out.archive.map { meta, archive -> [meta.id, archive] },
            remainder: true
        )
        .map { _id, meta, input_archive, annotated_archive = null ->
            [meta, annotated_archive ?: input_archive]
        }
        .set { ch_archive_before_microscopy }

    // Prepare the native-resolution grayscale image once for SpatialData and
    // for the segmentation consumers that use it.
    PREPARE_SEGMENTATION_IMAGE (
        ch_microscopy_images
    )

    if ( params.skip_segmentation ) {
        ch_segmentation_masks = channel.empty()
    } else if ( params.segmentation_method == 'cellpose' ) {
        PREPARE_SEGMENTATION_IMAGE.out.tiff
            .join(EXTRACT_VISIUM_REGION.out.bounds, failOnMismatch: true)
            .set { ch_cellpose_inputs }

        CELLPOSE_SEGMENTATION (
            ch_cellpose_inputs
        )
        ch_versions = ch_versions.mix(CELLPOSE_SEGMENTATION.out.versions.first())
        ch_segmentation_masks = CELLPOSE_SEGMENTATION.out.mask
    } else if ( params.segmentation_method == 'skimage_watershed' ) {
        // Watershed needs the colour image for H&E deconvolution.
        ch_microscopy_images
            .join(EXTRACT_VISIUM_REGION.out.bounds, failOnMismatch: true)
            .set { ch_skimage_watershed_inputs }

        SKIMAGE_WATERSHED_SEGMENTATION (
            ch_skimage_watershed_inputs
        )
        ch_segmentation_masks = SKIMAGE_WATERSHED_SEGMENTATION.out.mask
    } else {
        error "Unsupported segmentation method '${params.segmentation_method}'. Use 'cellpose' or 'skimage_watershed'."
    }

    // Pair each selected archive with the prepared grayscale TIFF or the
    // samplesheet's empty image value. Preserve the sample metadata.
    ch_assembly_microscopy = PREPARE_SEGMENTATION_IMAGE.out.tiff.mix(
        ch_prepared_microscopy_images.filter { _meta, image -> !image }
    )
    ch_archive_before_microscopy
        .map { meta, archive -> [meta.id, meta, archive] }
        .join(
            ch_assembly_microscopy.map { meta, image -> [meta.id, image] },
            failOnDuplicate: true,
            failOnMismatch: true
        )
        .branch { id, meta, archive, image ->
            with_he: image
                return [id, meta, archive, image]
            without_he: true
                return [meta, archive]
        }
        .set { ch_archive_by_image }

    if ( params.skip_segmentation ) {
        ch_assembly_inputs = ch_archive_by_image.with_he.map { _id, meta, archive, image ->
            [meta, archive, image, []]
        }
    } else {
        ch_assembly_inputs = ch_archive_by_image.with_he
            .join(
                ch_segmentation_masks.map { meta, mask -> [meta.id, mask] },
                failOnDuplicate: true,
                failOnMismatch: true
            )
            .map { _id, meta, archive, image, mask -> [meta, archive, image, [mask]] }
    }

    SPATIALDATA_AUGMENT_WITH_SEGMENTATION (
        ch_assembly_inputs,
        params.zarr_downsample_factor,
        params.microscopy_preview_max_dimension,
        2048
    )

    EXTRACT_FINAL_SPATIALDATA(ch_archive_by_image.without_he)

    ch_final_zarr = SPATIALDATA_AUGMENT_WITH_SEGMENTATION.out.zarr.mix(EXTRACT_FINAL_SPATIALDATA.out.zarr)

    SPATIALDATA_AUGMENT_WITH_SEGMENTATION.out.zarr
        .map { meta, zarr -> [meta.id, meta, zarr] }
        .join(ch_crop_areas, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, meta, zarr, crop_areas -> [meta, zarr, crop_areas] }
        .set { ch_spatial_image_reports_inputs }

    SPATIAL_IMAGE_REPORTS (
        ch_spatial_image_reports_inputs,
        params.bin_analysis_bin_size,
        params.zarr_downsample_factor,
        2048,
        !params.skip_segmentation
    )

    //
    // MODULE: Assemble the available per-sample spatial plots for MultiQC
    //

    SPATIAL_QC_PLOTS.out.mqc_plot
        .mix(SPATIAL_IMAGE_REPORTS.out.registration_plot)
        .mix(SPATIAL_IMAGE_REPORTS.out.crop_segmentation_plot)
        .mix(IMPORT_ROI_ANNOTATIONS.out.roi_plot)
        .mix(ch_deconvolution_multiqc_plots)
        .map { meta, plot -> [meta.id, meta, plot] }
        .groupTuple(by: 0)
        .map { _id, metadata, plots -> [metadata.first(), plots] }
        .set { ch_spatial_multiqc_inputs }

    ASSEMBLE_SPATIAL_MULTIQC (
        ch_spatial_multiqc_inputs
    )
    ch_multiqc_files = ch_multiqc_files.mix(ASSEMBLE_SPATIAL_MULTIQC.out.html.collect{ _meta, path -> path })
    ch_multiqc_files = ch_multiqc_files.mix(SPATIAL_IMAGE_REPORTS.out.segmentation_stats.collect{ _meta, paths -> paths })

    //
    // MODULE: Aggregate Visium HD bins into cell-level AnnData with Bin2Cell
    //

    if ( params.skip_segmentation || params.skip_bin2cell ) {
        ch_bin2cell_inputs = channel.empty()
    } else {
        ch_all_spaceranger_outs
            .map { meta, outs -> [["id": meta.id], outs] }
            .join(ch_segmentation_masks)
            .join(PREPARE_SEGMENTATION_IMAGE.out.tiff)
            .set { ch_bin2cell_inputs }
    }

    BIN2CELL (
        ch_bin2cell_inputs,
        params.bin2cell_bin_size,
        params.bin2cell_volume_ratio
    )
    if (params.sample_metadata) {
        ANNOTATE_BIN2CELL(
            BIN2CELL.out.h5ad
                .map { meta, h5ad -> [meta.id, meta, h5ad] }
                .join(ch_sample_metadata)
                .map { _id, meta, h5ad, attrs -> [meta, h5ad, attrs] }
        )
    }
    ch_versions = ch_versions.mix(BIN2CELL.out.versions.first())
    ch_multiqc_files = ch_multiqc_files.mix(BIN2CELL.out.summary.collect{ _meta, path -> path })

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

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'spatialomics_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    def multiqc_configs = [
        file(multiqc_config ?: "${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
    ]
    if (!multiqc_config && !multiqc_extra_content) {
        multiqc_configs.add(file("${projectDir}/assets/multiqc_compact.yml", checkIfExists: true))
    }
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'spatialomics'],
                files,
                multiqc_configs,
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    multiqc_report    = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    final_spatialdata = ch_final_zarr                           // channel: [ val(meta), path(zarr) ]
    roi_pseudobulk    = ch_roi_pseudobulk.map { _meta, h5ad -> h5ad }.mix(COMBINE_ROI_PSEUDOBULK.out.h5ad)
    versions          = ch_versions                                                   // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
