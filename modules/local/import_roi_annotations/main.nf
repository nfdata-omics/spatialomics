process IMPORT_ROI_ANNOTATIONS {
    tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    tuple val(meta), path(zarr_archive), path(roi_annotations), path(bounds), path(capture_area_image)

    output:
    tuple val(meta), path("*_roi_annotations.zarr.tar"), emit: archive
    tuple val(meta), path("*_roi_annotations_mqc.png"), emit: roi_plot
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'),
        emit: versions_container, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}
    export XDG_CONFIG_HOME=\${TMPDIR:-/tmp}
    input_zarr=\$(zarr_archive extract "${meta.id}" "${zarr_archive}")
    export XDG_CACHE_HOME=\${TMPDIR:-/tmp}/.cache
    mkdir -p "\$XDG_CACHE_HOME/fontconfig"

    cat << 'END_SCRIPT' > import_roi_annotations.py
${file("${moduleDir}/import_roi_annotations.py").text}
END_SCRIPT

    python3 import_roi_annotations.py \
        --input-zarr "\$input_zarr" \
        --sample-name "${prefix}" \
        --sample-id "${meta.id}" \
        --roi-annotations "${roi_annotations}" \
        --bounds "${bounds}" \
        --capture-area-image "${capture_area_image}" \
        --output-zarr "${prefix}_roi_annotations.zarr" \
        --output-plot "${prefix}_roi_annotations_mqc.png"

    zarr_archive pack "${meta.id}" "${prefix}_roi_annotations.zarr" "${prefix}_roi_annotations.zarr.tar"
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    zarr_archive extract "${meta.id}" "${zarr_archive}" > /dev/null
    mkdir -p "${prefix}_roi_annotations.zarr"
    zarr_archive pack "${meta.id}" "${prefix}_roi_annotations.zarr" "${prefix}_roi_annotations.zarr.tar"
    touch "${prefix}_roi_annotations_mqc.png"
    """
}
