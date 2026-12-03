process EXTRACT_VISIUM_REGION {
    tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    tuple val(meta), path(zarr_archive), path(microscopy_image)
    val zarr_downsample_factor
    val crop_padding
    val crop_downsample_factor

    output:
    tuple val(meta), path("*_visium_bounds.tsv"), emit: bounds
    tuple val(meta), path("*_visium_capture_area.ome.tif"), emit: crop
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'), emit: versions_container, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}
    export XDG_CONFIG_HOME=\${TMPDIR:-/tmp}
    input_zarr=\$(zarr_archive extract "${meta.id}" "${zarr_archive}")

    cat << 'END_SCRIPT' > extract_visium_region.py
${file("${moduleDir}/extract_visium_region.py").text}
END_SCRIPT

    python3 extract_visium_region.py \\
        --input-zarr "\$input_zarr" \\
        --sample-name "${prefix}" \\
        --microscopy-tif "${microscopy_image}" \\
        --zarr-downsample-factor "${zarr_downsample_factor}" \\
        --crop-padding "${crop_padding}" \\
        --crop-downsample-factor "${crop_downsample_factor}" \\
        --output-bounds "${prefix}_visium_bounds.tsv" \\
        --output-crop "${prefix}_visium_capture_area.ome.tif"
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    zarr_archive extract "${meta.id}" "${zarr_archive}" > /dev/null
    cat << 'END_BOUNDS' > "${prefix}_visium_bounds.tsv"
x0	y0	x1	y1	crop_x0	crop_y0	crop_x1	crop_y1	source_width	source_height	padding	downsample_factor	output_width	output_height	scale_x	scale_y	zarr_downsample_factor
0	0	1	1	0	0	1	1	1	1	${crop_padding}	${crop_downsample_factor}	1	1	1	1	${zarr_downsample_factor}
END_BOUNDS

    touch "${prefix}_visium_capture_area.ome.tif"
    """
}
