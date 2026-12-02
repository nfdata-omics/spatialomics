process EXTRACT_FINAL_SPATIALDATA {
    tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    tuple val(meta), path(zarr_archive)

    output:
    tuple val(meta), path("*.zarr", type: 'dir', arity: '1'), emit: zarr
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'),
        emit: versions_container, topic: versions

    script:
    """
    zarr_archive extract "${meta.id}" "${zarr_archive}" > /dev/null
    """
}
