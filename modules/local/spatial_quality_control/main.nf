process SPATIAL_QUALITY_CONTROL {
    tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    tuple val(meta), path(zarr_archive)
    val resolution
    val min_counts
    val min_genes
    val max_mt

    output:
    path "versions.yml",                             emit: versions
    tuple val(meta), path("*_qc.zarr.tar"),           emit: archive
    tuple val(meta), path("*_qc_annotated_obs.csv"), emit: annotated_obs
    tuple val(meta), path("*_qc_metrics.csv"),       emit: metrics

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}
    export XDG_CONFIG_HOME=\${TMPDIR:-/tmp}
    export XDG_CACHE_HOME=\${TMPDIR:-/tmp}/.cache
    mkdir -p "\$XDG_CACHE_HOME/fontconfig"
    input_zarr=\$(zarr_archive extract "${meta.id}" "${zarr_archive}")

    cat << END_SCRIPT > spatial_quality_control.py
${file("${moduleDir}/spatial_quality_control.py").text}
END_SCRIPT

    python3 spatial_quality_control.py \
        --zarr "\$input_zarr" \
        --output-zarr "${prefix}_${resolution}_qc.zarr" \
        --sample "${prefix}" \
        --resolution "${resolution}" \
        --min-counts "${min_counts}" \
        --min-genes "${min_genes}" \
        --max-mt "${max_mt}"

    zarr_archive pack "${meta.id}" "${prefix}_${resolution}_qc.zarr" "${prefix}_${resolution}_qc.zarr.tar"

    python3 spatial_quality_control.py \
        --versions-dict "${task.process}" > versions.yml
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}
    export XDG_CONFIG_HOME=\${TMPDIR:-/tmp}
    export XDG_CACHE_HOME=\${TMPDIR:-/tmp}/.cache
    mkdir -p "\$XDG_CACHE_HOME/fontconfig"
    zarr_archive extract "${meta.id}" "${zarr_archive}" > /dev/null

    cat << END_SCRIPT > spatial_quality_control.py
${file("${moduleDir}/spatial_quality_control.py").text}
END_SCRIPT

    mkdir -p "${prefix}_${resolution}_qc.zarr"
    touch ${prefix}_qc_annotated_obs.csv
    touch ${prefix}_qc_metrics.csv
    zarr_archive pack "${meta.id}" "${prefix}_${resolution}_qc.zarr" "${prefix}_${resolution}_qc.zarr.tar"
    python3 spatial_quality_control.py \
        --versions-dict "${task.process}" > versions.yml
    """
}
