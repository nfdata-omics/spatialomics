process COLLECT_QC {
    tag "all samples"
    label 'process_single'

    container 'docker.io/nfdata/plotly:v6.5.2'

    input:
    path annotated_obs_files
    path metrics_files
    val min_counts
    val min_genes
    val max_mt

    output:
    path "qc_distributions.html", emit: distributions
    path "qc_metrics.csv",  emit: metrics
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/plotly:v6.5.2'), emit: versions_container, topic: versions

    script:
    """
    export NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}
    export XDG_CONFIG_HOME=\${TMPDIR:-/tmp}

    cat << END_SCRIPT > collect_qc.py
${file("${moduleDir}/collect_qc.py").text}
END_SCRIPT

    python3 collect_qc.py \
        --qc-metrics ${metrics_files.join(" ")} \
        --annotated-obs ${annotated_obs_files.join(" ")} \
        --min-counts "${min_counts}" \
        --min-genes "${min_genes}" \
        --max-mt "${max_mt}"
    """

    stub:
    """
    touch qc_distributions.html qc_metrics.csv
    """
}
