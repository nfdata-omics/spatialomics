process SC_PREPROCESS_PCA {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/../environment.yml"
    container 'docker.io/nfdata/muon-sc_rnaseq:v1.0.3'

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*', arity: '1')
    val color
    val(grouping_keys)
    val(excluded_grouping_columns)

    output:
    tuple val(meta), path("${meta.id}.pca.h5ad"), emit: h5ad
    tuple val(meta), path("${meta.id}.pca.pdf"), emit: plot
    tuple val(meta), path("${meta.id}.pca_variance.pdf"), emit: variance_plot
    tuple val(meta), path("${meta.id}.pca_scores.txt"), emit: scores
    tuple val(meta), path("multiqc/${meta.id}.pca_scores.txt"), emit: multiqc_scores
    tuple val(meta), path("${meta.id}.pca_explained_variance.txt"), emit: explained_variance
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/muon-sc_rnaseq:v1.0.3'),
        emit: versions_container, topic: versions

    script:
    def args = task.ext.args ?: ''
    def shell_quote = { value -> "'${value.toString().replace("'", "'\"'\"'")}'" }
    def grouping_args = grouping_keys
        .collect { column -> "--multiqc-grouping-key=${shell_quote.call(column)}" }
        .join(' ')
    def exclusion_args = excluded_grouping_columns
        .collect { column -> "--multiqc-excluded-column=${shell_quote.call(column)}" }
        .join(' ')
    """
    NUMBA_CACHE_DIR=\$(mktemp -d "\$PWD/.numba-cache.XXXXXX")
    export NUMBA_CACHE_DIR
    export MPLCONFIGDIR=/tmp
    export XDG_CONFIG_HOME=/tmp

    mkdir -p multiqc
    sc_preprocess.py pca \\
        ${args} \\
        --input "${h5ad}" \\
        --output "${meta.id}.pca.h5ad" \\
        --color=${shell_quote.call(color)} \\
        ${grouping_args} \\
        ${exclusion_args} \\
        --plot "${meta.id}.pca.pdf" \\
        --variance-plot "${meta.id}.pca_variance.pdf" \\
        --scores "${meta.id}.pca_scores.txt" \\
        --multiqc-scores "multiqc/${meta.id}.pca_scores.txt" \\
        --explained-variance "${meta.id}.pca_explained_variance.txt"
    """

    stub:
    """
    mkdir -p multiqc
    touch "${meta.id}.pca.h5ad" "${meta.id}.pca.pdf" "${meta.id}.pca_variance.pdf" "${meta.id}.pca_scores.txt" "${meta.id}.pca_explained_variance.txt" "multiqc/${meta.id}.pca_scores.txt"
    """
}
