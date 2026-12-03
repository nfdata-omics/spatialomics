process PLOT_PCA {
    tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/plotly:v6.5.2'

    input:
    tuple val(meta), path(scores, arity: '1'), path(explained_variance, arity: '1')

    output:
    tuple val(meta), path("${meta.id}_pca_mqc.html"), emit: html
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/plotly:v6.5.2'),
        emit: versions_container, topic: versions

    script:
    """
    cat << 'END_SCRIPT' > plot_pca.py
${file("${moduleDir}/plot_pca.py").text}
END_SCRIPT

    python3 plot_pca.py \\
        --scores "${scores}" \\
        --explained-variance "${explained_variance}" \\
        --output "${meta.id}_pca_mqc.html"
    """

    stub:
    """
    cat << 'END_HTML' > "${meta.id}_pca_mqc.html"
<!--
parent_id: roi_pseudobulk
parent_name: ROI pseudobulk
id: roi_pseudobulk_pca
section_name: PCA
plot_type: html
-->
<p>PCA plot stub.</p>
END_HTML
    """
}
