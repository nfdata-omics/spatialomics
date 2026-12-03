process COLLECT_SPACERANGER_METRICS {
    tag "all samples"
    label 'process_single'

    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    path "outs_*"

    output:
    path "spaceranger_metrics.csv",  emit: metrics
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'), emit: versions_container, topic: versions

    script:
    """
    #!/usr/bin/env python3

    import glob
    import pandas as pd

    input_files = glob.glob("outs_*/metrics_summary.csv")

    dfs = []
    for file in input_files:
        df = pd.read_csv(file)
        dfs.append(df)

    # Concatenate all DataFrames
    combined = pd.concat(dfs, ignore_index=True)

    # Save to a single CSV file
    combined.to_csv("spaceranger_metrics.csv", index=False)
    """

    stub:
    """
    touch spaceranger_metrics.csv
    """
}
