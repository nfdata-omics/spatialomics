process ANNOTATE_ANNDATA {
    tag "$meta.id"
    label 'process_medium'
    container 'docker.io/nfdata/spatialdata:v0.7.2'

    input:
    tuple val(meta), path(h5ad, stageAs: 'input/*', arity: '1'), val(annotations)

    output:
    tuple val(meta), path("${h5ad.fileName.fileName}"), emit: h5ad
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'),
        emit: versions_container, topic: versions

    script:
    def attributes = groovy.json.JsonOutput.toJson(annotations)
    def input_name = h5ad.toString().replace("'", "'\"'\"'")
    def output_name = h5ad.fileName.fileName.toString().replace("'", "'\"'\"'")
    """
    cat << 'END_ANNOTATIONS' > annotations.json
${attributes}
END_ANNOTATIONS

    python3 - '${input_name}' '${output_name}' << 'PYTHON'
import json
from pathlib import Path
import shutil
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd

source, output = sys.argv[1:]
annotations = json.loads(Path("annotations.json").read_text(encoding="utf-8"))
shutil.copyfile(source, output)

if annotations:
    # Rewrite only obs. Large matrices and other H5AD elements stay on disk.
    with h5py.File(output, "r+") as data, ad.settings.override(allow_write_nullable_strings=True):
        obs = ad.io.read_elem(data["obs"])
        for name, value in annotations.items():
            # Escape HDF5 path separators without conflating them with literal %2F.
            column = "metadata_" + name.replace("%", "%25").replace("/", "%2F")
            if column in obs or column == obs.index.name:
                raise ValueError(f"AnnData already uses reserved metadata name {column!r}")
            categories = pd.Index([] if value is None else [value], dtype=object)
            obs[column] = pd.Categorical.from_codes(
                np.full(len(obs), -1 if value is None else 0, dtype=np.int8), categories=categories
            )
        ad.io.write_elem(data, "obs", obs)
PYTHON
    """

    stub:
    """
    touch "${h5ad.fileName.fileName}"
    """
}
