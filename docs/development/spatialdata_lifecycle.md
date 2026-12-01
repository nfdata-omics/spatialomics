# SpatialData lifecycle

## Objective and scope

Define how a per-sample SpatialData object is created, transformed, selected and
published across the pipeline. This specification records shared invariants for
all modules that read or write SpatialData, including serialization settings
that may otherwise appear to be local implementation details.

Feature-specific element contracts remain in their dedicated specifications:

- [`cell2location_deconvolution.md`](cell2location_deconvolution.md);
- [`roi_annotation_exchange.md`](roi_annotation_exchange.md).

Relevant implementation files are:

- [`workflows/spatialomics.nf`](../../workflows/spatialomics.nf);
- [`main.nf`](../../main.nf);
- [`modules/local/spaceranger_to_zarr/`](../../modules/local/spaceranger_to_zarr/);
- [`modules/local/spatial_quality_control/`](../../modules/local/spatial_quality_control/);
- [`modules/local/cell2location/deconvolution/`](../../modules/local/cell2location/deconvolution/);
- [`modules/local/cell2location/reinsert/`](../../modules/local/cell2location/reinsert/);
- [`modules/local/spatialdata_augment_with_segmentation/`](../../modules/local/spatialdata_augment_with_segmentation/);
- [`modules/local/extract_final_spatialdata/`](../../modules/local/extract_final_spatialdata/);
- [`modules/local/import_roi_annotations/`](../../modules/local/import_roi_annotations/).

## Lifecycle and canonical selection

The final assembly and reporting contracts are specified in
[Final SpatialData assembly and spatial reporting](spatialdata_assembly_and_reporting.md).

Each sample has one logical SpatialData lineage. Transformations write distinct
Zarr stores. The diagram shows the storage contract:

```text
Space Ranger output
        |
        v
raw SpatialData (.zarr.tar.gz) -------------> count/<sample>.zarr.tar.gz
        |
        v
QC-annotated SpatialData (.zarr.tar)
        |
        +--> Cell2location SpatialData (.zarr.tar), when a reference is supplied
        |              |
        +--------------+
                       v
        ROI annotation augmentation (.zarr.tar), when supplied
                       |
                       v
        assemble with H&E and any mask, or extract selected archive without H&E
                       |
                       v
        final SpatialData directory in workDir, then standard publication
```

The canonical object at each decision point is the most advanced successful
version available for that sample:

1. `SPACERANGER_TO_ZARR` creates the raw SpatialData from Space Ranger output,
   including the registered CytAssist image when Space Ranger provides both the
   image and complete transformation matrices, and stores its projected
   footprint. It also stores the oriented capture-area polygon derived from the
   complete 16 µm position grid.
2. `SPATIAL_QUALITY_CONTROL` creates the mandatory QC-annotated version used by
   downstream analyses.
3. `CELL2LOCATION_DECONVOLUTION` trains one joint spatial model when a single-cell
   reference is supplied, and `CELL2LOCATION_REINSERT` creates the deconvolved
   per-sample SpatialData versions. Without a reference, the QC versions continue
   unchanged.
4. `IMPORT_ROI_ANNOTATIONS` augments the QC or Cell2location version for
   samples with a matching GeoJSON, capture-area crop and coordinate TSV.
   Unannotated samples retain the preceding version.
5. `SPATIALDATA_AUGMENT_WITH_SEGMENTATION` writes the final version for
   samples with a samplesheet H&E, adding the native-resolution microscopy
   and its reduced preview. It adds segmentation labels when a mask is
   generated. For samples without a samplesheet H&E, a terminal task extracts
   the preceding version and declares the directory as its output.
6. The workflow publishes exactly the selected final version.

Optional branches are associated by sample ID. Channel emission order must
never be used to associate SpatialData versions with samples.

`EXTRACT_VISIUM_REGION` reads the raw SpatialData because it only needs the
original Visium geometry and runs independently of downstream analytical
branches. `BIN2CELL` currently produces separate cell-level outputs and does not
modify the final SpatialData lineage.

ROI aggregation reads the annotated SpatialData before microscopy augmentation.
The segmentation backend produces masks independently of ROI import and
pseudobulk. Final assembly consumes the selected Zarr, the prepared microscopy
image and any generated mask. Reporting reads the resulting Zarr as an
immutable input.

## Storage and publication contract

With local scratch enabled, archive transport reduces inode use on the shared
Nextflow `workDir` by retaining one archive per intermediate SpatialData version. Each store can
contain thousands of chunk and metadata files. The archive is a transport and
cache artifact that preserves the complete directory, including hidden Zarr
metadata, its top-level name and the original chunk layout. Each task exposes
the extracted directory to SpatialData for the duration of its local use.

### Raw SpatialData

`SPACERANGER_TO_ZARR` creates `<sample>.zarr.tar.gz` in the task's execution
directory. The same archive feeds QC and capture-area extraction and is published under
`count/` for completeness and long-term recovery. This replaces the existing
`TAR_RAW` pass over a directory retained in `workDir`. Registered image layers
continue to use the transformations produced by Space Ranger through
`spatialdata_io`.

### Intermediate SpatialData

QC, Cell2location reinsertion and ROI import emit one uncompressed `.zarr.tar`
per sample. These archives follow the usual Nextflow work and cache lifecycle.
The workflow passes `[meta, archive]` between per-sample steps and selects the
canonical archive by sample ID. Associated CSV files, plots and reports retain
their existing publication rules. The archives themselves stay internal.

The user controls `scratch` through the Nextflow execution configuration.
Tasks extract input archives and write intermediate stores in their execution
directory, then pack complete stores before success. With node-local scratch,
Nextflow stages out the declared outputs and cleans the task scratch directory
at completion. When tasks execute in `workDir`, temporary Zarr directories may
remain there. Extraction and packing failures identify the affected sample and
archive or store.

### Final SpatialData

The selected final object is a declared directory output in `workDir`. With H&E,
it is produced by `SPATIALDATA_AUGMENT_WITH_SEGMENTATION`, with or without a
segmentation mask. Without H&E, `EXTRACT_FINAL_SPATIALDATA` produces it from
the selected archive. Both branches return `[meta, directory]` to the existing
workflow output block, which publishes:

```text
spatialdata/<sample>_spatialdata.zarr/
```

The directory can be opened directly by SpatialData. Image reporting uses the
same final directory as a read-only input for H&E samples, including the
geometries stored during ingestion. With local scratch,
the inode budget includes one unpacked store per sample in `workDir` and any
published copy on the same quota. The final assembly produces no separate archive.

Publication does not establish ownership of intermediate work directories.
Deleting the Nextflow work directory or cache can prevent `-resume` from reusing
intermediate SpatialData even when a published final copy still exists.

### Implementation notes

| Task                                                                 | Archive handling                                                                                                                                                                                                                |
| -------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `SPACERANGER_TO_ZARR`                                                | Create the raw gzip archive. Move `count/` publication from `TAR_RAW` to the new archive output in `conf/modules.config`.                                                                                                       |
| `SPATIAL_QUALITY_CONTROL`                                            | Open the raw archive and emit the QC archive alongside the existing QC outputs.                                                                                                                                                 |
| `EXTRACT_VISIUM_REGION`, `SPATIAL_QC_PLOTS`                          | Open the raw and QC archives, respectively. Their outputs retain the existing contracts.                                                                                                                                        |
| `CELL2LOCATION_DECONVOLUTION`, `CELL2LOCATION_REINSERT`              | Consume the same canonically ordered QC sample set. Retain the sample ID to path association through each manifest. Reinsertion emits a per-sample archive. Update the suffix used to join its results back to sample metadata. |
| `CELL2LOCATION_PLOTS`, `ROI_PSEUDOBULK`                              | Open the Cell2location and ROI archives, respectively. Preserve the extracted ROI store's basename for element lookup and provenance.                                                                                           |
| `IMPORT_ROI_ANNOTATIONS`                                             | Open the selected QC or Cell2location archive and emit the ROI archive. Samples without an ROI augmentation keep their preceding archive.                                                                                       |
| `SPATIALDATA_AUGMENT_WITH_SEGMENTATION`, `EXTRACT_FINAL_SPATIALDATA` | Materialize the final directory for the H&E and no-H&E branches, respectively.                                                                                                                                                  |

The two joint Cell2location tasks extract one sample at a time. Deconvolution
removes the store once the data required by the joint model have been copied
into memory. Reinsertion retains the input until `SpatialData.write()` finishes
because inherited elements may still be read lazily. It archives the new store
and removes both extracted input and output directories before processing the
next sample. The joint model, its ordering and the posterior-to-sample
association are unchanged.

The archive operations require `tar` on the task's `PATH` and `gzip` for the raw
`.zarr.tar.gz`. The user confirmed the following in local Docker containers:

| Image                                                            | Observed tools                   |
| ---------------------------------------------------------------- | -------------------------------- |
| `docker.io/nfdata/spatialdata:v0.7.2`                            | GNU tar 1.34 and `/usr/bin/gzip` |
| `docker.io/nfdata/cell2location-cuda:v0.1.5-torch2.8.0-cuda12.9` | GNU tar 1.35 and `/usr/bin/gzip` |

These observations support using the current image tags. Verify access to the
configured local scratch from inside the container with the cluster runtime.

## Mutation and serialization contract

### New output for every transformation

A module that augments SpatialData must:

1. read the Zarr from its declared input;
2. preserve unrelated elements, coordinate systems, tables and metadata;
3. add or replace only the elements defined by that module's contract;
4. write a distinct output Zarr in the task's execution directory;
5. emit the archive or final directory according to the storage contract,
   preserving the original sample identity.

In-place modification of an upstream Zarr is not allowed because it would break
Nextflow task isolation, caching and reproducibility. Rewriting a SpatialData
object may copy substantial data, but this cost is currently accepted to retain
immutable task outputs.

Output replacement inside a task must be explicit. Modules must not silently
overwrite a pre-existing analytical element unless overwrite behaviour is part
of their public contract.

### AnnData nullable strings

Calling `SpatialData.write()` serializes the complete object, including AnnData
tables that a module did not modify. A writer that only adds an image, label or
shape can therefore fail while rewriting a pre-existing table.

With the AnnData version used by the pipeline containers, Pandas nullable string
indices or columns require explicit opt-in before writing:

```python
import anndata

anndata.settings.allow_write_nullable_strings = True
sdata.write(output_zarr)
```

The setting is a process-local serialization requirement. It does not change
the analytical values or justify casting indices and columns to another dtype.
An error such as the following is therefore a writer configuration problem, not
evidence that the reported table or ROI element is scientifically invalid:

```text
RuntimeError: anndata.settings.allow_write_nullable_strings is False
Error raised while writing key '_index' ... to /tables/<table>/obs
```

Every custom Python module that calls `SpatialData.write()` on an object that
may contain AnnData tables should enable this setting immediately before the
write. This includes late augmentation modules because they rewrite all tables
inherited from earlier lifecycle stages.

### Coordinate systems and element identity

Writers must preserve existing coordinate systems and transformations. New
spatial elements must declare their transformation to the intended sample
coordinate system explicitly. Element names must be stable and collisions must
be handled deliberately; silently renaming an element would change the public
data contract.

Tables must retain row identity and alignment when new columns or matrices are
added. Filtering for an analysis must not silently remove rows from the
canonical table unless that behaviour is explicitly specified. Sample IDs in
element names, coordinate systems, channel metadata and published filenames
must remain consistent.

## Caching and optional augmentation

Downstream-only inputs must not be inserted into the shared sample `meta` map.
They should travel in independently keyed channels so adding an optional input
does not invalidate upstream SpatialData tasks under `-resume`.

An optional augmentation follows this pattern:

1. join its required inputs by sample ID;
2. run only for samples with a complete input set;
3. join its output back to the preceding canonical SpatialData channel with
   `remainder: true`;
4. select the augmented output when present and the preceding object otherwise.

Missing required inputs for an explicitly requested augmentation should produce
an actionable error. They must not silently turn the requested analysis into a
pass-through. Empty optional-input channels must still allow all unaffected
samples to reach final publication.

## Current implementation status

### Implemented

- archive transport for raw, QC, Cell2location and ROI SpatialData, with
  terminal extraction for samples without H&E;
- raw conversion from Space Ranger and archival publication, including
  the oriented capture area and conditional registered CytAssist import with
  its projected footprint;
- mandatory QC annotation as the downstream baseline;
- optional Cell2location replacement of the QC version;
- optional segmentation and microscopy augmentation with keyed fallback;
- optional ROI augmentation with keyed fallback;
- unpacked final Zarr publication through the workflow output block;
- explicit nullable-string write opt-in in segmentation/microscopy augmentation;
- explicit nullable-string write opt-in in ROI annotation import.

### Known consistency gaps

- `SPATIAL_QUALITY_CONTROL` and `CELL2LOCATION_REINSERT` call
  `SpatialData.write()` without explicitly enabling
  `anndata.settings.allow_write_nullable_strings`. A local Docker end-to-end run
  completed both stages successfully on 2026-11-04, including reinsertion of the
  Cell2location results. This validates the observed mock-dataset dtypes, but not
  every possible input dtype; an explicit shared writer invariant may still be
  preferable if nullable strings are introduced by other datasets.
- `SPACERANGER_TO_ZARR` also writes SpatialData without the explicit setting.
  Its object originates directly from `spatialdata_io`, so its exact AnnData
  dtypes and compatibility should be checked separately.
- ROI import currently uses inner joins for its required crop and bounds inputs.
  A requested annotation without a matching export contract can therefore be
  omitted instead of producing the required actionable error.
- The pipeline does not currently perform a lightweight reopen check after each
  Zarr write. Successful completion of `write()` is the present persistence
  check.

## Verification status

The raw, QC, Cell2location and segmentation lifecycle has been exercised during
pipeline development. Final publication as an unpacked Zarr directory has been
implemented and syntactically checked.

The user initially reported a nullable-string serialization failure in
`IMPORT_ROI_ANNOTATIONS`. After enabling the AnnData opt-in used by the existing
segmentation writer, a complete mock-dataset pipeline run successfully wrote
and published the ROI-augmented final Zarr. The result and MultiQC integration
were reported as satisfactory.

For archive transport, Nextflow lint and module metadata checks passed.
A local synthetic check with SpatialData 0.7.2 reopened an extracted raw
archive, reading its image, table and coordinate transformation. It also
verified that joint reinsertion of two synthetic posteriors preserved the
sample associations and removed the extracted stores between samples. These
checks ran outside Nextflow. A mixed pipeline run, resume and cluster scratch
placement still require validation.

### Acceptance criteria for archive transport

- An archive round trip preserves the original store name, hidden metadata and
  readable SpatialData elements, tables and coordinate transforms.
- A mixed run selects the correct final object by sample ID for H&E with a
  mask, H&E without a mask and samples without H&E. When enabled, ROI and
  Cell2location results remain associated with the correct sample and survive
  through publication. Include a multi-sample case for Cell2location.
- For a fresh run with node-local scratch enabled, the shared `workDir` retains
  archives for intermediate versions and one unpacked final store per sample.
  Verify scratch placement with the cluster runtime and confirm that the
  Cell2location loops release each sample's directories before extracting the
  next sample.
- The raw archive and final directory keep their public paths. An unchanged
  `-resume` reuses the retained archive and directory outputs through the normal
  Nextflow cache. The existing plots, tables and reports keep their public
  paths and contents.
- Update module metadata and stubs to reflect the archive inputs and outputs.
  Where an archive is extracted by a downstream stub, the producer stub emits
  an extractable archive with the expected top-level directory.

## Future validation

- Confirm that every lifecycle stage can write and reopen representative
  SpatialData containing nullable string indices and columns.
- Decide whether the nullable-string opt-in should remain explicit in every
  writer or be enforced through a small shared repository convention without
  obscuring the write operation.
- Add focused validation that the selected final Zarr contains the expected
  elements from every enabled upstream augmentation.
- Measure the storage and I/O cost of full-object rewrites before considering
  incremental or in-place SpatialData APIs; any alternative must preserve task
  isolation and resumability.
