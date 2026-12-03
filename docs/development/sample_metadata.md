# Sample metadata

## Scope

Annotate the ROI pseudobulk dataset and the Bin2Cell cell-level H5ADs with
sample-level attributes. Attributes can describe the sample (for example,
`tissue`) or its patient (for example, `patient_id`). Samples from the same
patient repeat the relevant values on their own rows. SpatialData and the
external Cell2location reference are outside the annotation scope.

## Input and matching

- Accept an optional `--sample_metadata` CSV or TSV. The first header is
  `sample_id`, matching `sample` in the pipeline samplesheet. Require unique,
  non-empty sample IDs and unique, non-empty column names.
- Match IDs as text, preserving leading zeros. Read the remaining columns as
  free-form text and treat empty fields as missing values. A row with all
  attributes missing still satisfies coverage.
- When the sheet is provided, require a row for every distinct spatial sample
  in the run, including samples without ROIs or Bin2Cell output. Report missing
  IDs as an input error and ignore metadata rows for samples outside the run.
  Without the sheet, both dataset branches run without this annotation.

## Dataset annotation

- Use the sheet's `sample_id` solely as the join key. Add the matched values
  from the remaining columns to `obs` when creating the ROI pseudobulk and
  Bin2Cell datasets. Preserve observation identities, order, counts, and
  existing annotations, including the pseudobulk's native `obs["sample_id"]`.
- Prefix every imported attribute name with `metadata_`, for example
  `metadata_tissue`. Reserve this prefix for sample metadata. Encode `%` as
  `%25` and `/` as `%2F` so distinct names remain distinct in H5AD.
- Carry all annotations through to the combined pseudobulk H5AD, the ROI
  annotation TSV, the PCA H5AD, and the published PCA scores. The fields are
  descriptive. Existing QC, normalization, model settings, and PCA colouring
  retain their defaults.
- Replace the legacy top-level GeoJSON `sample_metadata` mechanism with this
  sheet. Import ROI geometry and feature properties, including QuPath
  classification, as before. [ROI pseudobulk](roi_pseudobulk.md#qupath-project-image-metadata)

## MultiQC PCA scores

Apply the same filter to existing `obs` columns and imported columns in the
MultiQC-specific scores file. Keep observation IDs and PCA coordinates for
plotted ROIs. Use the remaining columns as candidate grouping variables.

- Keep Boolean and categorical columns, including text that represents a
  small set of recurring labels. Exclude ROI identifiers and numeric
  measurements. Treat numeric-looking text as a measurement for this filter,
  except for known grouping keys such as `sample_id` and `metadata_patient_id`.
- As an initial default, require 2 to 20 distinct non-missing values among
  the plotted observations. Exclude free-text columns whose observed values
  are all distinct. Count only observed values as categories. Apply the filter
  only to the MultiQC export.

## Cache behaviour and acceptance

Resolve sheet coverage against the spatial samplesheet and pass only the
matched annotations to the dataset branches. Keep the metadata file and its
values out of the inputs of Space Ranger, spatial QC, Cell2location,
segmentation, ROI import, SpatialData assembly, ROI aggregation, and Bin2Cell
aggregation. A shared AnnData annotation task receives the matching row.

Changing a sample's values under `-resume` may rerun its annotation tasks and
affected downstream outputs. It must reuse cached tasks in the upstream
branches listed above, given otherwise identical inputs and configuration.
Editing values in an unused row must leave dataset tasks reusable. Verify
coverage, repeated patient values across distinct tissues, prefixed names
alongside native fields, and the filtered MultiQC export alongside the resume
check.
