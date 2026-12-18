# pca_visium_eva
Dataset for Eva's PCa Visium

## Samples and naming

All sample names are de-identified (`P<n>` patient IDs). `config/sample_sheet.csv` (batches 1–2) and
`config/20240716_sample_sheet.csv` (batch 3, CytAssist TMA slides) list every section, with:

- `sample_name` / `section_name`: the section, used in file names and as the `uns['spatial']` key
  (e.g. `A1_P25`, `PCaP10_C1_P3_C1`)
- `sample_id` / `sample_id_uns`: the tissue sample(s) on the section (e.g. `P25`, `P10-1_P3-1`)
- `zenodo_id`: the matching file stem in the published deposit,
  [10.5281/zenodo.17411292](https://doi.org/10.5281/zenodo.17411292) (`spaceranger_<zenodo_id>.zip`)

## Processed data (`data/processed/anndata_objects`)

One object per section in each of `raw/`, `log_norm/` and `raw_feature_bc_matrix/`.

- `adata.uns['metadata']`: section-level `sample_name`, `sample_id`, `patient_id`, `visium_slide_id`, ...
- `adata.obs['sample_id']` (`raw`, `log_norm`): **per-spot donor label**. For single-sample sections every
  spot carries the section's `sample_id`.

### TMA slides with two donors (batch 3)

Each batch-3 capture area holds cores from two donors:

| section | Visium slide | `obs['sample_id']` levels | Zenodo |
|---|---|---|---|
| `PCaP10_C1_P3_C1` | V53U05-388B | `P10-1`, `P3-1`, `Exclude` | `spaceranger_P10_P3.zip` |
| `PCaP4_C1_P13_C2` | V53U05-388A | `P4-1`, `P13-2`, `Exclude` | `spaceranger_P4_P13.zip` |

Spots were assigned to donors manually in Loupe; `Exclude` marks spots belonging to neither core.
Subset by `obs['sample_id']` (and drop `Exclude`) before any per-donor analysis: clustering in the
`log_norm` objects was run on the whole section and partly separates the two donors.

The Loupe exports are in `data/spot_annotations/<section>_sample_id.csv` (`Barcode,sample_id`). Barcodes
match the spaceranger `outs` (and the Zenodo zips), so these files also give the donor of each spot for
the published data.

## Provenance note

The `deps` paths in the `data/processed/spaceranger_outs`, `data/fastq`, `data/images` and
`data/alignments` imports point at locations in the upstream `visium-counts` / `visium` repositories,
which still use the original (identifiable) sample names. Only the local output paths are de-identified.
