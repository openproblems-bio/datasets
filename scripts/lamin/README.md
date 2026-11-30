# LaminDB scripts

`annotate_artifacts.py` annotates dataset artifacts in LaminDB with everything the OpenProblems website shows about a dataset: a schema with every slot of its file format in `src/api`, the ontology terms in `obs`, the `dataset_*` metadata, the structure of the store, cell counts per category, processing parameters, the modality and references with their DOI. The `repr` feature holds what printing the AnnData, MuData or SpatialData object shows, built from the metadata of the store without loading its data. For AnnData and MuData, its keys follow the consolidated metadata of the store, as the libraries print them, or for a store without it the order in which zarr would consolidate them; SpatialData sorts them itself.

Run it after anything that published datasets, be it a Nextflow run or a script. Its dependencies are listed in the script, so `uv` installs them:

```bash
# everything a run created
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --run <run uid>

# the latest version of every artifact under a key prefix
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --key-prefix scrnaseq/

# specific artifacts, with a file format other than the one derived from the key
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --artifact <uid> --spec src/api/file_raw.yaml
```

The file format of an artifact follows from the end of its key (`raw.anndata.zarr` is a raw dataset, `dataset.anndata.zarr` a common dataset, `raw.mudata.zarr` and `dataset.mudata.zarr` their multimodal counterparts, `raw.spatialdata.zarr` and `dataset.spatialdata.zarr` their spatial ones) and the modality from its start (`scrnaseq/...`); `--spec` and `--modality` override them. Add `--dry-run` to see what would be annotated.

For AnnData stores, only metadata, `obs`, `var` and `uns` are read, straight from where an artifact is stored, so this works for datasets of any size. MuData stores are annotated per modality, but lamindb 2.12 loads them into memory to validate them, so a large multimodal dataset needs the memory to hold it. Artifacts that already have the schema of their file format are skipped, unless you pass `--force`; those annotated before the `repr` feature existed only get their `repr` (`--dry-run` lists them as "repr only").

## SpatialData

A SpatialData store is annotated without reading its images, labels, transcripts or counts. From where the artifact is stored, the script reads the attrs of the store, the zarr metadata of each element, the `obs`, `var` and `uns` of the table, and the footers of the parquet files of the points and shapes (their columns and number of rows). Given an artifact, lamindb's `SpatialDataCurator` would load the whole store into memory, so the curator gets a SpatialData with only the table's `obs`, `var` and `uns` and the attrs instead, and is tied to the artifact.

The schema of a SpatialData has these slots:

| Slot | Contents | Validated |
|---|---|---|
| `attrs` | dataset metadata and provenance, as the features of `uns` in AnnData datasets | yes |
| `tables:table:obs`, `tables:table:var` | columns of the table, with ontology terms in `obs` | yes |
| `tables:table:layers`, `tables:table:obsm`, ... | the other slots of the table | no |
| `images`, `labels`, `points`, `shapes`, `tables` | the elements of each category | no |
| `points:transcripts`, `shapes:cell_boundaries`, ... | the columns of each points and shapes element | no |
| `coordinate_systems` | the coordinate systems | no |

The flags of [`src/utils/spatial_ground_truth.py`](../../src/utils/spatial_ground_truth.py) are stored as features, so datasets with little ground truth stand out: `has_cell_types`, `has_cell_type_ontology`, `has_cell_segmentation`, `has_nucleus_segmentation`, `has_transcripts`, `has_transcript_assignment`, `has_spatial_domains`, `has_he_image` and `has_morphology_image`, the `observation_unit` (`cell` or `spot`) and the `ground_truth_level` (`rich`, `moderate` or `minimal`). They are computed from the same inventory `spatialdata_utils.inventory()` lists, built from the metadata. Next to them come the provenance in the attrs (`cell_type_source`, `segmentation_source`, ...), `n_transcripts`, the size of each image (`image_shapes`, the shape of its full resolution) and the summary of the table, as for AnnData datasets.
