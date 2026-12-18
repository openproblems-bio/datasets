# LaminDB scripts

`annotate_artifacts.py` annotates dataset artifacts in LaminDB with everything the OpenProblems website shows about a dataset: a schema with every slot of its file format in `src/api`, the ontology terms in `obs`, the `dataset_*` metadata, where each item of the dataset comes from, the structure of the store, cell counts per category, processing parameters, the modality and the references. The `repr` feature holds what printing the AnnData, MuData or SpatialData object shows, built from the metadata of the store without loading its data. For AnnData and MuData, its keys follow the consolidated metadata of the store, as the libraries print them, or for a store without it the order in which zarr would consolidate them; SpatialData sorts them itself.

What the `uns` entries (the `attrs` of a SpatialData store) become (see `src/utils/dataset_metadata.py` for the fields):

- Entries with a fixed vocabulary are labels (`ULabel`s) of a type, so datasets can be filtered on them: `dataset_license` (type `License`), `dataset_data_access` (`Data access`), `dataset_cell_filtering` (`Cell filtering`), `dataset_schema_version` (`Schema version`), every `<item>_source` (`Item source`), every `<item>_method` (`Annotation method`) and, for a SpatialData store, `ground_truth_level` (`Ground truth level`: `rich`, `moderate` or `none`). The sources and methods get the descriptions of `SOURCES` and `METHODS`. A value outside a fixed vocabulary fails the annotation; licences and schema versions get a label for each value that occurs.
- Lists, such as `dataset_reference`, `dataset_source_id` and `annotation_columns`, are lists; everything else, such as the URLs, `dataset_source_version`, the genome reference and `<item>_source_description`, is text.
- `dataset_organism`, `dataset_assay` and `dataset_tissue` and their `_ontology_term_id` are text, as they can be `mixed`. The ontology terms are linked from the `obs` columns, which must not contain `mixed`.
- The names of the `annotation_columns` depend on the dataset, so their `<column>_source`, `<column>_method` and `<column>_source_description` are one feature, `annotation_column_provenance` (`{column: {source, method, source_description}}`), with the distinct sources and methods as labels in `annotation_column_sources` and `annotation_column_methods`.
- Each value of `dataset_reference` is linked as a `Reference`: a DOI directly (named after the DOI, with `https://doi.org/<doi>` as URL), a BibTeX entry by its title, with its key as abbreviation and its `url`. An existing reference with that DOI or key is reused. Any other value, such as the key of an entry in `common/library.bib` in a dataset of before v0.2.1, is reported and not linked.

A feature that exists in the instance with another dtype than the file format now needs, such as a `dataset_organism` that was a list, stops the annotation with an error, rather than mixing values of both.

Run it after anything that published datasets, be it a Nextflow run or a script. Its dependencies are listed in the script, so `uv` installs them:

```bash
# everything a run created
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --run <run uid>

# the latest version of every artifact under a key prefix
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --key-prefix datasets/scrnaseq/

# specific artifacts, with a file format other than the one derived from the key
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --artifact <uid> --spec src/api/file_scrnaseq_raw.yaml
```

The file format of an artifact follows from the end of its key (`raw.anndata.zarr` is a raw dataset, `dataset.anndata.zarr` a common dataset, `raw.mudata.zarr` and `dataset.mudata.zarr` their multimodal counterparts, `raw.spatialdata.zarr` and `dataset.spatialdata.zarr` their spatial ones) and the modality from its start (`datasets/scrnaseq/...`, or `scrnaseq/...` for datasets published before the `datasets/` prefix); `--spec` and `--modality` override them. Add `--dry-run` to see what would be annotated. An artifact whose store has dataset metadata of another version than `src/utils/dataset_metadata.py` describes is not annotated but listed as one to rebuild. An artifact that fails does not stop the others; the script exits with an error at the end, listing what it did not annotate.

For AnnData and SpatialData stores, only metadata, `obs`, `var` and `uns` (and the attrs of a SpatialData store) are read, straight from where an artifact is stored, so this works for datasets of any size. MuData stores are annotated per modality, but lamindb 2.12 loads them into memory to validate them, so a large multimodal dataset needs the memory to hold it. Artifacts that already have the schema of their file format are skipped, unless you pass `--force`; those annotated before the `repr` feature existed only get their `repr` (`--dry-run` lists them as "repr only").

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

The flags of [`src/utils/spatial_ground_truth.py`](../../src/utils/spatial_ground_truth.py) are stored as features, so datasets with little ground truth stand out: `has_cell_types`, `has_cell_type_ontology`, `has_cell_segmentation`, `has_nucleus_segmentation`, `has_transcripts`, `has_transcript_assignment`, `has_spatial_domains`, `has_he_image` and `has_morphology_image` say whether the dataset has the item, whoever made it; `ground_truth` lists the annotations that people made or verified (method `manual` or `both`), as labels of the type `Ground truth` (the annotation items of `ITEMS`, such as `cell_type` or `cell_segmentation`), so datasets can be filtered on them; `observation_unit` is `cell` or `spot`. They are computed from the inventory that `spatialdata_utils.inventory()` lists, built here from the metadata of the store. The `ground_truth_level` comes from the attrs, as a label. Next to them come `n_transcripts`, the size of each image (`image_shapes`, the shape of its full resolution) and the summary of the table, as for AnnData datasets.
