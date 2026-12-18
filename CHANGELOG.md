# datasets v0.2.2

* BUG FIX: A dataset of dataset metadata version `2.0.0` is valid again when all of its references are DOIs, since version `2.1.0` only changed how a publication without a DOI is given. v0.2.1 refused every dataset of version `2.0.0`, which meant rebuilding all of them, although only `openproblems_neurips2021/bmmc_cite` and `openproblems_neurips2021/bmmc_multiome` had such a reference; those two were rebuilt from v0.2.1. `validation/validate_dataset` and `scripts/lamin/annotate_artifacts.py` accept both versions, and a dataset of `2.0.0` with a key of `common/library.bib` is still refused, for that key.

* MINOR CHANGE: The test resources in `_viash.yaml` are the ones built from v0.2.1, of dataset metadata version `2.1.0`.

# datasets v0.2.1

## Migration

* The dataset metadata is version `2.1.0` (`dataset_schema_version`), since `dataset_reference` changed: a publication without a DOI is given by its BibTeX entry instead of by a key in `common/library.bib` (see below). A dataset of version `2.0.0` does not pass `validation/validate_dataset`, and `scripts/lamin/annotate_artifacts.py` lists it as one to rebuild. Build the test resources and the datasets again from this release. Nothing else in a dataset changes, and only `openproblems_neurips2021/bmmc_cite` and `openproblems_neurips2021/bmmc_multiome` get another `dataset_reference`.

* Read `dataset_reference` as a list of DOIs and BibTeX entries: a value that starts with `@` is an entry, any other value is a DOI. Nothing has to be looked up in `common/library.bib`.

* `src/api/file_raw.yaml` and `src/api/file_common_dataset.yaml` are now `src/api/file_scrnaseq_raw.yaml` and `src/api/file_scrnaseq_dataset.yaml`. Anything that refers to them by path, such as a `__merge__`, needs the new name.

* In LaminDB the schemas `Raw dataset` and `Common dataset` become `Raw scRNA-seq dataset` and `Common scRNA-seq dataset`. The next run of `scripts/lamin/annotate_artifacts.py` renames the existing schemas, which keep their uid, so the datasets that have them stay linked. Until then `--dry-run` lists scRNA-seq datasets that are annotated as ones to annotate, since it compares the names.

## Changes

* MAJOR CHANGE: The file formats of scRNA-seq datasets are named after their modality, like those of multimodal and spatial datasets: `src/api/file_raw.yaml` is now `src/api/file_scrnaseq_raw.yaml` with the label `Raw scRNA-seq dataset` (was `Raw dataset`), and `src/api/file_common_dataset.yaml` is now `src/api/file_scrnaseq_dataset.yaml` with the label `Common scRNA-seq dataset` (was `Common dataset`). The formats themselves are unchanged. `README.md` is generated from `src/api` again (`scripts/create_readme.sh`), so it describes every file format and component type.

* MAJOR CHANGE: A publication without a DOI is given in `dataset_reference` by its complete BibTeX entry, on one line, such as `@misc{key, title = {A title}, year = {2020}}`, instead of by the key of its entry in `common/library.bib`: a dataset says everything about its references itself, and no bibliography in a submodule has to be kept up to date for it. A key alone is no longer a valid value. The entry needs a `title`, has no `doi` (a publication with a DOI is given by its DOI) and no semicolon, at which Viash splits the values of an argument. `dataset_metadata.bibtex_entry` reads an entry, `helpers/audit.py` no longer looks keys up in `common/library.bib`, and `scripts/lamin/annotate_artifacts.py` makes the `Reference` of such a publication from the entry in the dataset. Only `openproblems_neurips2021/bmmc_cite` and `openproblems_neurips2021/bmmc_multiome` had a key (`luecken2021neurips`); their audit files now have the entry, and the datasets have to be loaded again to get it.

* BUG FIX: A launch to production from an annotated release tag registered nothing either: Nextflow matches the tags against the commit it checks out, and an annotated tag points at a tag object instead, so the run had no revision name and nf-lamin fell back to the commit SHA. A launch to production now checks with `git ls-remote` that its tag is on GitHub and lightweight. `v0.2.0` was replaced by a lightweight tag on the same commit.

* BUG FIX: Launches to `openproblems-bio/openproblems` registered nothing. They were launched by `--commit`, which leaves the revision of the Seqera run empty, so nf-lamin recorded the 40-character SHA as the version of the run's transform; LaminDB allows 30 characters, so the transform, the run and its datasets were not registered, while the files were written to storage. A launch to production now needs `--revision` with the tag of a release, such as `v0.2.0`, and refuses `--commit`.

* BUG FIX: The test resource scripts refused to write to production from a release checkout once `.lamin/current_instance` pointed at production, which they need to write there, since that file is tracked. The check for changes now leaves out `.lamin`.

* MINOR CHANGE: The test resources of the components come from the public instance `openproblems-bio/openproblems`, where the test resources of v0.2.0 are stored, instead of `openproblems-bio/openproblems-staging`.

# datasets v0.2.0

* MINOR CHANGE: The components of `openproblems-bio/openproblems` (`utils/decompress_gzip`, which `multimodal/load_openproblems_neurips2021_bmmc` uses) come from its release `v2.1.0` instead of `build/main`, so a release of this repository only refers to Docker images whose tag does not move.

* MAJOR CHANGE: Production is built from a release. The launch scripts take `--revision`, the build branch to launch from (`build/main` by default), and a launch to `openproblems-bio/openproblems` needs a release branch such as `release/0.2.x` besides `--commit`: the Docker images of `build/main` are retagged with every push to `main`, those of a release keep the tag of its version. The test resource scripts only write to production from a checkout of a commit of a release branch without changes.

* MAJOR CHANGE: Full datasets are published under `datasets/<modality>/` (e.g. `datasets/scrnaseq/cellxgene_census/hlca/raw.anndata.zarr`) instead of `<modality>/`, as `openproblems-bio/openproblems` is shared with other repositories. The launch scripts, `process_datasets.py` and the production check for existing keys use the new prefix; `process_datasets.py` only processes raw datasets under it. `scripts/lamin/annotate_artifacts.py` reads the modality from keys with and without the prefix, so datasets already on staging can still be annotated. Test resources stay under `resources_test/datasets/`.

* MAJOR CHANGE: Every dataset records where it comes from (dataset metadata version 2). The dataset store (`uns`, the global `uns` of a MuData store, the `attrs` of a SpatialData store) gains `dataset_license` (an SPDX identifier, `LicenseRef-<name>` for custom terms, or `NOASSERTION` when the source states none) and `dataset_license_url`, `dataset_source_id`, `dataset_source_version`, `dataset_data_access`, `dataset_genome_reference`, `dataset_gene_annotation`, `dataset_gene_panel`, `dataset_cell_filtering` and `dataset_schema_version`. `dataset_url` is required and points to the record of the data, not to the paper. `dataset_reference` holds DOIs, or the key in `common/library.bib` of a publication without one. `dataset_technology` and `dataset_organ`, which no loader wrote, are removed. The file formats in `src/api` describe every field.

* MAJOR CHANGE: `dataset_organism`, `dataset_assay` and `dataset_tissue` (and their `_ontology_term_id`) are derived from the columns of the cell table: the value that all cells share, or `mixed` when they differ, in which case the value of each cell is in `obs`. `obs['organism']` and `obs['organism_ontology_term_id']` are required in every dataset type. `processors/subsample` and `processors/crop_spatial` derive them again from the cells they keep.

* MAJOR CHANGE: Every dataset says who made its counts, batch labels and cell types, and how. `<item>_source` is `author`, `vendor`, `third_party` or `loader`; `<item>_method` (annotations only) is `manual`, `algorithmic`, `both` or `unknown`; `<item>_source_description` names the people or the tool and its version. Other annotated columns are listed in `annotation_columns` and have the same three keys. An annotation is ground truth when its method is `manual` or `both`. For spatial datasets this replaces the `author`/`vendor` source of the earlier format, `ground_truth_level` is now `rich`, `moderate` or `none`, and a dataset without ground truth is valid.

* NEW FUNCTIONALITY: `src/utils/dataset_metadata.py` defines the dataset metadata (fields, vocabularies, licences) and checks it; the specs in `src/api` and the loader arguments (`arguments_dataset_metadata.yaml`, `arguments_dataset_sources.yaml`, `arguments_spatial_sources.yaml`) are generated from it, and a test keeps them in step. `validation/validate_dataset` runs the check on every dataset type, and also fails when a `counts` layer holds anything but non-negative whole numbers.

* NEW FUNCTIONALITY: `scripts/create_resources/audits/<dataset_id>.yaml` records the licence, identifiers and provenance of each dataset, with a quoted sentence and a URL for every claim. The launch scripts and the test resource scripts pass it to the load workflows, and refuse a dataset whose audit is missing or incomplete. `.claude/agents/dataset-auditor.md` is the brief for writing one. An annotation of the source that a loader keeps besides the cell types is a candidate with `keep_as`, the column it is stored in; the launch passes those as `--annotation_columns` with their sources.

* NEW FUNCTIONALITY: The spatial loaders `loaders/spatial/tenx_visium` (Space Ranger outputs), `zenodo` (h5ad files of Visium, DBiT-seq, MERFISH, seqFISH, Slide-seqV2 and Stereo-seq datasets), `zenodo_slidetags` (Slide-tags tarballs) and `allen_brain_cell_atlas_merfish` (the whole mouse brain MERFISH atlas of Zhang et al. 2023) write raw SpatialData stores with dataset metadata version 2, each through a `load_*` workflow that validates and publishes the store. Like the other loaders, they account for every key, column and file of their source. The Allen loader has not run on real data yet.

* NEW FUNCTIONALITY: `scripts/create_resources/{tenx_visium,tenx_xenium,zenodo,zenodo_slidetags,allen_brain_cell_atlas_merfish}.py` launch the 55 spatial datasets into LaminDB under the `datasets/spatial` prefix, and `process_datasets.py` processes them. They replace `tenx_visium.sh`, `zenodo.sh` and `zenodo_slidetags.sh`, which read from and wrote to the private S3 bucket; nothing in the repository refers to that bucket any more. `scripts/create_test_resources/{mouse_brain_coronal,mouse_brain_xenium,slidetags_human_cortex}.py` build the spatial test resources.

* NEW FUNCTIONALITY: The spatial loaders take `--disease` and `--disease_ontology_term_id` (a MONDO term, or `PATO:0000461` for normal), given together or not at all, and write them as constant columns of the table, as they do the tissue; the dataset store has no `dataset_disease`. 18 of the 55 spatial launch entries give them, where a page states the diagnosis of the sample or that it is normal or healthy, with the evidence in `suggested_obs` of the audit file (which can now hold `disease` and `disease_ontology_term_id`): 12 with a disease and 6 normal.

* MINOR CHANGE: `scripts/lamin/annotate_artifacts.py` reads the `dataset_schema_version` of each store before annotating it, and lists a store with dataset metadata of another version (such as the version 1 datasets left on staging) as one to rebuild instead of trying to annotate it; `--dry-run` used to list those as already annotated. An artifact that fails to annotate no longer stops the others: the script lists the artifacts it did not annotate and exits with an error at the end.

* MINOR CHANGE: The spatial launch entries follow what the audits found in the sources. `tenx_visium/visium/mouse_olfactory_bulb` and `human_prostate_cancer` load the Space Ranger 2.0.0 files that their dataset pages list (they loaded the 1.3.0 files, which no page describes any more), and the prostate section is named as the adjacent normal section it is. The Kuppe heart samples are `heart left ventricle` on `Visium Spatial Gene Expression V1`, and the intestinal cancer section is `large intestine`. The DBiT-seq descriptions name the GEO sample and pixel size of each file, and the two 10 µm E11 samples are no longer called whole body. The Slide-seqV2 cerebellum puck is described as the puck of Cable et al. (2022) that it is. The Slide-tags human cortex description no longer gives a donor age that belongs to another run.

* MINOR CHANGE: `loaders/spatial/tenx_xenium` and `load_tenx_xenium` load a Xenium output without annotations (`--input_annotations` and `--cell_type_column` go together or are both left out); such a dataset has `ground_truth_level` `none`.

* MINOR CHANGE: `spatial_ground_truth.flags` reports what a spatial dataset has (`has_cell_types`, `has_cell_segmentation`, ...) apart from what of it is ground truth (`ground_truth`, the annotations that people made or verified), and `scripts/lamin/annotate_artifacts.py` registers both. Before, a `has_*` flag was only true for ground truth.

* MINOR CHANGE: `loaders/spatial/tenx_visium` accounts for every file of the Space Ranger spatial outputs (1.0.0 to 2.1.0): it reads the scale factors, the high-resolution image and the tissue positions, prints why it leaves out each other file (among them `barcode_fluorescence_intensity.csv`, a vendor measurement per spot that the spec has no column for yet, and `cytassist_image.tiff`), and fails on a file it does not know. `loaders/spatial/zenodo` names the channels of a three-channel tissue image `r`, `g`, `b`, as the Visium loader does.

* BUG FIX: The Nextflow module of `loaders/spatial/allen_brain_cell_atlas_merfish` did not compile (`UTF8 string too large`): Viash embeds the script of a component in it as one string, which the JVM limits to 65,535 bytes. The functions of the loader are now in a module next to the script, `abc_merfish.py`, and a test in `src/utils` fails on a component script of more than 45,000 bytes.

* BUG FIX: `loaders/spatial/tenx_xenium` failed after writing its store on a network filesystem, because it could not remove its temporary directory while the labels it had read lazily from `cells.zarr.zip` kept that file open. The spatial loaders that extract or download into a temporary directory (`tenx_xenium`, `tenx_visium`, `zenodo_slidetags` and `allen_brain_cell_atlas_merfish`) now drop what they read from it before removing it, and print what could not be removed instead of failing; such a leftover stays next to the output in the task directory and is not published.

* MINOR CHANGE: `--annotation_columns_source_description` separates its descriptions by `;;` instead of `;`, since a sentence can contain a `;`.

* MINOR CHANGE: The scripts in `scripts/create_test_resources` take `--max-memory`, which caps the memory that the processes of a local run ask for, so that the test resources can be built on a workstation.

* BUG FIX: The OP3 loader stored the log-normalised values of the source as `layers['counts']`. It now takes the counts from `.raw` of the source, and fails when they are not non-negative whole numbers; the Census loader has the same guard. `--perturbation` filtered on a column that the source does not have, and now filters on `sm_name`.

* MINOR CHANGE: The OP3 loader and `load_openproblems_op3` no longer have defaults for the dataset metadata or the dataset id, and lose the unused `--var_feature_name` and `--data_type`. The loader stores Cell Ontology labels in `cell_type` (the authors' labels are kept in `author_cell_type`), the library as `sample_id`, and no longer writes `uns['dataset_version']`. `load_cellxgene_census` records the build date of the Census it read as `dataset_source_version`, and passes on the count filters of the loader.

* MINOR CHANGE: The loaders account for every `obs`, `var`, `uns`, `obsm`, `varm`, `obsp`, `varp` and `layers` key of their source: each is kept or listed with the reason it is dropped (`src/utils/source_keys.py`), so a source that gains a key stops the loader instead of losing the key silently.

* MINOR CHANGE: The NeurIPS 2021 loader stores the donor as `donor_id` and the sample as `sample_id`, adds ontology terms for the assay, tissue, sex, development stage and self-reported ethnicity of the donors (the authors' values are kept as `author_*`), and drops the BMI, blood type and smoking status of the donors. The NeurIPS 2022 loader stores the `hidden` cell types of the private test set as missing values.

* MINOR CHANGE: The scripts in `scripts/create_test_resources` take `--local`, which builds the test resources into `resources_test/common/` without writing to LaminDB. CI runs their helper tests.

* BUG FIX: The scripts in `scripts/create_test_resources` track their run in LaminDB as the script itself again. Since `helpers.start()` starts the tracking, LaminDB took `helpers.py` for the script, so every test resource was recorded as made by one transform.

* BUG FIX: `scripts/lamin/annotate_artifacts.py` gives a file format that changed a new schema. LaminDB returned the existing schema of the same name and kept its slots, so the fields a file format gained were not recorded on its datasets; schemas are now found by their content only, several versions of a file format share a name, and a schema that comes back with other slots than asked for stops the annotation. The metadata whose values are labels (licence, sources, methods) is validated too: LaminDB only checks a categorical against the labels, and the values are text in `uns`, so their features let the curator convert them.

* MINOR CHANGE: `scripts/lamin/annotate_artifacts.py` registers the new metadata: licence, data access, cell filtering, schema version and the source and method of each item as labels that datasets can be filtered on, and references by DOI. It stops when a feature exists in the instance with another type.

* MINOR CHANGE: The launch scripts in `scripts/create_resources` take `--commit <sha>` to launch one commit of `build/main` instead of its latest. A launch into the production instance `openproblems-bio/openproblems` needs it, and is refused when one of its outputs already exists there (nf-lamin overwrites the files of the previous version), unless `--allow-existing` is passed.

* MINOR CHANGE: The helpers, the audit code and the tests of the launch scripts live in `scripts/create_resources/helpers/`, so the scripts directly in `scripts/create_resources` are one per loader.

* MINOR CHANGE: The scripts in `scripts/create_test_resources` no longer hardcode the LaminDB instance. They write to the instance of `LAMIN_INSTANCE` (the staging instance by default; any other needs `ALLOW_INSTANCE=1`), and stop when another instance is connected. `scripts/lamin/instances.py` holds this rule for the launch scripts too.

* MINOR CHANGE: CI runs the pytest suites in `src/utils`, `scripts/create_resources` and `scripts/lamin`, and pins the test workflow of `edaro/viash-actions` to a commit.

* MINOR CHANGE: Bump `common`, so `scripts/sync_resources.sh` can sync the `lamin://` test resources locally.

* MAJOR CHANGE: Remove the openproblems v1 loaders and workflows (`openproblems_v1`, `openproblems_v1_multimodal`, `process_openproblems_v1`, `process_openproblems_v1_multimodal`), their file formats (`file_multimodal_v1_raw`, `file_multimodal_v1_dataset`) and download helper, and the `pancreas` and `scicar_cell_lines` test resource scripts. Published benchmark results that use the v1 datasets remain, and their test resource collections stay available in LaminDB.

* MINOR CHANGE: Bump Viash to 0.9.7.

* MAJOR CHANGE: Split the scRNA-seq workflows into loading and processing. `load_cellxgene_census` and `load_openproblems_op3` (optionally subsample and) write a raw dataset, and `process_scrnaseq` turns any raw dataset into a common dataset with a single normalisation (log CP10k). They replace `process_cellxgene_census` and `process_openproblems_op3`.

* NEW FUNCTIONALITY: `validation/validate_dataset` checks a raw or common dataset against its format in `src/api`. The load and process workflows run it before publishing, so an invalid dataset fails the run.

* MINOR CHANGE: `load_cellxgene_census` requires a dated Census release, since `latest` and `stable` give different datasets over time.

* MAJOR CHANGE: Move to anndata 0.13 (base images v1.3.0), which writes zarr v3 with sharded arrays, so a dataset has far fewer files. `ANNDATA_AUTO_SHARD_ZARR_V3=1` makes the sharding explicit, and the deprecated `ANNDATA_ZARR_WRITE_FORMAT` is dropped. Test resources regenerated.

* BUG FIX: The Census and NeurIPS loaders no longer name the `var` index after the `feature_id` column, which anndata 0.13 refuses to write back after reading. `log_scran_pooling` no longer needs the `anndata` R package, and `atac_tfidf` no longer pins `numpy<2`, which held it on anndata 0.12.

* MINOR CHANGE: Pin BLAS, OpenMP and numba to 4 threads in every Docker image. The PCA (and with it the kNN graph) depended on the number of cores of the machine.

* MAJOR CHANGE: The NeurIPS 2021 and 2022 multimodal datasets are MuData stores (`raw.mudata.zarr`, `dataset.mudata.zarr`) with modalities `rna`, `prot` and `atac`, and the cell metadata once, in the global `obs`. `load_openproblems_neurips2021_bmmc` and `load_openproblems_neurips2022_pbmc` (optionally subsample and) write a raw dataset, and `process_multimodal` normalises each modality, computes an SVD embedding and selects highly variable features. They replace `process_openproblems_neurips2021_bmmc` and `process_openproblems_neurips2022_pbmc`. The file formats `file_multimodal_raw` and `file_multimodal_dataset` are now `mudata_zarr`.

* NEW FUNCTIONALITY: `processors/split_mudata` and `processors/combine_mudata` split a MuData store into one AnnData per modality and back, so the single-modality components can process multimodal datasets. `validate_dataset` gains `--input_multimodal_raw` and `--input_multimodal_dataset`.

* BUG FIX: `processors/subsample` picks `--n_vars` features in each modality separately, so the gene expression of a CITE-seq dataset is no longer cut down to the number of proteins. The NeurIPS 2022 loader uses the Ensembl id as feature name when the source has no gene symbol, as in the Multiome data.

* MAJOR CHANGE: Raw scRNA-seq datasets must have CELLxGENE-style ontology term ids for the assay, cell type, developmental stage, disease, self-reported ethnicity, sex and tissue. The multimodal loaders use a new `file_multimodal_raw` spec, in which these stay optional.

* MAJOR CHANGE: Raw scRNA-seq datasets store the organism per cell in `obs['organism_ontology_term_id']` (required, NCBI Taxonomy) and `obs['organism']`, instead of `uns['dataset_organism']`. The CELLxGENE Census loaders fill it in from `--species` or the source h5ad, and the OP3 loader sets `NCBITaxon:9606`. The NeurIPS multimodal datasets do the same in their global `obs`, and spatial datasets in the `obs` of their table.

* BUG FIX: The loaders store `uns['dataset_reference']` and `uns['dataset_organism']` as lists, as declared in `src/api`, since a dataset can have several references and organisms. The OP3 loader takes both as arguments instead of hardcoding them.

* BUG FIX: `uns['pca_variance']` is declared as an `object` in `file_pca`, since `processors/pca` writes a dict.

* MINOR CHANGE: The OP3 loader adds these ontology term ids, based on its cell type annotation and the donor metadata in GEO.

* MINOR CHANGE: Component tests use the `cxg_mouse_pancreas_atlas` test resources instead of the deprecated `pancreas` ones. Its script now keeps every processing step.

* BUG FIX: `processors/pca` stored the explained variance and the variance ratio under each other's name in `uns['pca_variance']`.

* BUG FIX: `processors/svd` gains a `--seed` argument. Its randomized solver gave a different embedding in every run.

* BUG FIX: `processors/subsample` no longer fails when the `--keep_*` filters leave fewer cells than `--n_obs`.

* MINOR CHANGE: Failed Nextflow processes are no longer ignored, so a failing dataset fails the run.

* MAJOR CHANGE: All loaders, components and workflows write AnnData zarr stores instead of h5ad files, and the file formats in `src/api` are now `anndata_zarr`. Every Docker image sets `ANNDATA_ZARR_WRITE_FORMAT=3`.

* NEW FUNCTIONALITY: `scripts/lamin/annotate_artifacts.py` annotates dataset artifacts (AnnData and MuData stores) in LaminDB with what the OpenProblems website shows about a dataset: a schema with every slot of the `src/api` file format, the ontology terms in `obs`, the `dataset_*` metadata, the structure of the store, cell counts per category, processing parameters, the modality and references with their DOI. Run it after a workflow published datasets; the test resource scripts call it for their artifacts and record the workflow parameters on their run.

* MAJOR CHANGE: Test resources are generated by Python scripts in `scripts/create_test_resources` and stored as one collection per script in the public LaminDB instance `openproblems-bio/openproblems-staging`. CI syncs them with `edaro/viash-actions`. `pancreas.py` replaces `pancreas.sh`.

* MINOR CHANGE: The CELLxGENE immune cell atlas, CELLxGENE mouse pancreas atlas, NeurIPS 2021 bone marrow and sci-CAR cell lines test resources are generated by scripts too. Their subsampling is now seeded, and the CELLxGENE ones no longer pass cell cycle gene symbols as `keep_features`, which never matched their Ensembl gene ids.

* MINOR CHANGE: The NeurIPS 2022 test resources are generated by a script too, from source files now stored in the private LaminDB instance `openproblems-bio/private`. Their descriptions no longer describe the NeurIPS 2021 bone marrow data: they are CD34+ hematopoietic stem and progenitor cells from 4 donors over a 10-day time course.

* MAJOR CHANGE: Remove the `extract_uns_metadata` step and `--output_meta*` outputs from the workflows, as well as the `extract_dataset_info` and `extract_dataset_meta` workflows. Dataset metadata will be stored in LaminDB.

* MINOR CHANGE: Remove the h5ad-only `--output_compression` argument.

* MINOR CHANGE: The openproblems v1 loaders install openproblems v0.8.0 without its pinned 2022-era dependencies and run on `openproblems/base_python:1`, so they write the same zarr format as the other loaders.

* BUG FIX: `processors/subsample` draws with a seeded numpy generator; `--seed` had no effect before.

* BUG FIX: `processors/pca` runs on the features selected by `--input_var_features` (HVGs by default), which it previously ignored. `processors/pca` and `processors/knn` gain a `--seed` argument.

* MINOR CHANGE: Update the `common` submodule, which adds `labels_denbi.config`.

* MINOR CHANGE: Drop the custom `multiple_sep` from the CELLxGENE census loaders and workflow; pass multiple values with `;`.

* MINOR CHANGE: Remove the unused `scripts/run_benchmark` scripts.

* DOCUMENTATION: Cite the published OpenProblems paper.

* BUG FIX: `normalization/l1_sqrt` computes the normalization with scipy instead of the unmaintained `scprep`, which no longer installs.

* BUG FIX: `processors/svd` uses `anndata.read_h5ad()` instead of the removed `anndata.read()`.

* BUG FIX: The openproblems v1 loaders build on Python 3.10 and download without `scprep`'s spoofed user agent, which figshare and GEO refuse.

* MAJOR CHANGE: The scRNA-seq and multimodal resource scripts in `scripts/create_resources` are Python scripts that build the datasets on the de.NBI cluster and publish them to LaminDB with nf-lamin, instead of to `s3://openproblems-data`. `process_datasets.py` processes the latest raw datasets in LaminDB. The v1 resource scripts are removed.

* MINOR CHANGE: The CELLxGENE Census datasets come from the LTS release of 2025-11-08 instead of 2023-07-25, which adds the Human Retina Cell Atlas (missing in the old release) and grows Tabula Sapiens from 483k to 1.1M cells. The Diabetic Kidney Disease dataset only selects the snRNA-seq dataset, the only one of the two in the Census. Test resources regenerated.

* MINOR CHANGE: The Census loader runs on Python 3.12 with pinned `cellxgene-census`, `tiledbsoma`, `anndata` and `scanpy`, with the same anndata as the other components.

* NEW FUNCTIONALITY: OP3 test resources (`scripts/create_test_resources/openproblems_op3.py`).

* BUG FIX: `scripts/lamin/annotate_artifacts.py` accepts `unknown` as cell type, as CELLxGENE does, and can describe dataframes whose index anndata wrote as a nullable string array.

* BUG FIX: `scripts/lamin/annotate_artifacts.py` names the schema of a slot after its features (e.g. `layers: counts, normalized`) instead of after its file format. LaminDB shares one schema between formats and modalities with the same slot, and renamed it to whichever format was annotated last.

* NEW FUNCTIONALITY: `scripts/lamin/annotate_artifacts.py` stores the `repr()` of an AnnData or MuData dataset as the `repr` feature of its artifact, built from the metadata of the store without loading its data. Artifacts annotated earlier only get their `repr`.

* BUG FIX: `scripts/lamin/annotate_artifacts.py` imports `mudata` only to describe a MuData dataset, so the test resource scripts of AnnData datasets, which don't install it, run again.

* MINOR CHANGE: The OP3 loader keeps the counts and the cell and gene metadata only, not the results of the analysis in the GEO h5ad (`.raw`, embeddings, the kNN graph, HTO and protein counts, highly variable genes, clusters, marker genes). Its test runs on a small synthetic h5ad instead of downloading the full dataset.

* MAJOR CHANGE: Spatial datasets are SpatialData zarr stores (`raw.spatialdata.zarr`, `dataset.spatialdata.zarr`) instead of AnnData: an image, the segmentation as labels and polygons, the transcripts and a table of counts per cell or spot, each element in its own units with one transformation to the `global` coordinate system. The `attrs` of the store hold the dataset metadata, `micrometers_per_unit` (the size of one unit of `global`) and where each item comes from (the images, transcripts, nucleus and cell segmentation, assignment of transcripts, positions, counts, cell types and spatial domains): `<item>_source` is `author` (provided or verified by people: the authors of the dataset, or the curators of a vendor) or, for anything but cell types and spatial domains, `vendor` (the output of an automated vendor pipeline, or of the instrument), and `<item>_source_description` says who made it and how. Only cell types, segmentations and spatial domains are ground truth, only when they are from `author`, and a dataset must have at least one of them. A transcript's `cell_id` is the obs name of the cell it is assigned to in the table, or missing when it is not assigned to a cell. A `load_*` workflow per source writes a raw store, which can be cropped to a box, and `process_spatial` processes its table like a scRNA-seq dataset and copies every other element. They replace `process_tenx_visium`, `process_zenodo` and `process_zenodo_slidetags`, which are removed; the spatial scripts in `scripts/create_resources` still call them until their sources get a `load_*` workflow. The spatial components run on `openproblems/base_python_spatial:1`, which adds SpatialData to `base_python`.

* NEW FUNCTIONALITY: `loaders/spatial/tenx_xenium` and `workflows/spatial/load_tenx_xenium` load the output of 10x Xenium Onboard Analysis: the morphology image, the vendor cell and nucleus segmentation, the transcripts with their assignment to cells and the counts per cell. The cell types come from a CSV file with annotations that people provided (`--input_annotations`), since the vendor output has no ground truth, and `--cell_type_source_description` says who made them and how. The other items get a description with the version of the software, unless an argument replaces it. An empty value or `NA` (in any case) in it is missing, and computed clusterings (`leiden`, `louvain`) are refused. The output is a zip, a `.tar.gz` or a directory; one with outlines imported by Xenium Ranger is refused. `processors/crop_spatial` crops a store to a box: the cells and spots whose polygon or label intersects the box, or whose centre lies in it for circles, stay whole in the table; images, labels and transcripts are cut at the box, polygons are kept whole when they intersect it, and transcripts of cells that are not kept lose their `cell_id`. `processors/extract_table` and `processors/replace_table` take the table out of a store as an AnnData and put a processed one back. `validate_dataset` gains `--input_spatial_raw` and `--input_spatial_dataset`, which also check that the sources in the `attrs` match what is in the store, that the dataset has ground truth and that every transcript `cell_id` is a cell of the table.

* NEW FUNCTIONALITY: `loaders/spatial/vannan2025_annotations` and `workflows/spatial/load_vannan2025_xenium` load one sample of the Xenium lung data of Vannan et al. (2025, GEO GSE250346): the cell types of the authors come from the Seurat object in GEO, the rest from `load_tenx_xenium`.

* MINOR CHANGE: On a gene panel smaller than the number of highly variable genes `process_spatial` selects (1000), every gene is selected.

* MINOR CHANGE: Remove the Visium mouse brain test resources (`scripts/create_test_resources/mouse_brain_coronal.py`), which have no annotations. The Xenium human lung ones (`scripts/create_test_resources/vannan2025_lung_xenium.py`) replace them.

# datasets v0.1.0

* Port dataset loaders and processors from `openproblems-bio/openproblems`.

* Port OP3 data loader (PR #2).

* Apply fixes to scripts and components (PR #3).
