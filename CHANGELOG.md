# datasets v0.2.0 (unreleased)

* DEPRECATION: The openproblems v1 loaders and workflows (`openproblems_v1`, `openproblems_v1_multimodal`, `process_openproblems_v1`, `process_openproblems_v1_multimodal`) are deprecated. Published benchmark results that use the v1 datasets remain, but no new v1 datasets are built.

* MINOR CHANGE: Bump Viash to 0.9.7.

* MAJOR CHANGE: Split the scRNA-seq workflows into loading and processing. `load_cellxgene_census` and `load_openproblems_op3` (optionally subsample and) write a raw dataset, and `process_scrnaseq` turns any raw dataset into a common dataset with a single normalisation (log CP10k). They replace `process_cellxgene_census` and `process_openproblems_op3`.

* NEW FUNCTIONALITY: `validation/validate_dataset` checks a raw or common dataset against its format in `src/api`. The load and process workflows run it before publishing, so an invalid dataset fails the run.

* MINOR CHANGE: `load_cellxgene_census` requires a dated Census release, since `latest` and `stable` give different datasets over time.

* MAJOR CHANGE: Move to anndata 0.13 (base images v1.3.0), which writes zarr v3 with sharded arrays, so a dataset has far fewer files. `ANNDATA_AUTO_SHARD_ZARR_V3=1` makes the sharding explicit, and the deprecated `ANNDATA_ZARR_WRITE_FORMAT` is dropped. Test resources regenerated.

* BUG FIX: The Census and NeurIPS loaders no longer name the `var` index after the `feature_id` column, which anndata 0.13 refuses to write back after reading. `log_scran_pooling` no longer needs the `anndata` R package, and `atac_tfidf` no longer pins `numpy<2`, which held it on anndata 0.12.

* MINOR CHANGE: Pin BLAS, OpenMP and numba to 4 threads in every Docker image. The PCA (and with it the kNN graph) depended on the number of cores of the machine.

* MAJOR CHANGE: The NeurIPS 2021 and 2022 multimodal datasets are MuData stores (`raw.mudata.zarr`, `dataset.mudata.zarr`) with modalities `rna`, `prot` and `atac`, and the cell metadata once, in the global `obs`. `load_openproblems_neurips2021_bmmc` and `load_openproblems_neurips2022_pbmc` (optionally subsample and) write a raw dataset, and `process_multimodal` normalises each modality, computes an SVD embedding and selects highly variable features. They replace `process_openproblems_neurips2021_bmmc` and `process_openproblems_neurips2022_pbmc`. The file formats `file_multimodal_raw` and `file_multimodal_dataset` are now `mudata_zarr`; the deprecated v1 multimodal workflow keeps its two AnnData stores (`file_multimodal_v1_*`).

* NEW FUNCTIONALITY: `utils/split_mudata` and `utils/combine_mudata` split a MuData store into one AnnData per modality and back, so the single-modality components can process multimodal datasets. `validate_dataset` gains `--input_multimodal_raw` and `--input_multimodal_dataset`.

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

* MAJOR CHANGE: Test resources are generated by Python scripts in `scripts/create_test_resources` and stored as one collection per script in the public LaminDB instance `openproblems/data-dev`. CI syncs them with `edaro/viash-actions`. `pancreas.py` replaces `pancreas.sh`.

* MINOR CHANGE: The CELLxGENE immune cell atlas, CELLxGENE mouse pancreas atlas, NeurIPS 2021 bone marrow and sci-CAR cell lines test resources are generated by scripts too. Their subsampling is now seeded, and the CELLxGENE ones no longer pass cell cycle gene symbols as `keep_features`, which never matched their Ensembl gene ids.

* MINOR CHANGE: The NeurIPS 2022 test resources are generated by a script too, from source files now stored in the private LaminDB instance `openproblems/private`. Their descriptions no longer describe the NeurIPS 2021 bone marrow data: they are CD34+ hematopoietic stem and progenitor cells from 4 donors over a 10-day time course.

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

* MINOR CHANGE: The OP3 loader keeps the counts and the cell and gene metadata only, not the results of the analysis in the GEO h5ad (`.raw`, embeddings, the kNN graph, HTO and protein counts, highly variable genes, clusters, marker genes). Its test runs on a small synthetic h5ad instead of downloading the full dataset.

* MAJOR CHANGE: Spatial datasets are SpatialData zarr stores (`raw.spatialdata.zarr`, `dataset.spatialdata.zarr`) instead of AnnData: an image, the segmentation as labels and polygons, the transcripts and a table of counts per cell or spot, each element in its own units with one transformation to the `global` coordinate system. The `attrs` of the store hold the dataset metadata, `micrometers_per_unit` (the size of one unit of `global`) and where each kind of ground truth comes from: `cell_type_source`, `segmentation_source`, `transcript_assignment_source` and `spatial_domain_source`, each `author`, `vendor` or `derived`. A transcript's `cell_id` is the obs name of the cell it is assigned to in the table, or missing when it is not assigned to a cell. A `load_*` workflow per source writes a raw store, which can be cropped to a box, and `process_spatial` processes its table like a scRNA-seq dataset and copies every other element. They replace `process_tenx_visium`, `process_zenodo` and `process_zenodo_slidetags`, which are removed.

* NEW FUNCTIONALITY: `loaders/spatial/tenx_xenium` and `workflows/spatial/load_tenx_xenium` load the output of 10x Xenium Onboard Analysis: the morphology image, the vendor cell and nucleus segmentation, the transcripts with their assignment to cells and the counts per cell. `processors/crop_spatial` crops a store to a box: the cells and spots whose polygon or label intersects the box, or whose centre lies in it for circles, stay whole in the table; images, labels and transcripts are cut at the box, polygons are kept whole when they intersect it, and transcripts of cells that are not kept lose their `cell_id`. `utils/extract_table` and `utils/replace_table` take the table out of a store as an AnnData and put a processed one back. `validate_dataset` gains `--input_spatial_raw` and `--input_spatial_dataset`, which also check that the provenance in the `attrs` matches the elements and that every transcript `cell_id` is a cell of the table.

* MAJOR CHANGE: The Visium, Slide-tags and Zenodo loaders (`loaders/spatial/tenx_visium`, `zenodo_slidetags` and `zenodo`) write a raw SpatialData store instead of an AnnData. Their inputs are files, which a Nextflow workflow stages (downloading them when they are URLs), instead of URLs the loaders download themselves: `--input_data` became `--input` in the Slide-tags and Zenodo loaders, and `--input_expression` and `--input_spatial` of the Visium loader are files. `--dataset` became `--output` in all three, and `--dataset_organism` is replaced by the ontology arguments of the other spatial loaders. Each has a `load_*` workflow (`load_tenx_visium`, `load_zenodo_slidetags`, `load_zenodo`), which runs it, optionally crops the store and validates it.

* MAJOR CHANGE: `loaders/spatial/tenx_visium` stores the high-resolution tissue image as an element (`he_image`, or `image` with `--stain if`) instead of in `uns`, the spots as circles of Space Ranger's `spot_diameter_fullres` and a table of counts per spot, in pixels of the full-resolution image, with `micrometers_per_unit` measured on the spot grid. Gene symbols are no longer made unique.

* MAJOR CHANGE: `loaders/spatial/zenodo_slidetags` stores the nuclei as circles of `--radius` (5 µm by default) around their position and a table of counts per nucleus with the author cell types in `obs['cell_type']`, in micrometers. The positions and QC metrics are no longer stored in `obs` and `var`, and gene symbols are no longer made unique.

* BUG FIX: The Slide-tags loader stores the positions as (x, y). It stored them as (y, x), so the Slide-tags datasets built with the old loader have x and y swapped.

* MAJOR CHANGE: `loaders/spatial/zenodo` stores the observations as circles of `--radius` around their coordinates (`cell_circles` or `spots`, by `--observation_unit`), a table of counts per observation and, when the h5ad has one, the high-resolution tissue image as an element instead of in `uns`, in the units of the coordinates. Since the h5ad files keep things in different places, arguments say where: `--counts_layer` and `--coordinate_key` for the counts and the coordinates, `--cell_type_column` and `--spatial_domain_column` with their `--cell_type_source` and `--spatial_domain_source` for the annotations (`--cell_type_missing` for values that are not a cell type), `--input_labels` and `--labels_column` for cell types joined on from a second h5ad by obs name, `--obs_columns` for other columns to keep, `--obs_names_pattern` to keep part of the observations and `--micrometers_per_unit` when the scale is known. Nothing else of the h5ad is kept: no clusterings, embeddings, graphs or QC metrics, and `leiden` and `louvain` are refused as `--cell_type_column`, `--spatial_domain_column`, `--labels_column` or in `--obs_columns`.

* BUG FIX: The Zenodo loader takes the Stereo-seq counts from `layers['raw_counts']`. It took them from `X`, which holds transformed values, so the Stereo-seq datasets built with the old loader have no counts. Counts that are not integers now fail the loader.

* BUG FIX: `--remove_mitochondrial` of the spatial loaders also removes genes starting with `mt:`, the mitochondrial genes of Drosophila (the Stereo-seq datasets), which it missed. Filters that leave no observations or no genes fail the loader, and a table without observations or genes fails `validate_dataset`.

* MINOR CHANGE: The Slide-seqV2 mouse cortex and the two STARmap datasets are dropped from the list of datasets. The first holds no counts and is a part of the Slide-seqV2 hippocampus puck, whose beads now get its cell types; the values of the STARmap ones are not counts. The seqFISH mouse organogenesis file holds the same section imaged in two planes, so it is built as two datasets, one per plane.

* NEW FUNCTIONALITY: `loaders/spatial/allen_brain_cell_atlas_merfish` and `workflows/spatial/load_allen_brain_cell_atlas_merfish` load one experiment of the Zhuang lab whole mouse brain MERFISH atlas (Zhang et al. 2023), ported from `task_ist_preprocessing`. The DAPI frames of the Brain Image Library are stitched into one image, whose pixels are `global` (0.109 µm); the cell polygons (`author`) and the decoded transcripts keep the authors' micrometers, each transcript is assigned to the polygon it lies in (`derived`), and the table holds the raw counts per cell with the cell types of the Allen Brain Cell Atlas taxonomy (`author`): the subclass as `cell_type`, the class, supertype and cluster next to it, missing for cells the atlas did not annotate. Only the DAPI frames are read from the raw images, with range requests, and the loader fails when the stitched image does not line up with the polygons. It maps `mouse1_coronal` to `Zhuang-ABCA-2` and `mouse2_coronal` to `Zhuang-ABCA-1`, the other way around than the upstream loader: the renumbering is inferred from the donor sex and the size of the data of each animal on the Brain Image Library and in the atlas, and the loader fails when no cell is annotated.

* MINOR CHANGE: On a gene panel smaller than the number of highly variable genes `process_spatial` selects (1000), every gene is selected.

* MINOR CHANGE: The spatial test resources are a Xenium mouse brain section (`scripts/create_test_resources/mouse_brain_xenium.py`), the Visium mouse brain coronal section (`mouse_brain_coronal.py`) and the Slide-tags human prefrontal cortex (`slidetags_human_cortex.py`, about 600 nuclei with 7 author cell types), each a raw and a processed SpatialData store cropped to a box. The Visium one keeps about 600 spots and every gene that passes the loader's filters, instead of 600 subsampled spots and 500 genes.

* NEW FUNCTIONALITY: `scripts/create_resources/tenx_xenium.py` builds the three 10x Xenium mouse brain replicates on the de.NBI cluster and publishes them to LaminDB, and `process_datasets.py spatial` processes the raw spatial datasets with `process_spatial`. nf-lamin publishes `raw.spatialdata.zarr` and `dataset.spatialdata.zarr` stores as artifacts.

* NEW FUNCTIONALITY: `scripts/lamin/annotate_artifacts.py` annotates SpatialData stores too, from their metadata and the footers of their parquet files, without reading their images, transcripts or counts. Besides the attrs, the ontology terms of the table's `obs`, the structure, the summary of the table and the `repr`, it stores what ground truth a dataset carries, as computed by `src/utils/spatial_ground_truth.py` (`has_cell_types`, `has_cell_segmentation`, `has_transcript_assignment`, ..., the `observation_unit` and the `ground_truth_level`), so datasets with little ground truth stand out, as well as `n_transcripts` and the size of each image. The Xenium, Visium and Slide-tags test resources are annotated as well.

* NEW FUNCTIONALITY: `scripts/create_resources/tenx_visium.py`, `zenodo_slidetags.py`, `zenodo.py` and `allen_brain_cell_atlas_merfish.py` build the 20 10x Visium, 4 Slide-tags, 24 Zenodo and 4 Allen Brain Cell Atlas MERFISH datasets on the de.NBI cluster and publish them to LaminDB, each with the organism, assay and tissue as ontology terms. They replace `tenx_visium.sh`, `zenodo.sh` and `zenodo_slidetags.sh`, which are removed. The 10x Visium melanoma section has an immunofluorescence image, not an H&E one. `scripts/create_resources/README.md` lists the ground truth of every spatial dataset and the 31 `minimal` ones, which have counts and positions only (plus an image for the Visium ones) and are unsuited to tasks that need cell types or a segmentation: the 22 Visium, 6 DBiT-seq and 3 Slide-seqV2 datasets without annotations.

* MINOR CHANGE: `process_datasets.py` refuses a raw dataset stored in the format of another modality, e.g. `spatial/<id>/raw.anndata.zarr`, instead of failing in the run.

# datasets v0.1.0

* Port dataset loaders and processors from `openproblems-bio/openproblems`.

* Port OP3 data loader (PR #2).

* Apply fixes to scripts and components (PR #3).
