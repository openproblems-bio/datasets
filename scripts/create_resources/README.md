# Resources

The scripts in this directory build the full OpenProblems datasets on the de.NBI cluster and publish them to LaminDB with [nf-lamin](https://github.com/laminlabs/nf-lamin), as one artifact per dataset store.

Building a dataset takes two steps, each a Nextflow run of this repository launched through Seqera from a build branch: `build/main`, which the CI builds every push to `main` into, or for production the tag of a release such as `v0.2.0` (see [Production](#production)):

1. A load script runs the loader of a source and publishes the raw datasets, e.g. `datasets/scrnaseq/cellxgene_census/hlca/raw.anndata.zarr`. Full datasets are published under `datasets/<modality>/`, since other repositories publish to the same instances; test resources are under `resources_test/datasets/`.
2. `process_datasets.py` processes the latest raw dataset of every id in a modality and publishes the common datasets, e.g. `datasets/scrnaseq/cellxgene_census/hlca/dataset.anndata.zarr`. It reads each raw dataset by its artifact uid, so LaminDB links the two.

| Script | Workflow | Datasets |
|---|---|---|
| `cellxgene_census.py` | `scrnaseq/load_cellxgene_census` | 8 CELLxGENE Census datasets (Census 2025-11-08) |
| `openproblems_op3.py` | `scrnaseq/load_openproblems_op3` | OP3 |
| `openproblems_neurips2021_bmmc.py` | `multimodal/load_openproblems_neurips2021_bmmc` | NeurIPS 2021 CITE-seq and Multiome |
| `openproblems_neurips2022_pbmc.py` | `multimodal/load_openproblems_neurips2022_pbmc` | NeurIPS 2022 CITE-seq and Multiome |
| `tenx_xenium.py` | `spatial/load_tenx_xenium` | 10x Xenium mouse brain, 3 replicates |
| `tenx_visium.py` | `spatial/load_tenx_visium` | 20 10x Visium datasets |
| `zenodo_slidetags.py` | `spatial/load_zenodo_slidetags` | 4 Slide-tags datasets (Russell et al. 2023) |
| `zenodo.py` | `spatial/load_zenodo` | 24 Visium, DBiT-seq, MERFISH, seqFISH, Slide-seqV2 and Stereo-seq datasets stored as h5ad on Zenodo |
| `allen_brain_cell_atlas_merfish.py` | `spatial/load_allen_brain_cell_atlas_merfish` | 4 sections of the Allen Brain Cell Atlas MERFISH mouse brain (Zhang et al. 2023) |
| `process_datasets.py` | `scrnaseq/process_scrnaseq`, `multimodal/process_multimodal`, `spatial/process_spatial` | the latest raw datasets of a modality |

The scripts directly in this directory are the ones in this table: one launch script per loader, and `process_datasets.py`. The code they share, the audit code and the tests are in [`helpers/`](helpers/): the package `helpers` ([`helpers/__init__.py`](helpers/__init__.py)), which launches the workflows, [`helpers/audit.py`](helpers/audit.py), which reads the audit files, and the `test_*.py` files, which `pytest scripts/create_resources` runs.

`process_datasets.py` finds the load scripts by their call of `helpers.launch_datasets`, so a new load script needs no change there. [`helpers/audit_spatial_sources.py`](helpers/audit_spatial_sources.py) reads the Zenodo and Slide-tags sources over HTTP range requests and reports what they contain, as a Markdown report of the raw facts per source and a summary table per dataset. It is not part of a build; it reads its list of sources from `zenodo.py` and `zenodo_slidetags.py`.

## Running the scripts

Run them from the root of the repository. Each script lists its dependencies, so `uv` installs them:

```bash
# load
uv run scripts/create_resources/cellxgene_census.py
uv run scripts/create_resources/openproblems_op3.py
uv run scripts/create_resources/openproblems_neurips2021_bmmc.py
uv run scripts/create_resources/openproblems_neurips2022_pbmc.py
uv run scripts/create_resources/tenx_xenium.py
uv run scripts/create_resources/tenx_visium.py
uv run scripts/create_resources/zenodo_slidetags.py
uv run scripts/create_resources/zenodo.py
uv run scripts/create_resources/allen_brain_cell_atlas_merfish.py

# once the load runs have finished: process
uv run scripts/create_resources/process_datasets.py scrnaseq
uv run scripts/create_resources/process_datasets.py multimodal
uv run scripts/create_resources/process_datasets.py spatial

# once the process runs have finished: annotate
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --key-prefix datasets/scrnaseq/
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --key-prefix datasets/multimodal/
uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --key-prefix datasets/spatial/
```

Every script takes these options:

* `--ids a,b`: only launch these datasets, e.g. `--ids cellxgene_census/dkd`.
* `--dry-run`: write the Nextflow config and parameters and print where they are, without launching.
* `--instance`: the Lamin instance to publish to. It defaults to `$LAMIN_INSTANCE` or `openproblems-bio/openproblems-staging`; any other instance also needs `ALLOW_INSTANCE=1`.
* `--revision BRANCH`: the build branch or tag to launch from, `build/main` by default. Publishing to `openproblems-bio/openproblems` needs the tag of a release, such as `v0.2.0`.
* `--commit SHA`: build this commit of that branch (its full 40-character SHA) instead of the latest one. Not for `openproblems-bio/openproblems`, whose release tag already pins the commit (see [Production](#production)).
* `--allow-existing`: publish to `openproblems-bio/openproblems` even if it already has the keys the launch would publish (see [Versions](#versions)).

Every dataset is a run of its own, since nf-lamin links each artifact a run publishes to every artifact the run read. Datasets marked `large` (Tabula Sapiens, the Human Retina Cell Atlas, OP3 and the NeurIPS 2022 Multiome) get up to 450 GB of memory and 48 hours per step ([`src/config/large_datasets.config`](../../src/config/large_datasets.config)).

## Audit files

Every dataset that a load script launches records its licence, the identifiers of its source, how it was measured and who made each of its items (the counts, the batch labels, the cell types) and how. Those values are published as fact, so they live in a checked-in audit file per dataset, `audits/<dataset_id>.yaml` (e.g. `audits/cellxgene_census/dkd.yaml`), next to the evidence for each of them. [`.claude/agents/dataset-auditor.md`](../../.claude/agents/dataset-auditor.md) is the brief for writing one.

An audit file has these sections:

* `id`: the dataset id.
* `metadata`: the arguments of [`arguments_dataset_metadata.yaml`](../../src/api/arguments_dataset_metadata.yaml) and [`arguments_dataset_sources.yaml`](../../src/api/arguments_dataset_sources.yaml) (and the sources of the items of a spatial dataset), such as `dataset_url`, `dataset_reference` (a list of DOIs, or for a publication without a DOI the key of its entry in [`common/library.bib`](../../common/library.bib)), `dataset_license` and `cell_type_method`. `dataset_name`, `dataset_summary` and `dataset_description` stay in the launch script.
* `evidence`: per key of `metadata`, a list of entries with a `quote` (a sentence copied word for word) and the `url` of the page it is on.
* optional: `annotation_candidates` (other annotations of the source that the loader could keep; a candidate with `keep_as`, the column of the cell table the loader stores it in, and a `source_description` is kept), `sensitive_columns` (columns about donors that could identify a person), `suggested_obs` (organism, assay, tissue or disease terms) and `notes`.

The evidence rule: a claim without a quote and a URL is not a claim. `dataset_reference`, `dataset_source_id`, `dataset_license`, `dataset_data_access`, `dataset_genome_reference`, `dataset_gene_annotation`, `dataset_cell_filtering`, `dataset_gene_panel`, every `<item>_source` and every `<item>_method` need at least one entry, unless the value says that nothing was found or that there is nothing to find: `NOASSERTION` (licence), `not_reported` or `not_applicable`, `unknown` (method), or source `loader` (the loader derives it).

[`helpers/audit.py`](helpers/audit.py) checks a file: its sections, that the metadata are valid arguments with valid values ([`src/utils/dataset_metadata.py`](../../src/utils/dataset_metadata.py)), the evidence rule, and that every reference that is not a DOI is the key of an entry in `common/library.bib` (which needs the `common` submodule checked out). `helpers/test_audit.py` checks the audit file of every dataset of the load scripts. A load script adds the `metadata` of the audit file to the parameters of each dataset, and the kept candidates as `annotation_columns` with their `annotation_columns_source`, `annotation_columns_method` and `annotation_columns_source_description`, in the order of the candidates. A kept candidate needs evidence unless its source is `loader`. The script refuses to launch anything when an audit file is missing or has problems, or when it sets a key that the launch script sets too. `--dry-run` prints the merged parameters. `process_datasets.py` reads the metadata from the raw datasets, so it needs no audit files.

## Spatial datasets

The spatial datasets are SpatialData stores. The tables list, per launch script, what an observation of the table of each dataset is and the elements of its store, as measured on stores built from the real data when the loaders were first written (the Allen Brain Cell Atlas MERFISH sections: as the loader makes them from synthetic data). Who made each item and how comes from the audit file of the dataset, and so does its ground truth: an annotation (cell types, a segmentation, spatial domains) is ground truth when its method is `manual` or `both`. [`src/utils/spatial_ground_truth.py`](../../src/utils/spatial_ground_truth.py) computes the level of a store from that: `rich` with two kinds of ground truth, `moderate` with one, `none` without.

Every spatial launch entry gives the organism, assay and tissue of its dataset (`arguments_spatial_ontology.yaml`) next to its name and description, and its disease (`disease` and `disease_ontology_term_id`, a MONDO term or `PATO:0000461` for normal) only when a page states the diagnosis of the sample or that its tissue is normal: the audit file of the dataset has that evidence in `suggested_obs`; everything else about the dataset comes from its audit file. `helpers/test_spatial_datasets.py` checks that each table lists the datasets of its launch script, and `helpers/test_workflow_arguments.py` that each launch entry only passes arguments of its load workflow.

### `tenx_xenium.py`

| Dataset | Technology | Observation | Elements |
|---|---|---|---|
| `tenx_xenium/xenium/mouse_brain_rep1` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` |
| `tenx_xenium/xenium/mouse_brain_rep2` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` |
| `tenx_xenium/xenium/mouse_brain_rep3` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` |

### `tenx_visium.py`

| Dataset | Technology | Observation | Elements |
|---|---|---|---|
| `tenx_visium/visium/mouse_brain_coronal` | Visium CytAssist 6.5 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_colorectal_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_heart` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/mouse_embryo` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/mouse_olfactory_bulb` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_breast_cancer_1` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_lymph_node` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_normal_prostate` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_prostate_cancer` | Visium V1 | spot | `image`, `spots`, `table` |
| `tenx_visium/visium/human_cerebellum` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/mouse_kidney_v1` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_lung_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_brain_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_kidney` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_intestinal_cancer` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_skin_melanoma` | Visium CytAssist 6.5 mm | spot | `image`, `spots`, `table` |
| `tenx_visium/visium/human_cervical_cancer` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/visium/human_breast_cancer_2` | Visium V1 | spot | `he_image`, `spots`, `table` |
| `tenx_visium/post_xenium/human_colon_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |
| `tenx_visium/post_xenium/mouse_brain` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` |

### `zenodo_slidetags.py`

| Dataset | Technology | Observation | Elements |
|---|---|---|---|
| `zenodo_slidetags/slidetags/human_cortex` | Slide-tags | cell (nucleus) | `cell_circles`, `table` |
| `zenodo_slidetags/slidetags/human_skin_melanoma` | Slide-tags | cell (nucleus) | `cell_circles`, `table` |
| `zenodo_slidetags/slidetags/human_tonsil` | Slide-tags | cell (nucleus) | `cell_circles`, `table` |
| `zenodo_slidetags/slidetags/mouse_embryo` | Slide-tags | cell (nucleus) | `cell_circles`, `table` |

### `zenodo.py`

| Dataset | Technology | Observation | Elements |
|---|---|---|---|
| `zenodo/visium/human_heart_myocardial_infarction_1` | Visium | spot | `he_image`, `spots`, `table` |
| `zenodo/visium/human_heart_myocardial_infarction_2` | Visium | spot | `he_image`, `spots`, `table` |
| `zenodo/dbitseq/mouse_e10_brain` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/dbitseq/mouse_e10_eye` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/dbitseq/mouse_e10_whole_body` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/dbitseq/mouse_e11_lower_body` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/dbitseq/mouse_e11_1` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/dbitseq/mouse_e11_2` | DBiT-seq | spot (grid pixel) | `spots`, `table` |
| `zenodo/merfish/human_cortex_1` | MERFISH | cell | `cell_circles`, `table` |
| `zenodo/merfish/human_cortex_2` | MERFISH | cell | `cell_circles`, `table` |
| `zenodo/merfish/human_cortex_3` | MERFISH | cell | `cell_circles`, `table` |
| `zenodo/merfish/human_cortex_4` | MERFISH | cell | `cell_circles`, `table` |
| `zenodo/merfish/mouse_cortex` | MERFISH | cell | `cell_circles`, `table` |
| `zenodo/seqfish/mouse_organogenesis_z2` | seqFISH | cell | `cell_circles`, `table` |
| `zenodo/seqfish/mouse_organogenesis_z5` | seqFISH | cell | `cell_circles`, `table` |
| `zenodo/slideseqv2/mouse_olfactory_bulb_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` |
| `zenodo/slideseqv2/mouse_cerebellum` | Slide-seqV2 | spot (bead) | `spots`, `table` |
| `zenodo/slideseqv2/mouse_hippocampus_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` |
| `zenodo/slideseqv2/mouse_somatosensory_cortex_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` |
| `zenodo/stereoseq/drosophila_embryo_e5_6` | Stereo-seq | spot (bin20) | `spots`, `table` |
| `zenodo/stereoseq/drosophila_embryo_e6_3` | Stereo-seq | spot (bin20) | `spots`, `table` |
| `zenodo/stereoseq/drosophila_embryo_e7` | Stereo-seq | spot (bin20) | `spots`, `table` |
| `zenodo/stereoseq/drosophila_embryo_e9_1` | Stereo-seq | spot (bin20) | `spots`, `table` |
| `zenodo/stereoseq/drosophila_embryo_e10` | Stereo-seq | spot (bin20) | `spots`, `table` |

### `allen_brain_cell_atlas_merfish.py`

| Dataset | Technology | Observation | Elements |
|---|---|---|---|
| `allen_brain_cell_atlas/merfish/mouse1_coronal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` |
| `allen_brain_cell_atlas/merfish/mouse2_coronal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` |
| `allen_brain_cell_atlas/merfish/mouse3_sagittal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` |
| `allen_brain_cell_atlas/merfish/mouse4_sagittal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` |

## Setup

* `tw` is logged in to the Seqera workspace with the `denbi_bibigrid_cpu` compute environment.
* The Seqera workspace has a secret `LAMIN_BOT_API_KEY`, the API key of a Lamin user that can write to the instance and read [`openproblems-bio/private`](https://lamin.ai/openproblems-bio/private), which holds the NeurIPS 2022 source files.
* The build branch you launch from is up to date with the commit you want to run.

The Nextflow config is [`common/nextflow_helpers/labels_denbi.config`](../../common/nextflow_helpers/labels_denbi.config), then [`src/config/lamin_denbi.config`](../../src/config/lamin_denbi.config), which sets up nf-lamin, makes a failed dataset fail the run, and keeps the private inputs out of the public instance.

## Production

The Docker images of `build/main` are tagged `build_main`, and that tag moves with every push to `main`, so a dataset built from it cannot be rebuilt with the same images later. Production is therefore built from a release:

1. Run the [Build workflow](../../.github/workflows/build.yml) on `main` with a version, e.g. `0.2.0`. It builds the components into the branch `release/0.2.x` and pushes their Docker images tagged `0.2.0`.
2. Tag the commit it adds to `release/0.2.x` as `v0.2.0` with a lightweight tag, `git update-ref refs/tags/v0.2.0 <that commit> && git push origin refs/tags/v0.2.0`, and publish a GitHub release for it. Nextflow does not find the name of an annotated tag (`git tag -a`, or any `git tag` with `tag.gpgsign` set), so it would run the commit without a revision name; a launch to production checks the tag on GitHub and refuses an annotated one.
3. Launch with `--instance openproblems-bio/openproblems --revision v0.2.0` and `ALLOW_INSTANCE=1`, without `--commit`: nf-lamin records the revision as the version of the run's transform, and a launch by commit has no revision, so it would record the 40-character SHA, which is longer than LaminDB allows, and the run and its datasets would not be registered.

The test resources for production are built from a checkout of that tag (see [`scripts/create_test_resources`](../create_test_resources/README.md)).

## Versions

Publishing a dataset again with the same content gives the same artifact. Publishing it with different content creates a new version, but nf-lamin currently overwrites the files of the previous version ([laminlabs/nf-lamin#78](https://github.com/laminlabs/nf-lamin/issues/78)), so only rerun a dataset on purpose until that is resolved. A launch to `openproblems-bio/openproblems`, also a dry run, therefore first looks up the keys it would publish, e.g. `datasets/scrnaseq/openproblems_op3/raw.anndata.zarr`, and refuses if one exists, unless `--allow-existing` is given. This lookup needs `lamindb`, e.g. `uv run --with 'lamindb[aws]' scripts/create_resources/...`; launches to staging skip it.
