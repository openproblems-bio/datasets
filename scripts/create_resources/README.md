# Resources

The scripts in this directory build the full OpenProblems datasets on the de.NBI cluster and publish them to LaminDB with [nf-lamin](https://github.com/laminlabs/nf-lamin), as one artifact per dataset store.

Building a dataset takes two steps, each a Nextflow run of this repository launched through Seqera from the `build/main` branch:

1. A load script runs the loader of a source and publishes the raw datasets, e.g. `scrnaseq/cellxgene_census/hlca/raw.anndata.zarr`.
2. `process_datasets.py` processes the latest raw dataset of every id in a modality and publishes the common datasets, e.g. `scrnaseq/cellxgene_census/hlca/dataset.anndata.zarr`. It reads each raw dataset by its artifact uid, so LaminDB links the two.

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

`audit_spatial_sources.py` reads the Zenodo and Slide-tags sources over HTTP range requests and reports what they contain, as a Markdown report of the raw facts per source and a summary table per dataset. It is not part of a build; it reads its list of sources from `zenodo.py` and `zenodo_slidetags.py`.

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
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --key-prefix scrnaseq/
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --key-prefix multimodal/
uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --key-prefix spatial/
```

Every script takes these options:

* `--ids a,b`: only launch these datasets, e.g. `--ids cellxgene_census/dkd`.
* `--dry-run`: write the Nextflow config and parameters and print where they are, without launching.
* `--instance`: the Lamin instance to publish to. It defaults to `$LAMIN_INSTANCE` or `openproblems/data-dev`; any other instance also needs `ALLOW_INSTANCE=1`.

Every dataset is a run of its own, since nf-lamin links each artifact a run publishes to every artifact the run read. Datasets marked `large` (Tabula Sapiens, the Human Retina Cell Atlas, OP3 and the NeurIPS 2022 Multiome) get up to 450 GB of memory and 48 hours per step ([`src/config/large_datasets.config`](../../src/config/large_datasets.config)).

## Spatial datasets

What each spatial dataset holds once built: what an observation of its table is, the elements of its store, and its ground truth with where it comes from (`author`, `vendor` or `derived`, as in the `*_source` attrs of the store). The level is computed by [`src/utils/spatial_ground_truth.py`](../../src/utils/spatial_ground_truth.py) from the cell types, the segmentation and the spatial domains: `rich` with two of them, `moderate` with one, `minimal` with none. The levels were measured on stores built from the real data when the loaders were written: all 24 Zenodo datasets, a Xenium replicate, the Slide-tags human cortex and two Visium datasets. The other Visium and Slide-tags datasets have the same kind of source, so the same ground truth. The Allen Brain Cell Atlas MERFISH sections are not built yet; their level is the one the loader gives on synthetic data.

| Dataset | Technology | Observation | Elements | Ground truth | Level |
|---|---|---|---|---|---|
| `tenx_visium/visium/mouse_brain_coronal` | Visium CytAssist 6.5 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_colorectal_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_heart` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/mouse_embryo` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/mouse_olfactory_bulb` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_breast_cancer_1` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_lymph_node` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_normal_prostate` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_prostate_cancer` | Visium V1 | spot | `image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_cerebellum` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/mouse_kidney_v1` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_lung_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_brain_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_kidney` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_intestinal_cancer` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_skin_melanoma` | Visium CytAssist 6.5 mm | spot | `image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_cervical_cancer` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/visium/human_breast_cancer_2` | Visium V1 | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/post_xenium/human_colon_cancer` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_visium/post_xenium/mouse_brain` | Visium CytAssist 11 mm | spot | `he_image`, `spots`, `table` | none | minimal |
| `tenx_xenium/xenium/mouse_brain_rep1` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` | segmentation (vendor), transcript assignment (vendor) | moderate |
| `tenx_xenium/xenium/mouse_brain_rep2` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` | segmentation (vendor), transcript assignment (vendor) | moderate |
| `tenx_xenium/xenium/mouse_brain_rep3` | Xenium | cell | `image`, `cell_labels`, `nucleus_labels`, `cell_boundaries`, `nucleus_boundaries`, `transcripts`, `table` | segmentation (vendor), transcript assignment (vendor) | moderate |
| `zenodo_slidetags/slidetags/human_cortex` | Slide-tags | cell (nucleus) | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo_slidetags/slidetags/human_skin_melanoma` | Slide-tags | cell (nucleus) | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo_slidetags/slidetags/human_tonsil` | Slide-tags | cell (nucleus) | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo_slidetags/slidetags/mouse_embryo` | Slide-tags | cell (nucleus) | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo/visium/human_heart_myocardial_infarction_1` | Visium | spot | `he_image`, `spots`, `table` | none | minimal |
| `zenodo/visium/human_heart_myocardial_infarction_2` | Visium | spot | `he_image`, `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e10_brain` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e10_eye` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e10_whole_body` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e11_lower_body` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e11_1` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/dbitseq/mouse_e11_2` | DBiT-seq | spot (grid pixel) | `spots`, `table` | none | minimal |
| `zenodo/merfish/human_cortex_1` | MERFISH | cell | `cell_circles`, `table` | cell types (author, at three levels) | moderate |
| `zenodo/merfish/human_cortex_2` | MERFISH | cell | `cell_circles`, `table` | cell types (author, at three levels) | moderate |
| `zenodo/merfish/human_cortex_3` | MERFISH | cell | `cell_circles`, `table` | cell types (author, at three levels) | moderate |
| `zenodo/merfish/human_cortex_4` | MERFISH | cell | `cell_circles`, `table` | cell types (author, at three levels) | moderate |
| `zenodo/merfish/mouse_cortex` | MERFISH | cell | `cell_circles`, `table` | cell types (author, at three levels) | moderate |
| `zenodo/seqfish/mouse_organogenesis_z2` | seqFISH | cell | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo/seqfish/mouse_organogenesis_z5` | seqFISH | cell | `cell_circles`, `table` | cell types (author) | moderate |
| `zenodo/slideseqv2/mouse_olfactory_bulb_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` | none | minimal |
| `zenodo/slideseqv2/mouse_cerebellum` | Slide-seqV2 | spot (bead) | `spots`, `table` | none | minimal |
| `zenodo/slideseqv2/mouse_hippocampus_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` | cell types (derived: the clusters of the squidpy version of the puck, on 79% of the beads before filtering) | moderate |
| `zenodo/slideseqv2/mouse_somatosensory_cortex_puck` | Slide-seqV2 | spot (bead) | `spots`, `table` | none | minimal |
| `zenodo/stereoseq/drosophila_embryo_e5_6` | Stereo-seq | spot (bin20) | `spots`, `table` | spatial domains (author tissue annotation) | moderate |
| `zenodo/stereoseq/drosophila_embryo_e6_3` | Stereo-seq | spot (bin20) | `spots`, `table` | spatial domains (author tissue annotation) | moderate |
| `zenodo/stereoseq/drosophila_embryo_e7` | Stereo-seq | spot (bin20) | `spots`, `table` | spatial domains (author tissue annotation) | moderate |
| `zenodo/stereoseq/drosophila_embryo_e9_1` | Stereo-seq | spot (bin20) | `spots`, `table` | spatial domains (author tissue annotation) | moderate |
| `zenodo/stereoseq/drosophila_embryo_e10` | Stereo-seq | spot (bin20) | `spots`, `table` | spatial domains (author tissue annotation) | moderate |
| `allen_brain_cell_atlas/merfish/mouse1_coronal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` | cell types (author, Allen Brain Cell Atlas taxonomy), segmentation (author), transcript assignment (derived) | rich (expected, not built yet) |
| `allen_brain_cell_atlas/merfish/mouse2_coronal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` | cell types (author, Allen Brain Cell Atlas taxonomy), segmentation (author), transcript assignment (derived) | rich (expected, not built yet) |
| `allen_brain_cell_atlas/merfish/mouse3_sagittal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` | cell types (author, Allen Brain Cell Atlas taxonomy), segmentation (author), transcript assignment (derived) | rich (expected, not built yet) |
| `allen_brain_cell_atlas/merfish/mouse4_sagittal` | MERFISH | cell | `image`, `cell_boundaries`, `transcripts`, `table` | cell types (author, Allen Brain Cell Atlas taxonomy), segmentation (author), transcript assignment (derived) | rich (expected, not built yet) |

### Datasets with little ground truth

These 31 datasets are `minimal`: they have counts and positions only, plus an H&E or immunofluorescence image for the Visium ones. They are unsuited to tasks that need cell types or a segmentation.

- `tenx_visium/visium/mouse_brain_coronal`
- `tenx_visium/visium/human_colorectal_cancer`
- `tenx_visium/visium/human_heart`
- `tenx_visium/visium/mouse_embryo`
- `tenx_visium/visium/mouse_olfactory_bulb`
- `tenx_visium/visium/human_breast_cancer_1`
- `tenx_visium/visium/human_lymph_node`
- `tenx_visium/visium/human_normal_prostate`
- `tenx_visium/visium/human_prostate_cancer`
- `tenx_visium/visium/human_cerebellum`
- `tenx_visium/visium/mouse_kidney_v1`
- `tenx_visium/visium/human_lung_cancer`
- `tenx_visium/visium/human_brain_cancer`
- `tenx_visium/visium/human_kidney`
- `tenx_visium/visium/human_intestinal_cancer`
- `tenx_visium/visium/human_skin_melanoma`
- `tenx_visium/visium/human_cervical_cancer`
- `tenx_visium/visium/human_breast_cancer_2`
- `tenx_visium/post_xenium/human_colon_cancer`
- `tenx_visium/post_xenium/mouse_brain`
- `zenodo/visium/human_heart_myocardial_infarction_1`
- `zenodo/visium/human_heart_myocardial_infarction_2`
- `zenodo/dbitseq/mouse_e10_brain`
- `zenodo/dbitseq/mouse_e10_eye`
- `zenodo/dbitseq/mouse_e10_whole_body`
- `zenodo/dbitseq/mouse_e11_lower_body`
- `zenodo/dbitseq/mouse_e11_1`
- `zenodo/dbitseq/mouse_e11_2`
- `zenodo/slideseqv2/mouse_olfactory_bulb_puck`
- `zenodo/slideseqv2/mouse_cerebellum`
- `zenodo/slideseqv2/mouse_somatosensory_cortex_puck`

## Setup

* `tw` is logged in to the Seqera workspace with the `denbi_bibigrid_cpu` compute environment.
* The Seqera workspace has a secret `LAMIN_BOT_API_KEY`, the API key of a Lamin user that can write to the instance and read [`openproblems/private`](https://lamin.ai/openproblems/private), which holds the NeurIPS 2022 source files.
* `build/main` is up to date with the commit you want to run.

The Nextflow config is [`common/nextflow_helpers/labels_denbi.config`](../../common/nextflow_helpers/labels_denbi.config), then [`src/config/lamin_denbi.config`](../../src/config/lamin_denbi.config), which sets up nf-lamin, makes a failed dataset fail the run, and keeps the private inputs out of the public instance.

## Versions

Publishing a dataset again with the same content gives the same artifact. Publishing it with different content creates a new version, but nf-lamin currently overwrites the files of the previous version ([laminlabs/nf-lamin#78](https://github.com/laminlabs/nf-lamin/issues/78)), so only rerun a dataset on purpose until that is resolved.
