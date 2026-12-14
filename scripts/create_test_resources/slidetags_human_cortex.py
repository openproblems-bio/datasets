# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb[aws,bionty]==2.12.2", "anndata==0.13.2", "spatialdata==0.8.0", "pyyaml"]
# ///
"""Test resources: Slide-tags human prefrontal cortex.

A region of the prefrontal cortex of a neurotypical 78-year-old donor, profiled with Slide-tags
(Russell et al. 2023, https://doi.org/10.1038/s41586-023-06837-4): single-nucleus RNA-seq
of nuclei tagged with the spatial barcodes of a bead array, which gives a position per nucleus.
The Zenodo tarball has 4,065 nuclei with both counts and a position, each with one of 7 cell types.

The test resources are a crop of about 600 nuclei, as a raw and a processed SpatialData store.

Run from the root of the repository:

    uv run --python 3.13 scripts/create_test_resources/slidetags_human_cortex.py

With `--local`, it puts the test resources in `resources_test/common/` instead of storing them in LaminDB.
"""

import sys

import spatialdata as sd

import helpers

sys.path.insert(0, str(helpers.REPO_ROOT / "src/utils"))
import spatialdata_utils  # noqa: E402
from spatial_ground_truth import TABLE, flags  # noqa: E402

DATASET_ID = "zenodo_slidetags/slidetags/human_cortex"

args = helpers.parse_args(__doc__)
# the licence, source and provenance of the dataset, and who made each item and how, which hold for this crop too;
# read before the run starts, so that a missing or invalid audit file stops the script before anything is tracked
metadata = helpers.audit.read(DATASET_ID)
helpers.start(args, "cZ2q9ZoF9q4A", __file__)

# load the nuclei as circles of 5 µm around their position and their counts, remove nuclei with
# fewer than 200 detected genes, genes detected in fewer than 50 nuclei and mitochondrial genes,
# and crop them to a box across the boundary of white and grey matter. Global is in micrometers.
# The filters keep all 4,065 nuclei and 18,570 of the 36,601 genes. The box was chosen on the
# uncropped store, from the nuclei per cell type on a 500 µm grid: oligodendrocytes are on the
# left of the slide, excitatory neurons on the right. It is 2.5 x 1.2 mm and keeps the 608 of the
# 4,065 nuclei whose centre lies in it, with all 7 cell types (25 to 245 nuclei each).
output_dir = helpers.run_workflow("spatial/load_zenodo_slidetags", helpers.with_metadata({
  "id": DATASET_ID,
  "input": "https://zenodo.org/records/12785822/files/slidetag_human_cortex.tar.gz?download=1",
  "dataset_name": "Slide-tags - Human Cortex",
  "dataset_summary": "Slide-tags enables single-nucleus barcoding for multimodal spatial genomics.",
  "dataset_description": (
    "A 5.5 x 5.5 mm region of the human prefrontal cortex was profiled by Slide-tags."
  ),
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "tissue": "prefrontal cortex",
  "tissue_ontology_term_id": "UBERON:0000451",
  # EFO has no Slide-tags term
  "assay": "spatial transcriptomics by high-throughput sequencing",
  "assay_ontology_term_id": "EFO:0030005",
  "spot_filter_min_genes": 200,
  "gene_filter_min_spots": 50,
  "remove_mitochondrial": True,
  "do_crop": True,
  "crop_min_x": 1500,
  "crop_max_x": 4000,
  "crop_min_y": 2400,
  "crop_max_y": 3600,
  "output_raw": "$id/raw.spatialdata.zarr",
}, metadata))

# normalise the counts to log CP10k, select highly variable genes, compute a PCA on them and a
# kNN graph on the PCA, and copy every other element
output_dir = helpers.run_workflow("spatial/process_spatial", {
  "id": DATASET_ID,
  "input": str(output_dir / DATASET_ID / "raw.spatialdata.zarr"),
  "output_dataset": "$id/dataset.spatialdata.zarr",
}, output_dir=output_dir)

for file in ["raw", "dataset"]:
  sdata = sd.read_zarr(output_dir / DATASET_ID / f"{file}.spatialdata.zarr")
  print(file, sdata, sdata.tables[TABLE], sep="\n")
  print(flags(spatialdata_utils.inventory(sdata)))
  print(sdata.tables[TABLE].obs["cell_type"].value_counts(dropna=False).to_dict())

# store the raw and the processed dataset as artifacts, in a collection
helpers.store(
  output_dir / DATASET_ID,
  ["raw.spatialdata.zarr", "dataset.spatialdata.zarr"],
  key="resources_test/datasets/slidetags_human_cortex",
  description="Slide-tags human prefrontal cortex (Russell et al. 2023), cropped to about 600 nuclei",
  modality="spatial",
)

helpers.finish()
