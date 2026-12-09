# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb[aws,bionty]==2.12.2", "anndata==0.13.2", "spatialdata==0.8.0", "pyyaml"]
# ///
"""Test resources: mouse brain coronal section.

A coronal section of an FFPE mouse brain, profiled with 10x Genomics Visium CytAssist and
the mouse whole transcriptome probe set (10x Genomics, 2022,
https://www.10xgenomics.com/datasets/mouse-brain-coronal-section-1-ffpe-2-standard). The
section has 2,310 spots under tissue, with a median of 6,736 genes and 24,862 UMIs per
spot, and comes with an H&E image. It has no ground truth.

The test resources are a crop of about 600 spots, as a raw and a processed SpatialData store.

Run from the root of the repository:

    uv run --python 3.13 scripts/create_test_resources/mouse_brain_coronal.py

With `--local`, it puts the test resources in `resources_test/common/` instead of storing them in LaminDB.
"""

import sys

import spatialdata as sd

import helpers

sys.path.insert(0, str(helpers.REPO_ROOT / "src/utils"))
import spatialdata_utils  # noqa: E402
from spatial_ground_truth import TABLE, flags  # noqa: E402

DATASET_ID = "tenx_visium/visium/mouse_brain_coronal"

args = helpers.parse_args(__doc__)
# the licence, source and provenance of the section, and who made each item, which hold for this crop too; read
# before the run starts, so that a missing or invalid audit file stops the script before anything is tracked
metadata = helpers.audit.read(DATASET_ID)
helpers.start(args, "tsSl1e8PA23J", __file__)

# load the H&E image, the spots and the counts per spot, remove spots with fewer than 200
# detected genes, genes detected in fewer than 50 spots and mitochondrial genes, and crop
# them to a box over the dorsal half of the hemisphere. Global is in pixels of the full
# resolution H&E image (0.273 µm, measured on the spot grid). The filters keep all 2,310
# spots and 13,985 of the 19,465 genes (the probe set has no mitochondrial genes). The box was
# chosen on the uncropped store, from the spot centres over the H&E image: it is 9000 x 8500
# pixels (2.5 x 2.3 mm), from the pial surface of the cortex through the hippocampus, and
# keeps the 597 of the 2,310 spots whose centre lies in it.
tenx = "https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/CytAssist_FFPE_Mouse_Brain_Rep1"
output_dir = helpers.run_workflow("spatial/load_tenx_visium", helpers.with_metadata({
  "id": DATASET_ID,
  "input_expression": f"{tenx}/CytAssist_FFPE_Mouse_Brain_Rep1_filtered_feature_bc_matrix.h5",
  "input_spatial": f"{tenx}/CytAssist_FFPE_Mouse_Brain_Rep1_spatial.tar.gz",
  "dataset_name": "10X Visium - Mouse Brain Coronal",
  "dataset_summary": (
    "Gene expression library of Mouse Brain (CytAssist FFPE) using the Mouse Whole Transcriptome Probe Set"
  ),
  "dataset_description": (
    "FFPE Mouse Brain tissue blocks sectioned as described in Visium CytAssist Spatial Gene Expression for "
    "FFPE - Tissue Preparation Guide Demonstrated Protocol. The H&E stained glass slide with tissue section "
    "was processed via Visium CytAssist instrument to transfer analytes to a Visium CytAssist Spatial Gene "
    "Expression slide. The probe extension and library construction steps follow the standard Visium for "
    "FFPE workflow outside of the instrument. The H&E image was acquired using Olympus VS200 Slide Scanning "
    "Microscope. Sequencing depth was 53,497 reads per spot. Sequencing configuration: 28bp read 1 (16bp "
    "Visium spatial barcode, 12bp UMI), 90bp read 2 (transcript), 10bp i7 sample barcode and 10bp i5 sample "
    "barcode. Key metrics include: 2,310 spots detected under tissue; 6,736 median genes per spot; 24,862 "
    "median UMI counts per spot."
  ),
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
  "assay": "Visium CytAssist Spatial Gene Expression, 6.5mm",
  "assay_ontology_term_id": "EFO:0022859",
  "stain": "he",
  "spot_filter_min_genes": 200,
  "gene_filter_min_spots": 50,
  "remove_mitochondrial": True,
  "do_crop": True,
  "crop_min_x": 15500,
  "crop_max_x": 24500,
  "crop_min_y": 8000,
  "crop_max_y": 16500,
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

# store the raw and the processed dataset as artifacts, in a collection
helpers.store(
  output_dir / DATASET_ID,
  ["raw.spatialdata.zarr", "dataset.spatialdata.zarr"],
  key="resources_test/datasets/mouse_brain_coronal",
  description="10x Visium CytAssist mouse brain coronal section, cropped to about 600 spots",
  modality="spatial",
)

helpers.finish()
