# /// script
# requires-python = ">=3.12"
# dependencies = ["pyyaml"]
# ///
"""Load the Allen Brain Cell Atlas MERFISH sections on de.NBI and publish them to LaminDB.

One experiment (a coverslip) of each of the four animals of the Zhuang lab whole mouse brain
MERFISH atlas (Zhang et al. 2023): the stitched DAPI image from the Brain Image Library, the
cell boundaries, the transcripts that the loader assigns to them, and the cell types of the Allen
Brain Cell Atlas taxonomy at four levels (`cell_type` is the subclass; the class, supertype and
cluster are annotation columns).

The licence, the source and who made each item of a dataset, also of each level of the taxonomy
(the `annotation_candidates` of the audit with `keep_as` `cell_type_class`, `cell_type_supertype`
and `cell_type_cluster`), come from its audit file, see "Audit files" in README.md. The ground
truth level follows from those methods.

The loader has not run on real data yet: the Brain Image Library was unreachable while it was
written (its data centre is being moved). Watch the first run for:

* the alignment check, which compares the DAPI frames of the 8 fields of view with the most cells
  with the cell polygons, and fails unless the frames match best as placed (correlation at least
  0.1, and 1.2 times any other orientation, within 2 µm). Its thresholds are tuned on synthetic
  data only, and 0.109 µm per pixel and the orientation of the frames are unconfirmed.
* the extent checks: at most 1% of the polygons outside the image, and at most 1% of the
  transcripts outside the tile of their field of view.
* the cell types: the coronal animals are mapped to the swapped ABC donors (mouse 1 to
  Zhuang-ABCA-2, mouse 2 to Zhuang-ABCA-1, by donor sex and data size), and the loader fails when
  no cell matches an ABC cell label.
* the columns of the tables: the loader fails on a column of the counts, the cell boundaries or
  the decoded spots that it does not know, and names it. Only the columns of the ABC metadata were
  checked against the real files.

None of them is `large`. Estimated per section, from archived listings of the Brain Image Library:
up to 47.5 GB (mouse 1) to 86.3 GB (mouse 3) of DAPI frames read by range requests, plus a counts
h5ad of 0.8 to 20.3 GB, up to 30 GB of scratch, about 25 GB of memory and 1 to 3 hours. The
loader's labels already give it 200 GB of memory (`veryhighmem`, more on a retry) and 24 hours
(`veryhightime`). `large` (src/config/large_datasets.config) raises memory to 450 GB and time to
48 hours, and changes neither disk nor download, so it would not help. If the first run shows
that `validate_dataset` (1 hour, 50 GB) or `process_spatial` runs out of time or memory (the
number of transcripts per section is not known; a Xenium replicate has 62.7 million), mark the
sections `large`.

The workers need to reach the Brain Image Library and the Allen Brain Cell Atlas bucket.

Run from the root of the repository:

    uv run scripts/create_resources/allen_brain_cell_atlas_merfish.py [--ids allen_brain_cell_atlas/merfish/mouse4_sagittal] [--dry-run]
"""

import helpers


def section(mouse, experiment_id, animal, sections):
  """The parameters of one experiment of an animal, e.g. `sections` "Coronal sections"."""
  return {
    "id": f"allen_brain_cell_atlas/merfish/{mouse}",
    "mouse": mouse,
    "experiment_id": experiment_id,
    "dataset_name": f"ABC MERFISH {animal} {mouse.split('_')[1]}",
    "dataset_summary": (
      f"{sections} of a whole mouse brain MERFISH atlas (1,122 genes) with cell types and cell boundaries."
    ),
    "dataset_description": (
      f"{sections} on one coverslip from {animal} of the Zhuang lab whole mouse brain MERFISH atlas (Zhang et al. "
      "2023), with a 1,122-gene panel. The DAPI images are stitched into one image, the transcripts are assigned to "
      "the cell boundary they lie in, and the cell types come from the Allen Brain Cell Atlas taxonomy (class, "
      "subclass, supertype, cluster)."
    ),
    # every ontology name is the label of its id on EBI OLS4, checked on 2026-11-30
    "organism": "Mus musculus",
    "organism_ontology_term_id": "NCBITaxon:10090",
    "assay": "MERFISH",
    "assay_ontology_term_id": "EFO:0008992",
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
  }


DATASETS = [
  # 4 sections, at most 943 fields of view
  section("mouse1_coronal", "220422_wb3_co1_1B_6z18R_merfish5", "mouse 1", "Coronal sections"),
  # 4 sections, at most 1,232 fields of view
  section("mouse2_coronal", "220601_wb3_co2_1_5z18R2bd_merfish5", "mouse 2", "Coronal sections"),
  # 1 section, at most 2,057 fields of view
  section("mouse3_sagittal", "220609_wb3_sa1_1_5z18R_merfish5", "mouse 3", "A sagittal section"),
  # 1 section, at most 1,250 fields of view
  section("mouse4_sagittal", "220912_wb3_sa2_2_5z18R_merfish5", "mouse 4", "A sagittal section"),
]

SHARED = {
  "output_raw": "$id/raw.spatialdata.zarr",
}

if __name__ == "__main__":
  args = helpers.parse_args(__doc__)
  helpers.launch_datasets("spatial/load_allen_brain_cell_atlas_merfish", DATASETS, SHARED, "spatial", args)
