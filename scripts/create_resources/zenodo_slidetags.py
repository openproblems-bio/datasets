# /// script
# requires-python = ">=3.12"
# dependencies = ["pyyaml"]
# ///
"""Load the Slide-tags datasets on de.NBI and publish them to LaminDB.

The four datasets of Russell et al. (2023) are tarballs on Zenodo with the 10x matrix of the
nuclei and the position and cell type of each nucleus. The nuclei are stored as circles of the
loader's default radius (5 µm) around their position, in micrometers. The licence, the source and
who made the counts, the positions and the cell types, and how, come from the audit file of each
dataset (`audits/<id>.yaml`).

None of them is `large`. The tarballs are 45 MB (melanoma) to 116 MB (human cortex), with 4,065
to 5,778 nuclei with a position. On the human cortex the loader took 7 s and 1.3 GB of memory and
wrote a 22 MB store, well within the 50 GB of its `midmem` label.

Run from the root of the repository:

    uv run scripts/create_resources/zenodo_slidetags.py [--ids zenodo_slidetags/slidetags/human_tonsil] [--dry-run]
"""

import helpers

ZENODO = "https://zenodo.org/records/12785822/files"

# every ontology name is the label of its id on EBI OLS4, checked on 2026-11-30; EFO has no
# Slide-tags term, so the assay is its parent
SLIDETAGS = {
  "dataset_summary": "Slide-tags enables single-nucleus barcoding for multimodal spatial genomics.",
  "assay": "spatial transcriptomics by high-throughput sequencing",
  "assay_ontology_term_id": "EFO:0030005",
  "spot_filter_min_genes": 200,
  "gene_filter_min_spots": 50,
}
HUMAN = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606", "remove_mitochondrial": True}
MOUSE = {"organism": "Mus musculus", "organism_ontology_term_id": "NCBITaxon:10090", "remove_mitochondrial": False}

DATASETS = [
  {
    "id": "zenodo_slidetags/slidetags/human_cortex",
    "input": f"{ZENODO}/slidetag_human_cortex.tar.gz?download=1",
    "dataset_name": "Slide-tags - Human Cortex",
    # the publication's figure is of a 100 mm2 region with 17,441 nuclei from a donor aged 78 years; this
    # dataset is the 5.5 x 5.5 mm run of Single Cell Portal study SCP2167 (4,065 nuclei with a position), and no
    # page says which donor it is from, so the donor is left out (see its audit file)
    "dataset_description": "A 5.5 x 5.5 mm region of the human prefrontal cortex was profiled by Slide-tags.",
    **SLIDETAGS,
    **HUMAN,
    "tissue": "prefrontal cortex",
    "tissue_ontology_term_id": "UBERON:0000451",
    # the disease is the suggested_obs of audits/zenodo_slidetags/slidetags/human_cortex.yaml
    "disease": "normal",
    "disease_ontology_term_id": "PATO:0000461",
  },
  {
    "id": "zenodo_slidetags/slidetags/human_skin_melanoma",
    "input": f"{ZENODO}/slidetag_human_skin_melanoma.tar.gz?download=1",
    # the id keeps "skin" from the old scripts; the sample is a lymph node metastasis
    "dataset_name": "Slide-tags - Human Melanoma Lymph Node Metastasis",
    "dataset_description": "A metastatic melanoma sample was profiled by Slide-tags.",
    **SLIDETAGS,
    **HUMAN,
    # the publication's methods: from a patient who underwent axillary lymphadenectomy for
    # metastatic melanoma, so not skin, despite the dataset's name
    "tissue": "axillary lymph node",
    "tissue_ontology_term_id": "UBERON:0001097",
    # the disease is the suggested_obs of audits/zenodo_slidetags/slidetags/human_skin_melanoma.yaml
    "disease": "melanoma",
    "disease_ontology_term_id": "MONDO:0005105",
  },
  {
    "id": "zenodo_slidetags/slidetags/human_tonsil",
    "input": f"{ZENODO}/slidetag_human_tonsil.tar.gz?download=1",
    "dataset_name": "Slide-tags - Human Tonsil",
    "dataset_description": "A human tonsil was profiled by Slide-tags.",
    **SLIDETAGS,
    **HUMAN,
    # the publication's methods: from a palatine tonsillectomy
    "tissue": "palatine tonsil",
    "tissue_ontology_term_id": "UBERON:0002373",
  },
  {
    "id": "zenodo_slidetags/slidetags/mouse_embryo",
    "input": f"{ZENODO}/slidetag_mouse_embryo.tar.gz?download=1",
    "dataset_name": "Slide-tags - Mouse Embryo",
    "dataset_description": (
      "A sagittal section of the brain of a mouse embryo at embryonic day 14 (E14) was profiled by Slide-tags."
    ),
    **SLIDETAGS,
    **MOUSE,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
  },
]

SHARED = {
  "output_raw": "$id/raw.spatialdata.zarr",
}

if __name__ == "__main__":
  args = helpers.parse_args(__doc__)
  helpers.launch_datasets("spatial/load_zenodo_slidetags", DATASETS, SHARED, "spatial", args)
