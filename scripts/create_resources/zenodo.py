# /// script
# requires-python = ">=3.12"
# dependencies = ["pyyaml"]
# ///
"""Load the spatial datasets stored as h5ad files on Zenodo on de.NBI and publish them to LaminDB.

24 datasets of six technologies: Visium, DBiT-seq, MERFISH, seqFISH, Slide-seqV2 and Stereo-seq.
The Zenodo records re-host files of many studies, so nothing here says where a dataset comes
from: its URL, references, licence and the source of every item (the counts, the positions, the
tissue image and each annotation) are in its audit file, `audits/<id>.yaml`, which the launch
merges in. The h5ad files keep their counts, coordinates and labels in different places, so each
dataset says here where, what an observation is (a cell, or a spot, bead or bin), the radius of
its circle in the units of the coordinates and, where known, the size of a unit.

Not included: the Slide-seqV2 mouse cortex (no counts, and a part of the hippocampus puck, whose
beads get its cell types) and the two STARmap datasets (their values are not counts). The seqFISH
file holds one section imaged in two planes, so it is two datasets, one per plane.

None of them is `large`: the largest table is 53,208 beads before the filters, and the loader took
at most 1.3 GB of memory on the branch that first loaded them.

Run from the root of the repository:

    uv run scripts/create_resources/zenodo.py [--ids zenodo/seqfish/mouse_organogenesis_z2] [--dry-run]
"""

import helpers

ZENODO = "https://zenodo.org/records/12785822/files"

# every ontology name is the label of its id on EBI OLS4, checked on 2026-11-28 and 2026-11-30;
# where the source is unsure about a tissue or assay version, the broader term is used
HUMAN = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}
MOUSE = {"organism": "Mus musculus", "organism_ontology_term_id": "NCBITaxon:10090"}

# ---------------------------------------------------------------------------------------- Visium
#
# Kuppe et al. (2022). The slides are PN-1000187 (Visium Spatial Gene Expression V1), and both
# samples were taken at the left ventricular free wall (Supplementary Table 1; CELLxGENE gives the
# same two terms): see the audit files. The H&E image comes from uns['spatial'].
KUPPE = {
  "dataset_summary": "Gene expression library of human heart using 10x Visium.",
  "dataset_description": (
    "Frozen heart samples were embedded in OCT (Tissue-Tek) and cryosectioned (Thermo Cryostar). The 10-µm "
    "section was placed on the pre-chilled Optimization slides (Visium, 10X Genomics, PN-1000193) and the "
    "optimal lysis time was determined. The tissues were treated as recommended by 10X Genomics and the "
    "optimization procedure showed an optimal permeabilization time of 12 or 18 min of digestion and release "
    "of RNA from the tissue slide. Spatial gene expression slides (Visium, 10X Genomics, PN-1000187) were used "
    "for spatial transcriptomics following the Visium User Guides"
  ),
  **HUMAN,
  "assay": "Visium Spatial Gene Expression V1",
  "assay_ontology_term_id": "EFO:0022857",
  "tissue": "heart left ventricle",
  "tissue_ontology_term_id": "UBERON:0002084",
  "observation_unit": "spot",
  "obs_columns": ["array_row", "array_col"],
  "stain": "he",
  "spot_filter_min_genes": 200,
  "gene_filter_min_spots": 50,
  "remove_mitochondrial": True,
}

# -------------------------------------------------------------------------------------- DBiT-seq
#
# Liu et al. (2020). The coordinates are the indices of the barcoding channels (1-50), one unit
# per grid step. Each file was matched to its GEO sample by comparing counts (see the audit
# files), and GEO gives the channel width of each sample (50, 25 or 10 µm). The publication says
# that the measured pixel size agrees with the channel width, but not whether neighbouring
# channels are one width apart, so the size of a grid step is not known:
# micrometers_per_unit is left out. radius 0.5 is half the grid step (the median nearest-neighbour
# distance is 1), which assumes that neighbouring pixels touch. Only a computed leiden clustering
# exists: no annotations.
DBITSEQ = {
  "dataset_summary": "High-Spatial-Resolution Multi-Omics Sequencing via Deterministic Barcoding in Tissue.",
  **MOUSE,
  "assay": "DBiT-seq",
  "assay_ontology_term_id": "EFO:0920106",
  "observation_unit": "spot",
  "radius": 0.5,
  "spot_filter_min_genes": 10,
  "gene_filter_min_spots": 50,
  "remove_mitochondrial": True,
}

# --------------------------------------------------------------------------------------- MERFISH
#
# Fang et al. (2022). cluster_L1/L2/L3 are cell types at three levels: cell_type is cluster_L2;
# whether the other two are kept is up to the audit (as annotation_columns). X holds the counts
# (row sums equal obs n_counts). The coordinates (obsm['spatial'] = obs global.x, global.y) look
# like micrometers (fairly sure, not verified). radius 5 is a nominal cell radius of 5 µm, taking
# the coordinates as µm (not verified).
MERFISH = {
  "assay": "MERFISH",
  "assay_ontology_term_id": "EFO:0008992",
  "observation_unit": "cell",
  "radius": 5,
  "cell_type_column": "cluster_L2",
  "spot_filter_min_genes": 10,
}
MERFISH_HUMAN_CORTEX = {
  **MERFISH,
  "dataset_summary": (
    "Spatially resolved profiling of human cerebral cortex using multiplexed error-robust fluorescence in situ "
    "hybridization (MERFISH)."
  ),
  **HUMAN,
  "tissue": "middle temporal gyrus",
  "tissue_ontology_term_id": "UBERON:0002771",
  # micrometers_per_unit is left out: the human sections are expanded ("expand" in the file
  # names), and whether the coordinates are in micrometers of the tissue or of the expanded gel is
  # not recorded
  "remove_mitochondrial": False,
}

# --------------------------------------------------------------------------------------- seqFISH
#
# Lohoff et al. (2022). One embryo imaged in two optical planes of the same section (obs names end
# in _z2 or _z5), split into one dataset per plane. celltype_mapped_refined holds the cell types;
# "Low quality" is not a cell type. The coordinates are rescaled (x within ±2.5, y within ±3.5)
# with no recorded scale: micrometers_per_unit is left out. radius 0.0165 is half the median
# within-plane nearest-neighbour distance (0.0337 in z2, 0.0330 in z5).
SEQFISH = {
  "input": f"{ZENODO}/seqfish.h5ad?download=1",
  "dataset_summary": "Single-cell spatial expression of mouse organogenesis.",
  **MOUSE,
  "assay": "seqFISH",
  "assay_ontology_term_id": "EFO:0008991",
  "tissue": "embryo",
  "tissue_ontology_term_id": "UBERON:0000922",
  "observation_unit": "cell",
  "radius": 0.0165,
  "cell_type_column": "celltype_mapped_refined",
  "cell_type_missing": ["Low quality"],
  "spot_filter_min_genes": 10,
  "gene_filter_min_spots": 10,
  "remove_mitochondrial": True,
}

# ----------------------------------------------------------------------------------- Slide-seqV2
#
# Stickels et al. (2021). Beads as spots. The coordinates are Slide-seq pixel units, thought to be
# about 0.65 µm (unsure), so micrometers_per_unit is left out. radius is half the median
# nearest-neighbour distance, measured on the file (the 10 µm beads are packed). Only a computed
# leiden clustering exists, except on the hippocampus puck.
SLIDESEQV2 = {
  "dataset_summary": "Highly sensitive spatial transcriptomics at near-cellular resolution with Slide-seqV2.",
  **MOUSE,
  "assay": "Slide-seqV2",
  "assay_ontology_term_id": "EFO:0030062",
  "observation_unit": "spot",
  "gene_filter_min_spots": 500,
  "remove_mitochondrial": True,
}

# ------------------------------------------------------------------------------------ Stereo-seq
#
# Wang et al. (2022). bin20 bins as spots. The counts are in layers['raw_counts']; X and
# layers['counts'] hold transformed values. annotation is a tissue annotation per bin, stored as
# spatial_domain. The coordinates are a registered, rotated and centred frame in bin units (median
# nearest-neighbour distance 1); a bin20 is 10 µm wide if the DNB pitch is 500 nm, which is not
# recorded, so micrometers_per_unit is left out. radius 0.5 is half the bin width. The genes are
# FlyBase symbols without ids; the mitochondrial genes of Drosophila start with "mt:", which
# remove_mitochondrial removes.
STEREOSEQ = {
  "dataset_summary": "Stereo-seq faithfully captures Drosophila spatial transcriptomes with high resolution.",
  "dataset_description": (
    "Drosophila has long been a successful model organism in multiple biomedical fields. Spatial gene "
    "expression patterns are critical for the understanding of complex pathways and interactions, whereas "
    "temporal gene expression changes are vital for studying highly dynamic physiological activities. "
    "Systematic studies in Drosophila are still impeded by the lack of spatiotemporal transcriptomic "
    "information. Here, utilizing spatial enhanced resolution omics-sequencing (Stereo-seq), we dissected the "
    "spatiotemporal transcriptomic changes of developing Drosophila with high resolution and sensitivity. "
    "(Data from an embryo collected 14-16 h after egg laying)"
  ),
  "organism": "Drosophila melanogaster",
  "organism_ontology_term_id": "NCBITaxon:7227",
  "assay": "Stereo-seq",
  "assay_ontology_term_id": "EFO:0920125",
  "tissue": "embryo",
  "tissue_ontology_term_id": "UBERON:0000922",
  "observation_unit": "spot",
  "radius": 0.5,
  "counts_layer": "raw_counts",
  "spatial_domain_column": "annotation",
  "spot_filter_min_genes": 10,
  "gene_filter_min_spots": 50,
  "remove_mitochondrial": True,
}
STEREOSEQ_FILE = "Stereo-seq_wang2022high_E14-16h_a_count_normal_stereoseq_data_whole_time_point"

DATASETS = [
  {
    "id": "zenodo/visium/human_heart_myocardial_infarction_1",
    "input": "https://zenodo.org/records/13328275/files/10X0018.h5ad?download=1",
    "dataset_name": "10X Visium - Human Heart MI 1",
    **KUPPE,
    # the disease is the suggested_obs of audits/zenodo/visium/human_heart_myocardial_infarction_1.yaml
    "disease": "myocardial infarction",
    "disease_ontology_term_id": "MONDO:0005068",
    # spot_diameter_fullres / 2 of uns['spatial']['10X0018']['scalefactors'], as the Visium loader uses
    "radius": 28.7935,
    # measured on the spot grid (array_row, array_col): neighbouring spot centres, 100 µm apart, are
    # 88.80 px apart
    "micrometers_per_unit": 1.126127,
  },
  {
    "id": "zenodo/visium/human_heart_myocardial_infarction_2",
    "input": "https://zenodo.org/records/13328275/files/10X009.h5ad?download=1",
    "dataset_name": "10X Visium - Human Heart MI 2",
    **KUPPE,
    # the disease is the suggested_obs of audits/zenodo/visium/human_heart_myocardial_infarction_2.yaml
    "disease": "myocardial infarction",
    "disease_ontology_term_id": "MONDO:0005068",
    # spot_diameter_fullres / 2 of uns['spatial']['10X009']['scalefactors']
    "radius": 28.8146,
    # measured on the spot grid: neighbouring spot centres, 100 µm apart, are 88.86 px apart
    "micrometers_per_unit": 1.125309,
  },
  {
    "id": "zenodo/dbitseq/mouse_e10_brain",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_E10_brain_gene_25um_data.h5ad?download=1",
    "dataset_name": "DBiT-seq - Mouse Brain (E10)",
    "dataset_description": (
      "Brain region of an E10 mouse embryo section profiled using DBiT-seq with 25 µm pixels (GEO sample "
      "GSM4189614)."
    ),
    **DBITSEQ,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
  },
  {
    "id": "zenodo/dbitseq/mouse_e10_eye",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_E10_eye_and_nearby_data.h5ad?download=1",
    "dataset_name": "DBiT-seq - Mouse Eye (E10)",
    "dataset_description": (
      "Eye region of an E10 mouse embryo section profiled using DBiT-seq with 10 µm pixels (GEO sample "
      "GSM4096261)."
    ),
    **DBITSEQ,
    # the section also holds the tissue around the eye ("eye_and_nearby"). No page names GEO sample
    # 10t as the eye sample: the label is the re-hosted file's, and the publication's figures for
    # its 10 µm eye experiment (22,969 genes) match this sample (see the audit file)
    "tissue": "eye",
    "tissue_ontology_term_id": "UBERON:0000970",
  },
  {
    "id": "zenodo/dbitseq/mouse_e10_whole_body",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_E10_whole_gene_best_data.h5ad?download=1",
    "dataset_name": "DBiT-seq - Mouse Whole Body (E10)",
    "dataset_description": (
      "Section of an E10 mouse embryo profiled using DBiT-seq with 50 µm pixels (GEO sample GSM4096262)."
    ),
    **DBITSEQ,
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
  },
  {
    "id": "zenodo/dbitseq/mouse_e11_lower_body",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_E11_lower_body_data.h5ad?download=1",
    "dataset_name": "DBiT-seq - Mouse Lower Body (E11)",
    # "lower body" is the name of the re-hosted file; no page links GEO sample E11-2L to the
    # publication's lower body sample
    "dataset_description": (
      "Section of an E11 mouse embryo profiled using DBiT-seq with 25 µm pixels (GEO sample GSM4364243). The "
      "benchmark that re-hosts the file labels it as the lower body."
    ),
    **DBITSEQ,
    # unsure (UBERON:0002100 trunk is the closest region term), so the broader term
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
  },
  {
    "id": "zenodo/dbitseq/mouse_e11_1",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_GSM4364244_E11-FL-1L_gene_data.h5ad?download=1",
    # 50 channels of 10 µm cover a region of the embryo, not the whole body; which region is not
    # stated for GEO sample E11-FL-1L
    "dataset_name": "DBiT-seq - Mouse Embryo Region 1 (E11, 10 µm)",
    "dataset_description": (
      "Region of an E11 mouse embryo section profiled using DBiT-seq with 10 µm pixels (GEO sample GSM4364244)."
    ),
    **DBITSEQ,
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
  },
  {
    "id": "zenodo/dbitseq/mouse_e11_2",
    "input": f"{ZENODO}/DBiT-seq_liu2020high_GSM4364245_E11-FL-2L_gene_data.h5ad?download=1",
    # 50 channels of 10 µm cover a region of the embryo, not the whole body; which region is not
    # stated for GEO sample E11-FL-2L
    "dataset_name": "DBiT-seq - Mouse Embryo Region 2 (E11, 10 µm)",
    "dataset_description": (
      "Region of an E11 mouse embryo section profiled using DBiT-seq with 10 µm pixels (GEO sample GSM4364245)."
    ),
    **DBITSEQ,
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
  },
  {
    "id": "zenodo/merfish/human_cortex_1",
    "input": f"{ZENODO}/MERFISH_Fang2022Conservation_H18.06.006.MTG.250.expand.rep1_data.h5ad?download=1",
    "dataset_name": "MERFISH - Human Cortex 1",
    "dataset_description": (
      "Spatially resolved profiling of human cerebral cortex (middle temporal gyrus) replicate 1 using "
      "multiplexed error-robust fluorescence in situ hybridization (MERFISH) (250 gene panel)."
    ),
    **MERFISH_HUMAN_CORTEX,
    "gene_filter_min_spots": 100,
  },
  {
    "id": "zenodo/merfish/human_cortex_2",
    "input": f"{ZENODO}/MERFISH_Fang2022Conservation_H18.06.006.MTG.4000.expand.rep1_data.h5ad?download=1",
    "dataset_name": "MERFISH - Human Cortex 2",
    "dataset_description": (
      "Spatially resolved profiling of human cerebral cortex (middle temporal gyrus) replicate 1 using "
      "multiplexed error-robust fluorescence in situ hybridization (MERFISH) (4000 gene panel)."
    ),
    **MERFISH_HUMAN_CORTEX,
    "gene_filter_min_spots": 50,
  },
  {
    "id": "zenodo/merfish/human_cortex_3",
    "input": f"{ZENODO}/MERFISH_Fang2022Conservation_H18.06.006.MTG.4000.expand.rep2_data.h5ad?download=1",
    "dataset_name": "MERFISH - Human Cortex 3",
    "dataset_description": (
      "Spatially resolved profiling of human cerebral cortex (middle temporal gyrus) replicate 2 using "
      "multiplexed error-robust fluorescence in situ hybridization (MERFISH) (4000 gene panel)."
    ),
    **MERFISH_HUMAN_CORTEX,
    "gene_filter_min_spots": 50,
  },
  {
    "id": "zenodo/merfish/human_cortex_4",
    "input": f"{ZENODO}/MERFISH_Fang2022Conservation_H18.06.006.MTG.4000.expand.rep3_data.h5ad?download=1",
    "dataset_name": "MERFISH - Human Cortex 4",
    "dataset_description": (
      "Spatially resolved profiling of human cerebral cortex (middle temporal gyrus) replicate 3 using "
      "multiplexed error-robust fluorescence in situ hybridization (MERFISH) (4000 gene panel)."
    ),
    **MERFISH_HUMAN_CORTEX,
    "gene_filter_min_spots": 50,
  },
  {
    "id": "zenodo/merfish/mouse_cortex",
    "input": f"{ZENODO}/MERFISH_Fang2022Conservation_mouse1.AUD_TEA_VIS.242.unexpand_data.h5ad?download=1",
    "dataset_name": "MERFISH - Mouse Cortex",
    "dataset_summary": (
      "Spatially resolved profiling of mouse cerebral cortex using multiplexed error-robust fluorescence in situ "
      "hybridization (MERFISH)."
    ),
    "dataset_description": (
      "Spatially resolved profiling of mouse cerebral cortex (visual cortex (VIS), auditory cortex (AUD) and "
      "temporal association area (TEa) unexpanded sections) using multiplexed error-robust fluorescence in situ "
      "hybridization (MERFISH)."
    ),
    **MERFISH,
    **MOUSE,
    # the section spans auditory, temporal association and visual areas, so the common parent
    "tissue": "cerebral cortex",
    "tissue_ontology_term_id": "UBERON:0000956",
    # unexpanded section; micrometers judged fairly sure (median nearest-neighbour distance 12),
    # not verified against the publication
    "micrometers_per_unit": 1.0,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "zenodo/seqfish/mouse_organogenesis_z2",
    "dataset_name": "seqFISH - Mouse Organogenesis (z2)",
    "dataset_description": (
      "Sagittal sections from mouse embryo at the 8-12 ss was profiled by seqFISH. This dataset holds the cells "
      "segmented in the optical plane z2 of embryo 1."
    ),
    **SEQFISH,
    "obs_names_pattern": "_z2$",
  },
  {
    "id": "zenodo/seqfish/mouse_organogenesis_z5",
    "dataset_name": "seqFISH - Mouse Organogenesis (z5)",
    "dataset_description": (
      "Sagittal sections from mouse embryo at the 8-12 ss was profiled by seqFISH. This dataset holds the cells "
      "segmented in the optical plane z5 of embryo 1."
    ),
    **SEQFISH,
    "obs_names_pattern": "_z5$",
  },
  {
    "id": "zenodo/slideseqv2/mouse_olfactory_bulb_puck",
    "input": (
      f"{ZENODO}/Slide-seqV2_stickels2020highly_stickels2021highly_SlideSeqV2_Mouse_Olfactory_bulb_Puck_200127_15"
      "_data_whole.h5ad?download=1"
    ),
    "dataset_name": "Slide-seqV2 - Mouse Olfactory Bulb Puck",
    "dataset_description": "Gene expression library of mouse olfactory bulb puck profiled using Slide-seq V2.",
    **SLIDESEQV2,
    "tissue": "olfactory bulb",
    "tissue_ontology_term_id": "UBERON:0002264",
    # median nearest-neighbour distance 15.99
    "radius": 8.0,
    "spot_filter_min_genes": 10,
  },
  {
    "id": "zenodo/slideseqv2/mouse_cerebellum",
    "input": (
      f"{ZENODO}/Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_Cerebellum_SCP948"
      "_data_whole.h5ad?download=1"
    ),
    "dataset_name": "Slide-seqV2 - Mouse Cerebellum",
    "dataset_description": "Gene expression library of mouse cerebellum profiled using Slide-seq V2.",
    **SLIDESEQV2,
    # this puck is from Cable et al. (2022), not from Stickels et al.: see its audit file
    "dataset_summary": "The Slide-seqV2 mouse cerebellum puck of the RCTD cell type decomposition study.",
    "tissue": "cerebellum",
    "tissue_ontology_term_id": "UBERON:0002037",
    # median nearest-neighbour distance 15.05
    "radius": 7.53,
    "spot_filter_min_genes": 100,
  },
  {
    "id": "zenodo/slideseqv2/mouse_hippocampus_puck",
    "input": (
      f"{ZENODO}/Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_Hippocampus_Puck_200115_08"
      "_data_whole.h5ad?download=1"
    ),
    "dataset_name": "Slide-seqV2 - Mouse Hippocampus Puck",
    "dataset_description": (
      "Gene expression library of mouse hippocampus puck profiled using Slide-seq V2. The cell types of the "
      "beads are the cluster labels of the squidpy version of this puck (Palla et al. 2022), which labels the "
      "beads that passed its quality control."
    ),
    **SLIDESEQV2,
    "tissue": "hippocampal formation",
    "tissue_ontology_term_id": "UBERON:0002421",
    # median nearest-neighbour distance 15.30
    "radius": 7.65,
    # the cluster labels of the Slide-seqV2 mouse cortex file, which holds 41,786 of the 53,208
    # beads of this puck at the same coordinates
    "input_labels": (
      f"{ZENODO}/Slide-seqV2_stickels2020highly_palla2021squidpy_Slide-seqV2_Mouse_Cortex_data_whole.h5ad"
      "?download=1"
    ),
    "labels_column": "cluster",
    "spot_filter_min_genes": 200,
  },
  {
    "id": "zenodo/slideseqv2/mouse_somatosensory_cortex_puck",
    "input": (
      f"{ZENODO}/Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_SomatosensoryCortex_Puck"
      "_200306_03_data_whole.h5ad?download=1"
    ),
    "dataset_name": "Slide-seqV2 - Mouse Somatosensory Cortex Puck",
    "dataset_description": "Gene expression library of mouse somatosensory cortex puck profiled using Slide-seq V2.",
    **SLIDESEQV2,
    # whether the puck is of the primary somatosensory cortex (UBERON:0008933) is not recorded, so
    # the broader term
    "tissue": "somatosensory cortex",
    "tissue_ontology_term_id": "UBERON:0008930",
    # median nearest-neighbour distance 15.49
    "radius": 7.75,
    "spot_filter_min_genes": 200,
  },
  {
    "id": "zenodo/stereoseq/drosophila_embryo_e5_6",
    "input": f"{ZENODO}/{STEREOSEQ_FILE}_5.6.h5ad?download=1",
    "dataset_name": "Stereo-seq - Drosophila embryo E5_6",
    **STEREOSEQ,
  },
  {
    "id": "zenodo/stereoseq/drosophila_embryo_e6_3",
    "input": f"{ZENODO}/{STEREOSEQ_FILE}_6.3.h5ad?download=1",
    "dataset_name": "Stereo-seq - Drosophila embryo E6_3",
    **STEREOSEQ,
  },
  {
    "id": "zenodo/stereoseq/drosophila_embryo_e7",
    "input": f"{ZENODO}/{STEREOSEQ_FILE}_7.h5ad?download=1",
    "dataset_name": "Stereo-seq - Drosophila embryo E7",
    **STEREOSEQ,
  },
  {
    "id": "zenodo/stereoseq/drosophila_embryo_e9_1",
    "input": f"{ZENODO}/{STEREOSEQ_FILE}_9.1.h5ad?download=1",
    "dataset_name": "Stereo-seq - Drosophila embryo E9_1",
    **STEREOSEQ,
  },
  {
    "id": "zenodo/stereoseq/drosophila_embryo_e10",
    "input": f"{ZENODO}/{STEREOSEQ_FILE}_10.5.h5ad?download=1",
    "dataset_name": "Stereo-seq - Drosophila embryo E10",
    **STEREOSEQ,
  },
]

SHARED = {
  "output_raw": "$id/raw.spatialdata.zarr",
}

if __name__ == "__main__":
  args = helpers.parse_args(__doc__)
  helpers.launch_datasets("spatial/load_zenodo", DATASETS, SHARED, "spatial", args)
