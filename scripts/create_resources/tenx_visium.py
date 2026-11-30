# /// script
# requires-python = ">=3.12"
# dependencies = ["pyyaml"]
# ///
"""Load the 10x Visium datasets on de.NBI and publish them to LaminDB.

The 20 datasets are 10x Genomics demonstration datasets, each the Space Ranger output of one
capture area: the filtered feature-barcode matrix and the spatial tarball, with an H&E image or,
for the prostate cancer and melanoma sections, an immunofluorescence image. They hold counts per
spot and an image only, so their ground truth level is `minimal`.

The assay follows the chemistry Space Ranger records in the matrix (`chemistry_description`)
and the number of spots of the capture area: "Spatial 3' v1" on a slide with 4,992 spots is
Visium V1 (11 datasets, sections placed on the slide by hand), "Visium V4 Slide" with 4,992 spots
is CytAssist 6.5 mm (2) and "Visium V5 Slide" with 14,336 spots is CytAssist 11 mm (7).

None of them is `large`. On the mouse brain coronal section (2,310 spots, 19,465 genes in the
matrix) the loader took 6 s and 0.8 GB of memory and wrote a 29 MB store. The two inputs of a
dataset are 15.5 MB (olfactory bulb) to 118 MB (colorectal cancer) together, and an 11 mm capture
area has at most 14,336 spots, well within the 50 GB of the loader's `midmem` label.

Run from the root of the repository:

    uv run scripts/create_resources/tenx_visium.py [--ids tenx_visium/visium/human_heart] [--dry-run]
"""

import helpers

TENX = "https://cf.10xgenomics.com/samples/spatial-exp"


def space_ranger(path):
  """The filtered feature-barcode matrix and spatial tarball of a 10x Genomics dataset."""
  sample = path.split("/")[-1]
  return {
    "input_expression": f"{TENX}/{path}/{sample}_filtered_feature_bc_matrix.h5",
    "input_spatial": f"{TENX}/{path}/{sample}_spatial.tar.gz",
  }


# every ontology name is the label of its id on EBI OLS4, checked on 2026-11-30
HUMAN = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}
MOUSE = {"organism": "Mus musculus", "organism_ontology_term_id": "NCBITaxon:10090"}
V1 = {"assay": "Visium Spatial Gene Expression V1", "assay_ontology_term_id": "EFO:0022857"}
CYTASSIST_6_5MM = {"assay": "Visium CytAssist Spatial Gene Expression, 6.5mm", "assay_ontology_term_id": "EFO:0022859"}
CYTASSIST_11MM = {"assay": "Visium CytAssist Spatial Gene Expression, 11mm", "assay_ontology_term_id": "EFO:0022860"}

DATASETS = [
  {
    "id": "tenx_visium/visium/mouse_brain_coronal",
    **space_ranger("2.0.0/CytAssist_FFPE_Mouse_Brain_Rep1"),
    "dataset_name": "10X Visium - Mouse Brain Coronal",
    "dataset_url": "https://www.10xgenomics.com/datasets/mouse-brain-coronal-section-1-ffpe-2-standard",
    "dataset_reference": "10x2022brain",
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
    **MOUSE,
    **CYTASSIST_6_5MM,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_colorectal_cancer",
    **space_ranger("2.0.1/CytAssist_11mm_FFPE_Human_Colorectal_Cancer"),
    "dataset_name": "10X Visium - Human Colorectal Cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-colorectal-cancer-11-mm-capture-area-ffpe-2-standard",
    "dataset_reference": "10x2023colorectal",
    "dataset_summary": (
      "Gene expression library of Human Colorectal Cancer (CytAssist FFPE) using the Human Whole Transcriptome "
      "Probe Set"
    ),
    "dataset_description": (
      "The tissue was sectioned as described in the Visium CytAssist Spatial Gene Expression for FFPE Tissue "
      "Preparation Guide (CG000518). Tissue section of 5 µm was placed on a standard glass slide, then stained "
      "following the Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol "
      "(CG000520). The glass slide with tissue section was processed via Visium CytAssist instrument to "
      "transfer analytes to a Visium CytAssist Spatial Gene Expression Slide v2, with 11 mm capture areas "
      "following the Visium CytAssist Spatial Gene Expression Reagent Kits User Guide (CG000495)."
    ),
    **HUMAN,
    **CYTASSIST_11MM,
    "tissue": "colorectum",
    "tissue_ontology_term_id": "UBERON:0012652",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_heart",
    **space_ranger("1.0.0/V1_Human_Heart"),
    "dataset_name": "10X Visium - Human Heart",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-heart-1-standard-1-0-0",
    "dataset_reference": "10x2019heart",
    "dataset_summary": "V1_Human_Heart",
    "dataset_description": (
      "10x Genomics obtained fresh frozen human heart tissue from BioIVT Asterand. The tissue was embedded and "
      "cryosectioned as described in Visium Spatial Protocols - Tissue Preparation Guide Demonstrated Protocol "
      "(CG000240). Tissue sections of 10 µm thickness were placed on Visium Gene Expression Slides."
    ),
    **HUMAN,
    **V1,
    "tissue": "heart",
    "tissue_ontology_term_id": "UBERON:0000948",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/mouse_embryo",
    **space_ranger("2.1.0/CytAssist_11mm_FFPE_Mouse_Embryo"),
    "dataset_name": "10X Visium - Mouse Embryo",
    "dataset_url": "https://www.10xgenomics.com/datasets/visium-cytassist-mouse-embryo-11-mm-capture-area-ffpe-2-standard",
    "dataset_reference": "10x2023embryo",
    "dataset_summary": (
      "Gene expression library of Mouse Embryo (CytAssist FFPE) using the Mouse Whole Transcriptome Probe Set"
    ),
    "dataset_description": (
      "The tissue was sectioned as described in Visium CytAssist Spatial Gene Expression for FFPE Tissue "
      "Preparation Guide Demonstrated Protocol CG000518. Tissue sections of 5 µm was placed on a standard glass "
      "slide, and H&E-stained following deparaffinization. Sections were coverslipped with 85% glycerol, "
      "imaged, decoverslipped, followed by dehydration & decrosslinking (Demonstrated Protocol CG000520). The "
      "glass slide with the tissue section was processed with the Visium CytAssist instrument to transfer "
      "analytes to a Visium CytAssist Spatial Gene Expression slide (11 mm Capture Area). The probe extension "
      "and library construction steps follow the standard Visium for FFPE workflow outside of the instrument."
    ),
    **MOUSE,
    **CYTASSIST_11MM,
    "tissue": "embryo",
    "tissue_ontology_term_id": "UBERON:0000922",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": False,
  },
  {
    "id": "tenx_visium/visium/mouse_olfactory_bulb",
    **space_ranger("1.3.0/Visium_Mouse_Olfactory_Bulb"),
    "dataset_name": "10X Visium - Mouse Olfactory Bulb",
    "dataset_url": "https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard-1",
    "dataset_reference": "10x2022olfactory",
    "dataset_summary": "10X Genomics obtained fresh frozen mouse olfactory bulb tissue from BioIVT.",
    "dataset_description": (
      "The tissue was embedded and cryosectioned as described in Visium Spatial Protocols Tissue Preparation "
      "Guide (Demonstrated Protocol CG000240). Tissue sections of 10µm were placed on Visium Gene Expression "
      "slides, then fixed and stained following Methanol Fixation, H&E Staining & Imaging for Visium Spatial "
      "Protocols (CG000160)."
    ),
    **MOUSE,
    **V1,
    "tissue": "olfactory bulb",
    "tissue_ontology_term_id": "UBERON:0002264",
    "spot_filter_min_genes": 200,
    "gene_filter_min_spots": 30,
    "remove_mitochondrial": False,
  },
  {
    "id": "tenx_visium/visium/human_breast_cancer_1",
    **space_ranger("1.2.0/Parent_Visium_Human_BreastCancer"),
    "dataset_name": "10X Visium - Human Breast Cancer 1",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-breast-cancer-whole-transcriptome-analysis-1-standard-1-2-0",
    "dataset_reference": "10x2020breast",
    "dataset_summary": "Whole transcriptome analysis, Adult Human Breast Cancer (Visium)",
    "dataset_description": (
      "10X Genomics obtained fresh frozen human Invasive Lobular Carcinoma breast tissue from BioIVT Asterand. "
      "The tissue was embedded and cryosectioned as described in Visium Spatial Protocols Tissue Preparation "
      "Guide Demonstrated Protocol (CG000240). Tissue sections of 10µm were placed on Visium Gene Expression "
      "slides and fixed and stained following Methanol Fixation, H&E Staining & Imaging for Visium Spatial "
      "Protocols (CG000160)."
    ),
    **HUMAN,
    **V1,
    "tissue": "breast",
    "tissue_ontology_term_id": "UBERON:0000310",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_lymph_node",
    **space_ranger("1.0.0/V1_Human_Lymph_Node"),
    "dataset_name": "10X Visium - Human Lymph Node",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-0-0",
    "dataset_reference": "10x2019lymph",
    "dataset_summary": "Whole transcriptome analysis, Human Lymph Node",
    "dataset_description": (
      "10x Genomics obtained fresh frozen human lymph node from BioIVT Asterand. The tissue was embedded and "
      "cryosectioned as described in Visium Spatial Protocols - Tissue Preparation Guide Demonstrated Protocol "
      "(CG000240). Tissue sections of 10 µm thickness were placed on Visium Gene Expression Slides."
    ),
    **HUMAN,
    **V1,
    "tissue": "lymph node",
    "tissue_ontology_term_id": "UBERON:0000029",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_normal_prostate",
    **space_ranger("1.3.0/Visium_FFPE_Human_Normal_Prostate"),
    "dataset_name": "10X Visium - Human Normal Prostate",
    "dataset_url": "https://www.10xgenomics.com/datasets/normal-human-prostate-ffpe-1-standard-1-3-0",
    "dataset_reference": "10x2021prostate",
    "dataset_summary": (
      "Gene expression library of Human Normal Prostate (Visium FFPE) using the Human Whole Transcriptome Probe "
      "Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human prostate tissue from Indivumed Human Tissue Specimens. The tissue was "
      "sectioned as described in Visium Spatial Gene Expression for FFPE – Tissue Preparation Guide "
      "Demonstrated Protocol (CG000408). Tissue sections of 5 µm were placed on Visium Gene Expression slides, "
      "then stained following Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol "
      "(CG000409)."
    ),
    **HUMAN,
    **V1,
    "tissue": "prostate gland",
    "tissue_ontology_term_id": "UBERON:0002367",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 30,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_prostate_cancer",
    **space_ranger("1.3.0/Visium_FFPE_Human_Prostate_IF"),
    "dataset_name": "10X Visium - Human Prostate Cancer",
    "dataset_url": (
      "https://www.10xgenomics.com/datasets/"
      "human-prostate-cancer-adjacent-normal-section-with-if-staining-ffpe-1-standard"
    ),
    "dataset_reference": "10x2022prostate",
    "dataset_summary": (
      "Gene expression library of Human Prostate Cancer (Visium FFPE) with an IF image using the Human Whole "
      "Transcriptome Probe Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human prostate tissue from Indivumed Human Tissue Specimens. Original "
      "diagnosis with adenocarcinoma. The tissue was sectioned as described in Visium Spatial Gene Expression "
      "for FFPE Tissue Preparation Guide Demonstrated Protocol (CG000408). Tissue sections of 10 µm were placed "
      "on Visium Gene Expression slides, then stained following Deparaffinization, Decrosslinking, "
      "Immunofluorescence Staining & Imaging Demonstrated Protocol (CG000410)."
    ),
    **HUMAN,
    **V1,
    "tissue": "prostate gland",
    "tissue_ontology_term_id": "UBERON:0002367",
    "stain": "if",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_cerebellum",
    **space_ranger("1.2.0/Parent_Visium_Human_Cerebellum"),
    "dataset_name": "10X Visium - Adult Human Cerebellum",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-cerebellum-whole-transcriptome-analysis-1-standard-1-2-0",
    "dataset_reference": "10x2020cerebellum",
    "dataset_summary": "Human Cerebellum Whole Transcriptome Analysis",
    "dataset_description": (
      "10X Genomics obtained fresh frozen human cerebellum tissue from BioIVT Asterand. The tissue was embedded "
      "and cryosectioned as described in Visium Spatial Protocols Tissue Preparation Guide (Demonstrated "
      "Protocol CG000240). Tissue sections of 10µm were placed on Visium Gene Expression slides and fixed and "
      "stained following Methanol Fixation, H&E Staining & Imaging for Visium Spatial Protocols (CG000160)."
    ),
    **HUMAN,
    **V1,
    "tissue": "cerebellum",
    "tissue_ontology_term_id": "UBERON:0002037",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/mouse_kidney_v1",
    **space_ranger("1.1.0/V1_Mouse_Kidney"),
    "dataset_name": "10X Visium - Mouse Kidney 1",
    "dataset_url": "https://www.10xgenomics.com/datasets/mouse-kidney-section-coronal-1-standard-1-1-0",
    "dataset_reference": "10x2020kidney",
    "dataset_summary": "Mouse Kidney Whole Transcriptome Analysis",
    "dataset_description": (
      "10x Genomics obtained fresh frozen mouse kidney tissue from BioIVT Asterand. The tissue was embedded and "
      "cryosectioned as described in Visium Spatial Protocols - Tissue Preparation Guide Demonstrated Protocol "
      "(CG000240). Tissue sections of 10 µm thickness from a slice of the coronal plane were placed on Visium "
      "Gene Expression slides, then stained following the Methanol Fixation, H&E Staining & Imaging "
      "Demonstrated Protocol (CG000160)."
    ),
    **MOUSE,
    **V1,
    "tissue": "kidney",
    "tissue_ontology_term_id": "UBERON:0002113",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 30,
    "remove_mitochondrial": False,
  },
  {
    "id": "tenx_visium/visium/human_lung_cancer",
    **space_ranger("2.0.1/CytAssist_11mm_FFPE_Human_Lung_Cancer"),
    "dataset_name": "10X Visium - Human Lung Cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-lung-cancer-11-mm-capture-area-ffpe-2-standard",
    "dataset_reference": "10x2023lung",
    "dataset_summary": (
      "Gene expression library of Human Lung Cancer (CytAssist FFPE) using the Human Whole Transcriptome Probe "
      "Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human lung cancer tissue from Avaden Biosciences. The tissue was sectioned as "
      "described in the Visium CytAssist Spatial Gene Expression for FFPE Tissue Preparation Guide (CG000518). "
      "Tissue section of 5 µm was placed on a standard glass slide, then stained following the "
      "Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol (CG000520). The glass "
      "slide with tissue section was processed via Visium CytAssist instrument to transfer analytes to a Visium "
      "CytAssist Spatial Gene Expression Slide v2, with 11 mm capture areas following the Visium CytAssist "
      "Spatial Gene Expression Reagent Kits User Guide (CG000495)."
    ),
    **HUMAN,
    **CYTASSIST_11MM,
    "tissue": "lung",
    "tissue_ontology_term_id": "UBERON:0002048",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_brain_cancer",
    **space_ranger("2.0.1/CytAssist_11mm_FFPE_Human_Glioblastoma"),
    "dataset_name": "10X Visium - Human Brain Cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-brain-cancer-11-mm-capture-area-ffpe-2-standard",
    "dataset_reference": "10x2023brain",
    "dataset_summary": (
      "Gene expression library of Human Glioblastoma (CytAssist FFPE) using the Human Whole Transcriptome Probe "
      "Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human brain cancer tissue from Avaden Biosciences. The tissue was sectioned "
      "as described in the Visium CytAssist Spatial Gene Expression for FFPE - Tissue Preparation Guide "
      "(CG000518). Tissue section of 5 µm was placed on a standard glass slide, then stained following the "
      "Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol (CG000520). The glass "
      "slide with tissue section was processed via Visium CytAssist instrument to transfer analytes to a Visium "
      "CytAssist Spatial Gene Expression Slide v2, with 11 mm capture areas following the Visium CytAssist "
      "Spatial Gene Expression Reagent Kits User Guide (CG000495)."
    ),
    **HUMAN,
    **CYTASSIST_11MM,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 100,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_kidney",
    **space_ranger("2.0.1/CytAssist_11mm_FFPE_Human_Kidney"),
    "dataset_name": "10X Visium - Human Kidney",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-kidney-11-mm-capture-area-ffpe-2-standard",
    "dataset_reference": "10x2023kidney",
    "dataset_summary": (
      "Gene expression library of Human Kidney (CytAssist FFPE) using the Human Whole Transcriptome Probe Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human kidney tissue from Avaden Biosciences. The tissue was sectioned as "
      "described in the Visium CytAssist Spatial Gene Expression for FFPE – Tissue Preparation Guide "
      "(CG000518). Tissue section of 5 µm was placed on a standard glass slide, then stained following the "
      "Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol (CG000520). The glass "
      "slide with tissue section was processed via Visium CytAssist instrument to transfer analytes to a Visium "
      "CytAssist Spatial Gene Expression Slide v2, with 11 mm capture areas following the Visium CytAssist "
      "Spatial Gene Expression Reagent Kits User Guide (CG000495)."
    ),
    **HUMAN,
    **CYTASSIST_11MM,
    "tissue": "kidney",
    "tissue_ontology_term_id": "UBERON:0002113",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_intestinal_cancer",
    **space_ranger("1.3.0/Visium_FFPE_Human_Intestinal_Cancer"),
    "dataset_name": "10X Visium - Human Intestine Cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-intestine-cancer-1-standard",
    "dataset_reference": "10x2022intestine",
    "dataset_summary": (
      "Gene expression library of Human Intestinal Cancer (Visium FFPE) using the Human Whole Transcriptome "
      "Probe Set"
    ),
    "dataset_description": (
      "5 µm section from Human Intestinal Cancer. FFPE tissue purchased from BioIVT Asterand Human Tissue "
      "Specimens. Libraries were prepared following the Visium Spatial Gene Expression Reagent Kits for FFPE "
      "User Guide (CG000407 Rev A)."
    ),
    **HUMAN,
    **V1,
    "tissue": "intestine",
    "tissue_ontology_term_id": "UBERON:0000160",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 30,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_skin_melanoma",
    **space_ranger("2.0.0/CytAssist_FFPE_Human_Skin_Melanoma"),
    "dataset_name": "10X Visium - Human Skin Melanoma",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-melanoma-if-stained-ffpe-2-standard",
    "dataset_reference": "10x2022melanoma",
    "dataset_summary": (
      "Gene expression library of Human Skin Melanoma (CytAssist FFPE) using the Human Whole Transcriptome "
      "Probe Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE Human Melanoma tissue blocks from Avaden Biosciences. The tissue was "
      "sectioned as described in Visium CytAssist Spatial Gene Expression for FFPE Tissue Preparation Guide "
      "Demonstrated Protocol (CG000518). Tissue sections of 5 µm was placed on a standard glass slide, "
      "deparaffinized followed by immunofluorescence (IF) staining. Sections were coverslipped with 85% "
      "glycerol, imaged, decoverslipped, followed by dehydration & decrosslinking Demonstrated Protocol "
      "(CG000519). The glass slide with tissue section was processed via Visium CytAssist instrument to "
      "transfer analytes to a Visium CytAssist Spatial Gene Expression slide. The probe extension and library "
      "construction steps follow the standard Visium for FFPE workflow outside of the instrument."
    ),
    **HUMAN,
    **CYTASSIST_6_5MM,
    # the site of the melanoma is not recorded; "skin" is from the dataset's name
    "tissue": "skin of body",
    "tissue_ontology_term_id": "UBERON:0002097",
    # the tissue image is an immunofluorescence image (dark background, three stains), and the
    # tarball has the fluorescence intensities per spot
    "stain": "if",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_cervical_cancer",
    **space_ranger("1.3.0/Visium_FFPE_Human_Cervical_Cancer"),
    "dataset_name": "10X Visium - Human Cervical Cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/human-cervical-cancer-1-standard",
    "dataset_reference": "10x2022cervical",
    "dataset_summary": (
      "Gene expression library of Human Cervical Cancer (Visium FFPE) using the Human Whole Transcriptome Probe "
      "Set"
    ),
    "dataset_description": (
      "5 µm section from squamous cell carcinoma of human cervical cancer. FFPE tissue purchased from Discovery "
      "Life Sciences."
    ),
    **HUMAN,
    **V1,
    "tissue": "uterine cervix",
    "tissue_ontology_term_id": "UBERON:0000002",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/visium/human_breast_cancer_2",
    **space_ranger("1.3.0/Visium_FFPE_Human_Breast_Cancer"),
    "dataset_name": "10X Visium - Human Breast Cancer 2",
    "dataset_url": (
      "https://www.10xgenomics.com/datasets/"
      "human-breast-cancer-ductal-carcinoma-in-situ-invasive-carcinoma-ffpe-1-standard-1-3-0"
    ),
    "dataset_reference": "10x2021breast",
    "dataset_summary": (
      "Gene expression library of Human Breast Cancer (Visium FFPE) using the Human Whole Transcriptome Probe "
      "Set"
    ),
    "dataset_description": (
      "10x Genomics obtained FFPE human breast tissue from BioIVT Asterand Human Tissue Specimens. The tissue "
      "was annotated with Ductal Carcinoma In Situ, Invasive Carcinoma. The tissue was sectioned as described "
      "in Visium Spatial Gene Expression for FFPE - Tissue Preparation Guide Demonstrated Protocol (CG000408). "
      "Tissue sections of 5 µm were placed on Visium Gene Expression slides, then stained following "
      "Deparaffinization, H&E Staining, Imaging & Decrosslinking Demonstrated Protocol (CG000409)."
    ),
    **HUMAN,
    **V1,
    "tissue": "breast",
    "tissue_ontology_term_id": "UBERON:0000310",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/post_xenium/human_colon_cancer",
    **space_ranger("2.1.0/CytAssist_FFPE_Human_Colon_Post_Xenium_Rep1"),
    "dataset_name": "10X Post Xenium - Human Colon",
    "dataset_url": (
      "https://www.10xgenomics.com/datasets/visium-cytassist-gene-expression-libraries-of-post-xenium-human-"
      "colon-cancer-ffpe-using-the-human-whole-transcriptome-probe-set-2-standard"
    ),
    "dataset_reference": "10x2023colon",
    "dataset_summary": (
      "Gene expression library of Post Xenium Human Colon Cancer (CytAssist FFPE) using the Human Whole "
      "Transcriptome Probe Set - Replicate 1"
    ),
    "dataset_description": (
      "This dataset is provided as part of the Technical Note: Post-Xenium In Situ Applications: "
      "Immunofluorescence, H&E, and Visium CytAssist Spatial Gene Expression (CG000709). Post-Xenium samples "
      "were compared to controls (samples not processed through the Xenium workflow) using 5 µm (FFPE) serial "
      "sections."
    ),
    **HUMAN,
    **CYTASSIST_11MM,
    "tissue": "colon",
    "tissue_ontology_term_id": "UBERON:0001155",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": True,
  },
  {
    "id": "tenx_visium/post_xenium/mouse_brain",
    **space_ranger("2.1.0/CytAssist_FreshFrozen_Mouse_Brain_Post_Xenium_Rep1"),
    "dataset_name": "10X Post Xenium - Mouse Brain",
    "dataset_url": (
      "https://www.10xgenomics.com/datasets/visium-cytassist-gene-expression-libraries-of-post-xenium-mouse-"
      "brain-ff-using-the-mouse-whole-transcriptome-probe-set-2-standard"
    ),
    "dataset_reference": "10x2023mousebrain",
    "dataset_summary": (
      "Gene expression library of Post Xenium Mouse Brain (CytAssist Fresh Frozen) using the Mouse Whole "
      "Transcriptome Probe Set - Replicate 1"
    ),
    "dataset_description": (
      "This dataset is provided as part of the Technical Note: Post-Xenium In Situ Applications: "
      "Immunofluorescence, H&E, and Visium CytAssist Spatial Gene Expression (CG000709). Post-Xenium samples "
      "were compared to controls (samples not processed through the Xenium workflow) using 10 µm fresh-frozen "
      "(FF) serial sections."
    ),
    **MOUSE,
    **CYTASSIST_11MM,
    "tissue": "brain",
    "tissue_ontology_term_id": "UBERON:0000955",
    "spot_filter_min_genes": 100,
    "gene_filter_min_spots": 50,
    "remove_mitochondrial": False,
  },
]

SHARED = {
  "output_raw": "$id/raw.spatialdata.zarr",
}

if __name__ == "__main__":
  args = helpers.parse_args(__doc__)
  helpers.launch_datasets("spatial/load_tenx_visium", DATASETS, SHARED, "spatial", args)
