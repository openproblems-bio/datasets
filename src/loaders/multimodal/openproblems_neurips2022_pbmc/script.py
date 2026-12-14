import sys

import anndata as ad
import pandas as pd
from scipy import sparse

## VIASH START
par = {
  "input_mod1": "cite_rna_merged.h5ad",
  "input_mod2": "cite_prot_merged.h5ad",
  "mod1": "GEX",
  "mod2": "ADT",
  "dataset_id": "openproblems_neurips2022/pbmc_cite",
  "dataset_name": "OpenProblems NeurIPS2022 CITE-Seq",
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_url": "https://www.kaggle.com/competitions/open-problems-multimodal/data",
  "dataset_reference": None,
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "NOASSERTION",
  "dataset_license_url": None,
  "dataset_data_access": "open",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": None,
  "dataset_cell_filtering": "not_reported",
  "annotation_columns": None,
  "annotation_columns_source": None,
  "annotation_columns_method": None,
  "annotation_columns_source_description": None,
  "counts_source": "author",
  "counts_source_description": "Counted by the authors.",
  "batch_source": "author",
  "batch_source_description": "A batch is one donor on one day.",
  "cell_type_source": "author",
  "cell_type_method": "unknown",
  "cell_type_source_description": "Annotated by the authors.",
  "output": "output/raw.mudata.zarr",
}
meta = {
  "name": "openproblems_neurips2022_pbmc",
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import source_keys
from mudata_utils import MODALITIES, to_mudata

# the cell type of the cells whose cell type the competition did not release
HIDDEN = "hidden"

# where each key of the merged competition files is stored, per slot of the source; both files of a dataset have the
# cell metadata, which goes to the global obs
KEPT = {
  "obs": {
    "cell_type": f"obs['cell_type'], where '{HIDDEN}' is missing, with the values of the source in "
    "obs['author_cell_type']",
    "batch": "obs['batch']",
    "donor": "obs['donor_id']",
    "day": "obs['day']",
    "kaggle_dataset": "obs['kaggle_dataset']",
    "total_fragment_counts": "mod['atac'].obs['total_fragment_counts']",
  },
  "layers": {
    "counts": "mod[*].layers['counts']",
    # dsb takes the background from empty droplets, which the source does not have, so it cannot be computed again
    "dsb": "mod['prot'].layers['dsb']",
  },
}
ANALYSIS = "of the analysis of the competition, which the processing of the dataset does again"
HVG = f"a statistic of the selection of highly variable genes {ANALYSIS}"
# the keys of the source that the loader leaves out, and why
DROPPED = {
  "obs": {"log_total_fragment_counts": "the logarithm of total_fragment_counts, which is kept"},
  "var": {
    key: HVG
    for key in [
      "highly_variable", "means", "dispersions", "dispersions_norm", "highly_variable_nbatches",
      "highly_variable_intersection",
    ]
  },
  "uns": {
    "cell_type_colors": "the colours of the cell types in plots, which say nothing about the cells",
    "donor_colors": "the colours of the donors in plots, which say nothing about the cells",
    **{key: f"the parameters of a step {ANALYSIS}" for key in ["hvg", "neighbors", "pca", "umap", "lsi", "lsi_full"]},
  },
  "obsm": {key: f"an embedding {ANALYSIS}" for key in ["X_pca", "X_umap", "X_lsi", "X_lsi_full"]},
  "varm": {key: f"the loadings of an embedding {ANALYSIS}" for key in ["PCs", "LSI", "LSI_full"]},
  "obsp": {key: f"the neighbour graph {ANALYSIS}" for key in ["connectivities", "distances"]},
  "layers": {"clr": f"the counts normalised by a centred log-ratio transformation, {ANALYSIS}"},
}
RENAMED = {"donor": "donor_id"}

# The GEO series of the competition data, GSE305370, describes the assays as "the 10x Chromium Single Cell Multiome
# ATAC + Gene Expression technology (Multiome)" and "the 10x Genomics Single Cell Gene Expression with Feature Barcoding
# technology technology using the TotalSeq-B Human Universal Cocktail, V1.0 (CITEseq)". Terms as (label, term id),
# checked in the Ontology Lookup Service (https://www.ebi.ac.uk/ols4).
ASSAYS = {
  "ADT": ("CITE-seq (cell surface protein profiling)", "EFO:0030008"),
  "ATAC": ("10x multiome", "EFO:0030059"),
}


def stop(problems, heading):
  if problems:
    raise ValueError("\n".join([heading, *(f"- {problem}" for problem in problems)]))


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(par)
  # every cell of the source has a batch, and the cell type of most
  for item in ["batch", "cell_type"]:
    spec = dataset_metadata.ITEMS[item]
    problems += [
      f"--{key} is required: the source has {spec.what}"
      for key in dataset_metadata.provenance_keys(item, spec) if par.get(key) is None
    ]
  return problems


def read(path):
  print(f">> Reading '{path}'", flush=True)
  adata = ad.read_h5ad(path)
  source_keys.check(source_keys.keys(adata), KEPT, DROPPED)
  # X has the values that the competition normalised, which the processing of the dataset computes again
  adata.X = None
  adata.obs = adata.obs.drop(columns=[column for column in DROPPED["obs"] if column in adata.obs])
  adata.var = adata.var.drop(columns=[column for column in DROPPED["var"] if column in adata.var])
  for slot in ["uns", "obsm", "varm", "obsp", "layers"]:
    for key in DROPPED[slot]:
      getattr(adata, slot).pop(key, None)
  for key, value in adata.layers.items():
    if isinstance(value, sparse.csr_matrix):
      adata.layers[key] = sparse.csc_matrix(value)
  return adata


def harmonise(adata, mod):
  """Translate the cell metadata of a source to the columns of the raw format."""
  obs = adata.obs
  if "is_train" not in obs.columns:
    train_sets = ["train", "test_public"]
    obs["is_train"] = pd.Categorical(["train" if x in train_sets else "test" for x in obs["kaggle_dataset"]])
  obs["author_cell_type"] = obs["cell_type"]
  obs["cell_type"] = obs["cell_type"].astype(str).where(obs["cell_type"].astype(str) != HIDDEN).astype("category")
  label, term_id = ASSAYS[mod]
  obs["assay"] = label
  obs["assay_ontology_term_id"] = term_id
  obs["organism"] = "Homo sapiens"
  obs["organism_ontology_term_id"] = "NCBITaxon:9606"
  adata.obs = obs.rename(columns=RENAMED)
  adata.obs["donor_id"] = adata.obs["donor_id"].astype(str).astype("category")


stop(argument_problems(), "The arguments are invalid:")

adata_mod1 = read(par["input_mod1"])
adata_mod2 = read(par["input_mod2"])
for adata in [adata_mod1, adata_mod2]:
  harmonise(adata, par["mod2"])

# the gene expression features are named `<Ensembl id>_<gene symbol>`; the Multiome ones have no gene symbol
adata_mod1.var["feature_id"] = [str(s).split("_")[0] for s in adata_mod1.var.index]
adata_mod1.var["feature_name"] = [str(s).split("_", 1)[-1] for s in adata_mod1.var.index]
adata_mod1.var = adata_mod1.var.set_index("feature_id", drop=False)
adata_mod1.var.index.name = None

# proteins and peaks have no Ensembl id
adata_mod2.var["feature_id"] = adata_mod2.var.index.astype(str)
adata_mod2.var["feature_name"] = adata_mod2.var.index.astype(str)
adata_mod2.var.index.name = None

print(">> Combining the modalities", flush=True)
mdata = to_mudata({MODALITIES[par["mod1"]]: adata_mod1, MODALITIES[par["mod2"]]: adata_mod2}, par)
print(mdata, flush=True)

stop(
  dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(mdata))),
  "The dataset metadata is invalid:",
)

print(">> Writing the MuData store", flush=True)
mdata.write_zarr(par["output"])
