import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

## VIASH START
par = {
  "input": "GSE194122_openproblems_neurips2021_cite_BMMC_processed.h5ad",
  "mod1": "GEX",
  "mod2": "ADT",
  "dataset_id": "openproblems_neurips2021/bmmc_cite",
  "dataset_name": "OpenProblems NeurIPS2021 CITE-Seq",
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122",
  "dataset_reference": None,
  "dataset_source_id": ["geo:GSE194122"],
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
  "batch_source_description": "A batch is a sample: one donor measured at one site.",
  "cell_type_source": "author",
  "cell_type_method": "unknown",
  "cell_type_source_description": "Annotated by the authors.",
  "output": "output/raw.mudata.zarr",
}
meta = {
  "name": "openproblems_neurips2021_bmmc",
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import source_keys
from mudata_utils import MODALITIES, to_mudata

# the source prefixes the keys of a modality with its feature type, such as `GEX_phase`
PREFIXES = tuple(f"{mod}_" for mod in MODALITIES)


def in_modality(slot, *keys):
  """Where keys of the source that belong to a modality are stored: in that modality, without the prefix."""
  return {key: f"mod['{MODALITIES[key.split('_')[0]]}'].{slot}['{key.split('_', 1)[1]}']" for key in keys}


# columns of the source that the loader stores under another name
RENAMED = {
  "Samplename": "sample_id",
  "DonorID": "donor_id",
  "DonorNumber": "donor_number",
  "Site": "site",
  "VendorLot": "vendor_lot",
}
# columns of the source that the loader translates to a column of the raw format, which keep their values in the
# `author_` column of that name
HARMONISED = {
  "Modality": "assay",
  "DonorAge": "development_stage",
  "DonorGender": "sex",
  "Ethnicity": "self_reported_ethnicity",
  # with `Ethnicity`; the raw format has no column for race
  "DonorRace": "race",
}
EMBEDDING = "an embedding that the authors computed from the counts, which the processing of the dataset computes again"
NO_COLUMN = "neither the raw format nor the CELLxGENE schema has a column for it"

# where each key of the processed h5ad files of GEO GSE194122 is stored, per slot of the source
KEPT = {
  "obs": {
    "cell_type": "obs['cell_type']",
    "batch": "obs['batch']",
    "is_train": "obs['is_train']",
    **{column: f"obs['{name}']" for column, name in RENAMED.items()},
    **{
      column: f"obs['{name}'] and obs['{name}_ontology_term_id'], with the values of the source in obs['author_{name}']"
      for column, name in HARMONISED.items() if column != "DonorRace"
    },
    "DonorRace": "obs['self_reported_ethnicity'] and obs['self_reported_ethnicity_ontology_term_id'], with the "
    "values of the source in obs['author_race']",
    **in_modality(
      "obs",
      "GEX_n_genes_by_counts", "GEX_pct_counts_mt", "GEX_n_counts", "GEX_n_genes", "GEX_size_factors", "GEX_phase",
      "GEX_pseudotime_order",
      "ADT_n_antibodies_by_counts", "ADT_total_counts", "ADT_iso_count", "ADT_pseudotime_order",
      "ATAC_nCount_peaks", "ATAC_atac_fragments", "ATAC_reads_in_peaks_frac", "ATAC_blacklist_fraction",
      "ATAC_nucleosome_signal", "ATAC_pseudotime_order",
    ),
  },
  "var": {"feature_types": "mod[*].var['feature_types']", "gene_id": "mod[*].var['feature_id']"},
  "uns": {"genome": "mod[*].uns['genome']", **in_modality("uns", "ATAC_gene_activity_var_names")},
  # isotype controls are measured; gene activities are derived from fragments, which the source does not have
  "obsm": in_modality("obsm", "ADT_isotype_controls", "ATAC_gene_activity"),
  "layers": {"counts": "mod[*].layers['counts']"},
}
# the keys of the source that the loader leaves out, and why
DROPPED = {
  "obs": {
    "DonorBMI": f"the body mass index of the donor: {NO_COLUMN}",
    "DonorBloodType": f"the blood type of the donor: {NO_COLUMN}",
    "DonorSmoker": f"whether the donor smokes: {NO_COLUMN}",
    "QCMeds": "a flag about the medication of the donor, which neither GEO nor the paper documents",
  },
  "uns": {
    "dataset_id": "the name of the dataset in the source, which --dataset_id replaces",
    "organism": "the organism of the dataset, which obs['organism'] records for every cell",
  },
  "obsm": {
    key: EMBEDDING
    for key in ["GEX_X_pca", "GEX_X_umap", "ADT_X_pca", "ADT_X_umap", "ATAC_lsi_full", "ATAC_lsi_red", "ATAC_umap"]
  },
}

# ontology terms of the values of the source, as (label, term id), checked in the Ontology Lookup Service
# (https://www.ebi.ac.uk/ols4). The GEO samples of GSE194122 describe the CITE-seq libraries as "10X Genomics 3' Single
# Cell Gene Expression with Feature Barcoding via BioLegend TotalSeq-B Human Universal Cocktail, V1.0" and the
# Multiome ones as "10X Genomics Chromium Single Cell Multiome ATAC + Gene Expression".
ASSAYS = {
  "cite": ("CITE-seq (cell surface protein profiling)", "EFO:0030008"),
  "multiome": ("10x multiome", "EFO:0030059"),
}
# every GEO sample of GSE194122 has "!Sample_source_name_ch1 = Frozen Bone Marrow Mononuclear Cells"
TISSUE = ("bone marrow", "UBERON:0002371")
# the age of the donor in years; add the year-old stage of another age after looking it up
DEVELOPMENT_STAGES = {
  age: (f"{age}-year-old stage", f"HsapDv:{term:07d}")
  for age, term in [
    (21, 115), (22, 116), (27, 121), (31, 125), (33, 127), (34, 128), (35, 129), (36, 130), (40, 134),
  ]
}
SEXES = {"Female": ("female", "PATO:0000383"), "Male": ("male", "PATO:0000384")}
# race and ethnicity as in the US census. HANCESTRO defines its terms by how people self-report or are described,
# such as White for European ancestry; a race or ethnicity without a term adds nothing.
RACES = {
  "White": ("European ancestry", "HANCESTRO:0005"),
  "Asian": ("Asian ancestry", "HANCESTRO:0008"),
  "Black or African American": ("African American", "HANCESTRO:0568"),
  "Other Race": None,
}
ETHNICITIES = {
  "HISPANIC OR LATINO": ("Latin or Admixed American ancestry", "HANCESTRO:0014"),
  "NOT HISPANIC OR LATINO": None,
}


def stop(problems, heading):
  if problems:
    raise ValueError("\n".join([heading, *(f"- {problem}" for problem in problems)]))


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(par)
  # every cell of the source has a batch and a cell type of the authors
  for item in ["batch", "cell_type"]:
    spec = dataset_metadata.ITEMS[item]
    problems += [
      f"--{key} is required: the source has {spec.what}"
      for key in dataset_metadata.provenance_keys(item, spec) if par.get(key) is None
    ]
  return problems


def terms_of(obs, column, terms):
  """The (label, term id) of each value of `column` of the source; stops on a value without a term."""
  values = obs[column].astype(str)
  unknown = sorted(set(values) - set(map(str, terms)))
  stop(
    [f"'{value}'" for value in unknown],
    f"Column {column} of the source has values without an ontology term; look them up in https://www.ebi.ac.uk/ols4:",
  )
  by_text = {str(value): term for value, term in terms.items()}
  return values.map(by_text)


def set_terms(obs, name, terms):
  obs[name] = [label for label, _ in terms]
  obs[f"{name}_ontology_term_id"] = [term_id for _, term_id in terms]


def ethnicities(obs):
  """The self-reported ethnicity of each cell, as the CELLxGENE schema 4.0.0 writes several: the term ids in ascending
  order, joined by commas, with their labels in the same order; `unknown` without any."""
  races, ethnicity = terms_of(obs, "DonorRace", RACES), terms_of(obs, "Ethnicity", ETHNICITIES)
  result = []
  for terms in zip(races, ethnicity):
    terms = sorted([term for term in terms if isinstance(term, tuple)], key=lambda term: term[1])
    if not terms:
      result.append(("unknown", "unknown"))
    else:
      result.append((",".join(label for label, _ in terms), ",".join(term_id for _, term_id in terms)))
  return result


def harmonise(obs):
  """The cell table of the raw format, from the `obs` of the source."""
  obs = obs.copy()
  set_terms(obs, "assay", terms_of(obs, "Modality", ASSAYS))
  set_terms(obs, "tissue", [TISSUE] * obs.shape[0])
  set_terms(obs, "development_stage", terms_of(obs, "DonorAge", DEVELOPMENT_STAGES))
  set_terms(obs, "sex", terms_of(obs, "DonorGender", SEXES))
  set_terms(obs, "self_reported_ethnicity", ethnicities(obs))
  obs["organism"] = "Homo sapiens"
  obs["organism_ontology_term_id"] = "NCBITaxon:9606"
  obs = obs.rename(columns={column: f"author_{name}" for column, name in HARMONISED.items()} | RENAMED)
  obs["donor_id"] = obs["donor_id"].astype(str)
  for column in [column for column in obs if not column.startswith(PREFIXES)]:
    if obs[column].dtype == object or pd.api.types.is_string_dtype(obs[column]):
      obs[column] = obs[column].astype("category")
  return obs


def own(mapping, mod):
  """The entries of `mapping` that belong to `mod`, without the prefix, and those that belong to no modality."""
  result = {key: value for key, value in mapping.items() if not key.startswith(PREFIXES)}
  return result | {key.removeprefix(f"{mod}_"): value for key, value in mapping.items() if key.startswith(f"{mod}_")}


def modality(adata, obs, mod):
  """The AnnData object of the features of `mod` in the source."""
  features = adata.var["feature_types"] == mod
  var = adata.var[features].copy()
  var["feature_name"] = var.index.astype(str)
  var["feature_id"] = np.where(var["gene_id"].isna(), var["feature_name"], var["gene_id"].astype(str))
  var = var.drop(columns="gene_id").set_index("feature_id", drop=False)
  var.index.name = None
  columns = own({column: column for column in obs.columns}, mod)
  return ad.AnnData(
    obs=obs[list(columns.values())].set_axis(list(columns), axis=1),
    var=var,
    uns=own(dict(adata.uns), mod),
    obsm=own(dict(adata.obsm), mod),
    layers={"counts": adata.layers["counts"][:, np.flatnonzero(features)]},
  )


stop(argument_problems(), "The arguments are invalid:")

print(">> Reading the source", flush=True)
adata = ad.read_h5ad(par["input"])
source_keys.check(source_keys.keys(adata), KEPT, DROPPED)

# X has the values that the authors normalised, which the processing of the dataset computes again
adata.X = None
adata.obs = adata.obs.drop(columns=[column for column in DROPPED["obs"] if column in adata.obs])
for slot in ["uns", "obsm"]:
  for key in DROPPED[slot]:
    getattr(adata, slot).pop(key, None)

# columns are selected per modality, which is faster in CSC
for key, value in adata.layers.items():
  if isinstance(value, sparse.csr_matrix):
    adata.layers[key] = sparse.csc_matrix(value)

if "is_train" not in adata.obs.columns:
  # the training batches of the competition, from https://github.com/openproblems-bio/neurips2021_multimodal_viash/
  # blob/75281c039ab98b459edbf52058a18597e710ed4d/src/common/datasets/process_inhouse_datasets/script.R#L14-L17
  train = ["s1d1", "s1d2", "s2d1", "s2d4", "s3d1", "s3d6", "s3d7"]
  adata.obs["is_train"] = pd.Categorical(["train" if x in train else "test" for x in adata.obs["batch"]])

print(">> Translating the cell metadata", flush=True)
obs = harmonise(adata.obs)

print(">> Combining the modalities", flush=True)
mods = {MODALITIES[mod]: modality(adata, obs, mod) for mod in [par["mod1"], par["mod2"]]}
mdata = to_mudata(mods, par)
print(mdata, flush=True)

stop(
  dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(mdata))),
  "The dataset metadata is invalid:",
)

print(">> Writing the MuData store", flush=True)
mdata.write_zarr(par["output"])
