import subprocess
import sys
from os import path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

## VIASH START
meta = {
  "executable": "target/executable/loaders/multimodal/openproblems_neurips2021_bmmc/openproblems_neurips2021_bmmc",
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata

# the processed h5ad files of GEO GSE194122 are large, so build small ones with the same keys
rng = np.random.default_rng(0)
n_cells = 30
DONORS = pd.DataFrame(
  {
    "DonorNumber": ["donor1", "donor2", "donor9"],
    "DonorID": [15078, 10886, 13272],
    "DonorAge": [34, 35, 35],
    "DonorBMI": [24.8, 21.0, 30.5],
    "DonorBloodType": ["B-", "A+", "O+"],
    "DonorRace": ["White", "Asian", "Other Race"],
    "Ethnicity": ["HISPANIC OR LATINO", "NOT HISPANIC OR LATINO", "HISPANIC OR LATINO"],
    "DonorGender": ["Male", "Female", "Male"],
    "QCMeds": ["False", "True", "False"],
    "DonorSmoker": ["Nonsmoker", "Smoker", "Nonsmoker"],
    "VendorLot": [3054455, 3054129, 3061608],
  }
)
MODALITY_KEYS = {
  "ADT": {
    "obs": ["GEX_n_genes_by_counts", "GEX_pct_counts_mt", "GEX_size_factors", "GEX_phase", "ADT_n_antibodies_by_counts",
            "ADT_total_counts", "ADT_iso_count", "ADT_pseudotime_order", "GEX_pseudotime_order"],
    "obsm": ["ADT_X_pca", "ADT_X_umap", "ADT_isotype_controls", "GEX_X_pca", "GEX_X_umap"],
    "uns": [],
  },
  "ATAC": {
    "obs": ["GEX_pct_counts_mt", "GEX_n_counts", "GEX_n_genes", "GEX_size_factors", "GEX_phase", "ATAC_nCount_peaks",
            "ATAC_atac_fragments", "ATAC_reads_in_peaks_frac", "ATAC_blacklist_fraction", "ATAC_nucleosome_signal",
            "ATAC_pseudotime_order", "GEX_pseudotime_order"],
    "obsm": ["ATAC_gene_activity", "ATAC_lsi_full", "ATAC_lsi_red", "ATAC_umap", "GEX_X_pca", "GEX_X_umap"],
    "uns": ["ATAC_gene_activity_var_names"],
  },
}


def source(mod2, **extra_obs):
  """A source with the keys of the processed h5ad of GEO GSE194122 for `mod2`."""
  donor = rng.integers(0, len(DONORS), n_cells)
  site = rng.choice(["site1", "site2"], n_cells)
  modality = "cite" if mod2 == "ADT" else "multiome"
  obs = DONORS.iloc[donor].reset_index(drop=True)
  obs["Site"] = site
  obs["batch"] = [f"s{s[-1]}d{d.removeprefix('donor')}" for s, d in zip(site, obs["DonorNumber"])]
  obs["Samplename"] = [f"{s}_{d}_{modality}" for s, d in zip(site, obs["DonorNumber"])]
  obs["Modality"] = modality
  obs["cell_type"] = rng.choice(["CD14+ Mono", "HSC", "NK"], n_cells)
  if mod2 == "ADT":
    obs["is_train"] = rng.choice(["train", "test", "iid_holdout"], n_cells)
  for column in MODALITY_KEYS[mod2]["obs"]:
    obs[column] = rng.choice(["G1", "S"], n_cells) if column.endswith("phase") else rng.random(n_cells)
  for column, values in extra_obs.items():
    obs[column] = values
  obs.index = [f"cell{i}" for i in range(n_cells)]

  genes = [f"GENE{i}" for i in range(6)]
  # some proteins have the Ensembl id of their gene, peaks have none
  features = {"CD86": "ENSG00000114013", "CD274": np.nan, "CD270": np.nan} if mod2 == "ADT" else {
    "chr1-100-200": np.nan, "chr1-300-400": np.nan,
  }
  var = pd.DataFrame(
    {
      "feature_types": ["GEX"] * len(genes) + [mod2] * len(features),
      "gene_id": [f"ENSG0000000000{i}" for i in range(len(genes))] + list(features.values()),
    },
    index=genes + list(features),
  )
  counts = sparse.csr_matrix(rng.poisson(1, (n_cells, var.shape[0])).astype(np.float32))
  obsm = {key: rng.random((n_cells, 2)) for key in MODALITY_KEYS[mod2]["obsm"]}
  uns = {"dataset_id": f"{modality}_BMMC_processed", "genome": "GRCh38", "organism": "human"}
  uns |= {key: np.array(["GENE0", "GENE1"]) for key in MODALITY_KEYS[mod2]["uns"]}
  return ad.AnnData(X=counts.copy(), obs=obs, var=var, obsm=obsm, uns=uns, layers={"counts": counts})


ARGUMENTS = [
  "--dataset_name", "OpenProblems NeurIPS2021 CITE-Seq",
  "--dataset_url", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122",
  "--dataset_source_id", "geo:GSE194122",
  "--dataset_summary", "A short summary.",
  "--dataset_description", "A couple of paragraphs worth of text.",
  "--dataset_license", "NOASSERTION",
  "--dataset_data_access", "open",
  "--dataset_genome_reference", "not_reported",
  "--dataset_gene_annotation", "not_reported",
  "--dataset_cell_filtering", "not_reported",
  "--counts_source", "author",
  "--counts_source_description", "Counted by the authors.",
  "--batch_source", "author",
  "--batch_source_description", "A sample: one donor measured at one site.",
  "--cell_type_source", "author",
  "--cell_type_method", "unknown",
  "--cell_type_source_description", "Annotated by the authors.",
]


def run(input, output, mod2="ADT", arguments=ARGUMENTS):
  return subprocess.run(
    [meta["executable"], "--input", input, "--mod1", "GEX", "--mod2", mod2, "--output", output,
     "--dataset_id", "openproblems_neurips2021/bmmc_cite", *arguments],
    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
  )


def run_ok(*args, **kwargs):
  out = run(*args, **kwargs)
  print(out.stdout, flush=True)
  assert out.returncode == 0, f"the loader failed: {out.args}"


print(">> Running the loader on a CITE-seq source", flush=True)
source("ADT").write_h5ad("cite.h5ad")
run_ok("cite.h5ad", "cite.mudata.zarr")
assert path.exists("cite.mudata.zarr"), "Output file does not exist"
mdata = md.read_zarr("cite.mudata.zarr")
print(mdata, flush=True)

print(">> Checking the output", flush=True)
assert dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(mdata))) == []
assert set(mdata.mod) == {"rna", "prot"}, f"Expected modalities rna and prot, got {list(mdata.mod)}"
for name, mod in mdata.mod.items():
  assert mod.X is None, f".X is not empty in modality {name}"
  assert "counts" in mod.layers, f"'counts' not found in the layers of modality {name}"
  assert "cell_type" not in mod.obs.columns, f"cell_type is duplicated in the obs of modality {name}"
  assert dict(mod.uns) == {"genome": "GRCh38"}, f"unexpected uns in modality {name}: {dict(mod.uns)}"
assert all(":" not in col for col in mdata.obs.columns), "global obs contains prefixed columns"
assert list(mdata["rna"].obs.columns) == [
  "n_genes_by_counts", "pct_counts_mt", "size_factors", "phase", "pseudotime_order",
]
assert list(mdata["prot"].obs.columns) == ["n_antibodies_by_counts", "total_counts", "iso_count", "pseudotime_order"]
assert list(mdata["prot"].obsm) == ["isotype_controls"] and list(mdata["rna"].obsm) == []
assert list(mdata["rna"].var["feature_id"]) == [f"ENSG0000000000{i}" for i in range(6)]
assert list(mdata["prot"].var["feature_id"]) == ["ENSG00000114013", "CD274", "CD270"]
assert list(mdata["prot"].var["feature_name"]) == ["CD86", "CD274", "CD270"]

obs = mdata.obs
expected = {
  "cell_type", "batch", "is_train", "sample_id", "donor_id", "donor_number", "site", "vendor_lot",
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
  "development_stage", "development_stage_ontology_term_id", "sex", "sex_ontology_term_id",
  "self_reported_ethnicity", "self_reported_ethnicity_ontology_term_id",
  "author_assay", "author_development_stage", "author_sex", "author_self_reported_ethnicity", "author_race",
}
assert set(obs.columns) == expected, f"unexpected global obs: {set(obs.columns) ^ expected}"
donor1 = obs[obs["donor_id"] == "15078"].iloc[0]
assert donor1["development_stage_ontology_term_id"] == "HsapDv:0000128"
assert donor1["development_stage"] == "34-year-old stage"
assert donor1["sex_ontology_term_id"] == "PATO:0000384"
assert donor1["self_reported_ethnicity_ontology_term_id"] == "HANCESTRO:0005,HANCESTRO:0014"
assert donor1["self_reported_ethnicity"] == "European ancestry,Latin or Admixed American ancestry"
assert donor1["author_race"] == "White" and donor1["author_sex"] == "Male" and donor1["author_development_stage"] == 34
donor9 = obs[obs["donor_id"] == "13272"].iloc[0]
assert donor9["self_reported_ethnicity_ontology_term_id"] == "HANCESTRO:0014", "a race without a term adds nothing"
assert set(obs["assay_ontology_term_id"]) == {"EFO:0030008"}
assert set(obs["tissue_ontology_term_id"]) == {"UBERON:0002371"}
assert set(obs["sample_id"].str.endswith("_cite")) == {True}

uns = mdata.uns
assert uns["dataset_id"] == "openproblems_neurips2021/bmmc_cite"
assert uns["dataset_license"] == "NOASSERTION"
assert list(uns["dataset_source_id"]) == ["geo:GSE194122"]
assert uns["dataset_organism_ontology_term_id"] == "NCBITaxon:9606"
assert uns["dataset_assay_ontology_term_id"] == "EFO:0030008"
assert uns["dataset_tissue"] == "bone marrow"
assert uns["cell_type_method"] == "unknown"
assert "organism" not in uns and "genome" not in uns

print(">> Running the loader on a Multiome source", flush=True)
source("ATAC").write_h5ad("multiome.h5ad")
run_ok("multiome.h5ad", "multiome.mudata.zarr", mod2="ATAC")
mdata = md.read_zarr("multiome.mudata.zarr")
print(mdata, flush=True)
assert dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(mdata))) == []
assert set(mdata.mod) == {"rna", "atac"}
assert list(mdata["atac"].obsm) == ["gene_activity"]
assert list(mdata["atac"].uns["gene_activity_var_names"]) == ["GENE0", "GENE1"]
assert mdata.uns["dataset_assay_ontology_term_id"] == "EFO:0030059"
assert set(mdata.obs["is_train"]) <= {"train", "test"}, "the loader adds the competition split when it is missing"

print(">> Checking that an unknown key of the source stops the loader", flush=True)
source("ADT", leiden=rng.choice(["0", "1"], n_cells)).write_h5ad("unknown.h5ad")
out = run("unknown.h5ad", "unknown.mudata.zarr")
assert out.returncode != 0, "the loader accepted a source with an unknown column"
assert "obs['leiden'] of the source is neither kept nor dropped" in out.stdout, out.stdout
assert not path.exists("unknown.mudata.zarr")

print(">> Checking that a value without an ontology term stops the loader", flush=True)
source("ADT", DonorGender="Unknown").write_h5ad("unknown_sex.h5ad")
out = run("unknown_sex.h5ad", "unknown_sex.mudata.zarr")
assert out.returncode != 0 and "Column DonorGender of the source has values without an ontology term" in out.stdout

print(">> Checking that a bad argument stops the loader before it reads the source", flush=True)
with open("not_a_source.h5ad", "w") as file:
  file.write("not an h5ad file")
licence = ARGUMENTS.index("--dataset_license") + 1
arguments = [*ARGUMENTS[:licence], "CC-BY", *ARGUMENTS[licence + 1:]]
out = run("not_a_source.h5ad", "bad.mudata.zarr", arguments=arguments)
assert out.returncode != 0, "the loader accepted an invalid licence"
assert "par['dataset_license'] is 'CC-BY'" in out.stdout, out.stdout
assert "Reading the source" not in out.stdout, "the loader read the source before checking its arguments"

print(">> Checking that the provenance of the cell types is required", flush=True)
arguments = [*ARGUMENTS[:ARGUMENTS.index("--cell_type_source")]]
out = run("not_a_source.h5ad", "bad.mudata.zarr", arguments=arguments)
assert out.returncode != 0 and "--cell_type_source is required" in out.stdout, out.stdout

print(">> All tests passed successfully", flush=True)
