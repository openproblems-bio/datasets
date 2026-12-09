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
  "executable": "target/executable/loaders/multimodal/openproblems_neurips2022_pbmc/openproblems_neurips2022_pbmc",
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata

# the source files are not public, so build small ones with the same layout
print(">> Creating input files", flush=True)
rng = np.random.default_rng(0)
n_cells = 20
obs = pd.DataFrame(
  {
    "kaggle_dataset": rng.choice(["train", "test_public", "test_private"], n_cells),
    "day": rng.choice([2, 3, 4], n_cells),
    "donor": rng.choice([13176, 31800], n_cells),
    "cell_type": rng.choice(["HSC", "EryP", "hidden"], n_cells),
  },
  index=[f"cell{i}" for i in range(n_cells)],
)
obs["batch"] = obs["day"].astype(str) + "_" + obs["donor"].astype(str)


# the keys of the analyses in the merged competition files, per kind of file
ANALYSES = {
  "rna": {"uns": ["hvg", "neighbors", "pca", "umap"], "obsm": ["X_pca", "X_umap"], "varm": ["PCs"], "layers": []},
  "prot": {"uns": ["neighbors", "pca", "umap"], "obsm": ["X_pca", "X_umap"], "varm": ["PCs"], "layers": ["clr", "dsb"]},
  "atac": {"uns": ["lsi", "lsi_full", "neighbors", "umap"], "obsm": ["X_lsi", "X_lsi_full", "X_umap"],
           "varm": ["LSI", "LSI_full"], "layers": []},
}
HVG = ["highly_variable", "means", "dispersions", "dispersions_norm", "highly_variable_nbatches",
       "highly_variable_intersection"]


def source(kind, var_names, **extra_obs):
  """A source with the keys of the merged competition file of `kind`."""
  counts = sparse.csr_matrix(rng.poisson(1, (n_cells, len(var_names))).astype(np.float32))
  keys = ANALYSES[kind]
  var = pd.DataFrame({key: rng.random(len(var_names)) for key in HVG} if kind == "rna" else {}, index=var_names)
  if kind == "atac":
    fragments = {"total_fragment_counts": rng.random(n_cells), "log_total_fragment_counts": rng.random(n_cells)}
    extra_obs = fragments | extra_obs
  return ad.AnnData(
    X=counts.copy(),
    layers={"counts": counts, **{key: counts.copy() for key in keys["layers"]}},
    obs=obs.assign(**extra_obs),
    var=var,
    uns={"cell_type_colors": ["#000000"], "donor_colors": ["#ffffff"], **{key: {"params": {}} for key in keys["uns"]}},
    obsm={key: rng.random((n_cells, 2)) for key in keys["obsm"]},
    varm={key: rng.random((len(var_names), 2)) for key in keys["varm"]},
    obsp={key: sparse.csr_matrix((n_cells, n_cells)) for key in ["connectivities", "distances"]},
  )


ARGUMENTS = [
  "--dataset_name", "OpenProblems NeurIPS2022 CITE-Seq",
  "--dataset_url", "https://www.kaggle.com/competitions/open-problems-multimodal/data",
  "--dataset_summary", "A short summary.",
  "--dataset_description", "A couple of paragraphs worth of text.",
  "--dataset_license", "NOASSERTION",
  "--dataset_data_access", "open",
  "--dataset_genome_reference", "not_reported",
  "--dataset_gene_annotation", "not_reported",
  "--dataset_cell_filtering", "not_reported",
  "--counts_source", "author",
  "--counts_source_description", "Counted by the authors.",
  "--batch_source", "loader",
  "--batch_source_description", "One donor on one day.",
  "--cell_type_source", "author",
  "--cell_type_method", "unknown",
  "--cell_type_source_description", "Annotated by the organisers of the competition.",
]


def run(input_mod1, input_mod2, output, mod2="ADT", arguments=ARGUMENTS):
  return subprocess.run(
    [meta["executable"], "--input_mod1", input_mod1, "--input_mod2", input_mod2, "--mod1", "GEX", "--mod2", mod2,
     "--output", output, "--dataset_id", f"openproblems_neurips2022/{output.split('.')[0]}", *arguments],
    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
  )


def run_ok(*args, **kwargs):
  out = run(*args, **kwargs)
  print(out.stdout, flush=True)
  assert out.returncode == 0, f"the loader failed: {out.args}"


def check(mdata):
  assert dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(mdata))) == []


input_mod1 = "cite_rna_merged.h5ad"
input_mod2 = "cite_prot_merged.h5ad"
source("rna", [f"ENSG0000000000{i}_GENE{i}" for i in range(10)]).write_h5ad(input_mod1)
source("prot", ["CD86", "CD274", "CD270"]).write_h5ad(input_mod2)

print(">> Running the loader on a CITE-seq source", flush=True)
run_ok(input_mod1, input_mod2, "pbmc_cite.mudata.zarr")
assert path.exists("pbmc_cite.mudata.zarr"), "Output file does not exist"
mdata = md.read_zarr("pbmc_cite.mudata.zarr")
print(mdata, flush=True)

print(">> Checking the output", flush=True)
check(mdata)
assert set(mdata.mod) == {"rna", "prot"}, f"Expected modalities rna and prot, got {list(mdata.mod)}"
for name, mod in mdata.mod.items():
  assert mod.X is None, f".X is not empty in modality {name}"
  assert "counts" in mod.layers, f"'counts' not found in the layers of modality {name}"
  assert list(mod.obs.columns) == [], f"modality {name} has cell metadata of its own"
assert list(mdata["rna"].var["feature_id"]) == [f"ENSG0000000000{i}" for i in range(10)]
assert list(mdata["rna"].var["feature_name"]) == [f"GENE{i}" for i in range(10)]
assert list(mdata["prot"].var["feature_name"]) == ["CD86", "CD274", "CD270"]
assert list(mdata["rna"].var.columns) == ["feature_id", "feature_name"], "the statistics of the analysis are dropped"
assert set(mdata["prot"].layers) == {"counts", "dsb"} and set(mdata["rna"].layers) == {"counts"}
for name, mod in mdata.mod.items():
  assert not (mod.uns or mod.obsm or mod.varm or mod.obsp), f"the analysis of the competition is kept in {name}"
expected = {
  "cell_type", "author_cell_type", "batch", "donor_id", "day", "kaggle_dataset", "is_train",
  "assay", "assay_ontology_term_id", "organism", "organism_ontology_term_id",
}
assert set(mdata.obs.columns) == expected, f"unexpected global obs: {set(mdata.obs.columns) ^ expected}"
hidden = mdata.obs["author_cell_type"] == "hidden"
assert hidden.any() and mdata.obs.loc[hidden, "cell_type"].isna().all(), "hidden cell types are missing"
labelled = mdata.obs[~hidden]
assert list(labelled["cell_type"].astype(str)) == list(labelled["author_cell_type"].astype(str))
assert set(mdata.obs["donor_id"]) == {"13176", "31800"}
assert set(mdata.obs["assay_ontology_term_id"]) == {"EFO:0030008"}
assert mdata.uns["dataset_id"] == "openproblems_neurips2022/pbmc_cite"
assert mdata.uns["dataset_assay"] == "CITE-seq (cell surface protein profiling)"
assert mdata.uns["batch_source"] == "loader"
assert "dataset_tissue" not in mdata.uns

print(">> Running the loader on a Multiome source", flush=True)
# the Multiome gene expression has bare Ensembl ids, without gene symbols
source("rna", [f"ENSG0000000000{i}" for i in range(10)]).write_h5ad("multiome_rna_merged.h5ad")
source("atac", ["chr1:100-200", "chr1:300-400"]).write_h5ad("multiome_atac_merged.h5ad")
run_ok("multiome_rna_merged.h5ad", "multiome_atac_merged.h5ad", "pbmc_multiome.mudata.zarr", mod2="ATAC")
mdata = md.read_zarr("pbmc_multiome.mudata.zarr")
print(mdata, flush=True)
check(mdata)
assert set(mdata.mod) == {"rna", "atac"}
assert list(mdata["rna"].var["feature_name"]) == list(mdata["rna"].var["feature_id"]), (
  "without symbols, the feature name is the Ensembl id"
)
assert list(mdata["atac"].obs.columns) == ["total_fragment_counts"], "ATAC-specific columns stay in the modality"
assert mdata.uns["dataset_assay_ontology_term_id"] == "EFO:0030059"

print(">> Checking that an unknown key of the source stops the loader", flush=True)
source("prot", ["CD86", "CD274", "CD270"], leiden=rng.choice(["0", "1"], n_cells)).write_h5ad("unknown.h5ad")
out = run(input_mod1, "unknown.h5ad", "unknown.mudata.zarr")
assert out.returncode != 0, "the loader accepted a source with an unknown column"
assert "obs['leiden'] of the source is neither kept nor dropped" in out.stdout, out.stdout
assert not path.exists("unknown.mudata.zarr")

print(">> Checking that a bad argument stops the loader before it reads the source", flush=True)
with open("not_a_source.h5ad", "w") as file:
  file.write("not an h5ad file")
licence = ARGUMENTS.index("--dataset_license") + 1
arguments = [*ARGUMENTS[:licence], "CC-BY", *ARGUMENTS[licence + 1:]]
out = run("not_a_source.h5ad", "not_a_source.h5ad", "bad.mudata.zarr", arguments=arguments)
assert out.returncode != 0, "the loader accepted an invalid licence"
assert "par['dataset_license'] is 'CC-BY'" in out.stdout, out.stdout
assert "Reading" not in out.stdout, "the loader read the source before checking its arguments"

print(">> All tests passed successfully", flush=True)
