import subprocess
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

## VIASH START
meta = {
  "executable": "target/executable/loaders/scrnaseq/openproblems_op3/openproblems_op3",
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata

DONORS = ["Donor 1", "Donor 2", "Donor 3"]
CELL_TYPES = ["B cells", "T cells", "Myeloid cells", "NK cells"]
COMPOUNDS = ["Dimethyl Sulfoxide", "Dabrafenib"]
METADATA = [
  "--dataset_id", "test_op3",
  "--dataset_name", "OP3 test",
  "--dataset_summary", "Test summary",
  "--dataset_description", "Test description",
  "--dataset_url", "https://example.org",
  "--dataset_source_id", "geo:GSE279945",
  "--dataset_license", "NOASSERTION",
  "--dataset_data_access", "open",
  "--dataset_genome_reference", "not_reported",
  "--dataset_gene_annotation", "not_reported",
  "--dataset_cell_filtering", "not_reported",
  "--counts_source", "author",
  "--counts_source_description", "Test counts description.",
  "--cell_type_source", "author",
  "--cell_type_method", "unknown",
  "--cell_type_source_description", "Test cell type description.",
  "--annotation_columns", "author_cell_type",
  "--annotation_columns_source", "author",
  "--annotation_columns_method", "unknown",
  "--annotation_columns_source_description", "Test description of the cell types of the authors.",
]


def make_source(path, edit=None):
  """A small h5ad shaped like GSE279945_sc_counts_processed.h5ad: the keys of the real file, log-normalised counts in
  `.X` and the counts in `.raw.X`."""
  rng = np.random.default_rng(1)
  n_obs, n_vars = 60, 20
  obs = pd.DataFrame(
    {
      "dose_uM": 1.0,
      "timepoint_hr": 24.0,
      "well": rng.choice(["A1", "B2"], n_obs),
      "row": "A",
      "col": 1,
      "plate_name": "NeurIPS2023-010",
      "cell_id": "PBMC",
      "cell_type": rng.choice(CELL_TYPES, n_obs),
      "donor_id": rng.choice(DONORS, n_obs),
      "sm_name": rng.choice(COMPOUNDS, n_obs),
      "SMILES": "C",
      "sm_lincs_id": "LSM-1",
      "library_id": rng.choice(["SRTP0006403", "SRTP0006404"], n_obs),
      "leiden_res1": rng.choice(["0", "1"], n_obs),
      "group": "Other",
      "plate_well_celltype_reannotated": "NeurIPS2023-010_A1_B cells",
      "cell_count_by_well_celltype": 10,
      "cell_count_by_plate_well": 40,
    },
    index=pd.Index([f"cell_{i}" for i in range(n_obs)], name="obs_id"),
  )
  obs["cell_type_orig"] = obs["cell_type"]
  obs["split"] = np.where(obs["sm_name"] == "Dimethyl Sulfoxide", "control", "train")
  obs["control"] = obs["split"] == "control"
  var = pd.DataFrame(
    {
      "highly_variable": rng.random(n_vars) > 0.5, "means": rng.random(n_vars), "dispersions": rng.random(n_vars),
      "dispersions_norm": rng.random(n_vars),
    },
    index=[f"GENE{i}" for i in range(n_vars)],
  )
  counts = sp.csr_matrix(rng.poisson(1, (n_obs, n_vars)).astype(np.float64))
  normalised = counts.copy()
  normalised.data = np.log1p(normalised.data / 3)
  adata = ad.AnnData(X=normalised, obs=obs, var=var)
  # the real `.raw` has the genes of `.var`, without gene metadata
  adata.raw = ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=var.index))
  hto = pd.DataFrame(rng.random((n_obs, 2)), index=obs.index, columns=["CMO_301", "CMO_302"])
  adata.obsm["X_pca"] = rng.random((n_obs, 5))
  adata.obsm["X_umap"] = rng.random((n_obs, 2))
  adata.obsm["HTO_clr"] = hto
  adata.obsm["protein_counts"] = hto
  adata.obsp["connectivities"] = sp.random(n_obs, n_obs, density=0.1, format="csr")
  adata.obsp["distances"] = sp.random(n_obs, n_obs, density=0.1, format="csr")
  for key in ["cell_type_colors", "celltypist_celltype_colors", "donor_id_colors", "leiden_res1_colors"]:
    adata.uns[key] = ["#000000", "#ffffff"]
  adata.uns["hvg"] = {"flavor": "seurat"}
  adata.uns["log1p"] = {}
  adata.uns["neighbors"] = {"params": {"n_neighbors": 15}}
  adata.uns["over_clustering"] = {"params": {"resolution": 1}}
  adata.uns["rank_genes_groups"] = {"params": {"groupby": "group"}}
  if edit:
    adata = edit(adata)
  adata.write_h5ad(path)
  return path


def run_failing(run_component, arguments):
  with pytest.raises(subprocess.CalledProcessError) as error:
    run_component(arguments)
  return error.value.stdout.decode()


def test_loader(run_component, tmp_path):
  source = make_source(tmp_path / "source.h5ad")
  output = tmp_path / "output.zarr"
  run_component(["--input", str(source), "--donor_id", "Donor 1", *METADATA, "--output", str(output)])

  adata = ad.read_zarr(output)
  expected = ad.read_h5ad(source)

  assert adata.n_obs > 0
  assert set(adata.obs["donor_id"]) == {"Donor 1"}

  # the metadata of the dataset and the cell table follow the spec
  assert dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(adata))) == []
  assert adata.uns["dataset_id"] == "test_op3"
  assert adata.uns["dataset_organism_ontology_term_id"] == "NCBITaxon:9606"
  assert list(adata.uns["dataset_source_id"]) == ["geo:GSE279945"]
  assert "dataset_version" not in adata.uns

  # every key of the source is kept, harmonised with the original kept, or dropped
  for column in [
    "donor_id", "sm_name", "sm_lincs_id", "SMILES", "dose_uM", "timepoint_hr", "plate_name", "row", "col", "well",
    "cell_type_orig", "split", "control", "author_cell_type", "author_split", "author_control", "sample_id",
  ]:
    assert column in adata.obs, column
  for column in ["leiden_res1", "group", "cell_id", "library_id", "plate_well_celltype_reannotated"]:
    assert column not in adata.obs, column
  source_obs = expected.obs.loc[adata.obs_names]
  assert list(adata.obs["author_cell_type"]) == list(source_obs["cell_type"])
  assert list(adata.obs["sample_id"]) == list(source_obs["library_id"])
  assert set(adata.obs["cell_type"]) <= {"B cell", "T cell", "myeloid cell", "natural killer cell"}
  assert set(adata.obs["sex_ontology_term_id"]) == {"PATO:0000383"}

  # the counts of .raw.X, as integers, and not the normalised .X
  assert adata.X is None
  assert list(adata.layers) == ["counts"]
  assert np.issubdtype(adata.layers["counts"].dtype, np.integer)
  source_counts = expected.raw.to_adata()[adata.obs_names].X
  assert np.array_equal(adata.layers["counts"].toarray(), source_counts.toarray())
  assert list(adata.var.columns) == ["feature_name"]
  assert list(adata.var["feature_name"]) == list(adata.var_names)
  assert adata.raw is None
  assert list(adata.obsm) == []
  assert list(adata.obsp) == []


def test_unknown_source_key_stops_the_loader(run_component, tmp_path):
  def add_columns(adata):
    adata.obs["new_annotation"] = "x"
    adata.obsm["X_tsne"] = np.zeros((adata.n_obs, 2))
    return adata

  source = make_source(tmp_path / "source.h5ad", add_columns)
  output = tmp_path / "output.zarr"
  log = run_failing(run_component, ["--input", str(source), *METADATA, "--output", str(output)])
  assert "obs['new_annotation'] of the source is neither kept nor dropped" in log
  assert "obsm['X_tsne'] of the source is neither kept nor dropped" in log
  assert not output.exists()


def test_normalised_counts_stop_the_loader(run_component, tmp_path):
  def normalise_raw(adata):
    adata.raw = ad.AnnData(X=adata.X, obs=adata.obs, var=pd.DataFrame(index=adata.var_names))
    return adata

  source = make_source(tmp_path / "source.h5ad", normalise_raw)
  output = tmp_path / "output.zarr"
  log = run_failing(run_component, ["--input", str(source), *METADATA, "--output", str(output)])
  assert ".raw.X of the source does not hold counts: expected non-negative whole numbers" in log
  assert not output.exists()


def test_loader_does_not_read_x(run_component, tmp_path):
  source = make_source(tmp_path / "source.h5ad")
  # an X that anndata cannot read: the loader only needs the counts in raw/X
  with h5py.File(source, "r+") as file:
    del file["X"]
    file["X"] = np.array([-1.5])
    file["X"].attrs["encoding-type"] = "not-a-matrix"
  output = tmp_path / "output.zarr"
  run_component(["--input", str(source), *METADATA, "--output", str(output)])
  adata = ad.read_zarr(output)
  assert adata.n_obs > 0
  assert np.issubdtype(adata.layers["counts"].dtype, np.integer)


def test_bad_argument_stops_before_reading(run_component, tmp_path):
  source = make_source(tmp_path / "source.h5ad")
  output = tmp_path / "output.zarr"
  arguments = ["--input", str(source), *METADATA, "--output", str(output)]
  arguments[arguments.index("NOASSERTION")] = "CC-BY"
  log = run_failing(run_component, arguments)
  assert "par['dataset_license'] is 'CC-BY'" in log
  assert "Loading data at" not in log
  assert not output.exists()


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
