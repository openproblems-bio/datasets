import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import scipy.sparse as sp

## VIASH START
meta = {
  "executable": "target/executable/validation/validate_dataset/validate_dataset",
  "resources_dir": "resources_test/common",
  "temp_dir": "/tmp",
}
## VIASH END

resources = Path(meta["resources_dir"]) / "cxg_mouse_pancreas_atlas"
raw = resources / "raw.anndata.zarr"
dataset = resources / "dataset.anndata.zarr"

multimodal = Path(meta["resources_dir"]) / "openproblems_neurips2021"

sys.path.append(meta["resources_dir"])
import dataset_metadata
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils


def validate(*args):
  return subprocess.run([meta["executable"], *args], capture_output=True, text=True)


def write_store(sdata, name):
  return spatialdata_test_data.write_store(sdata, meta["temp_dir"], name)


def with_transcripts(sdata, transcripts):
  """`sdata` with `transcripts` (a pandas frame) as its transcripts, in the units of the ones it has."""
  sdata.points["transcripts"] = spatialdata_utils.replace_points(sdata.points["transcripts"], transcripts)
  return sdata


def processed(sdata):
  """`sdata` with the slots that `process_spatial` adds to the table."""
  table = sdata.tables["table"]
  rng = np.random.default_rng(0)
  table.layers["normalized"] = table.layers["counts"].astype(np.float64).log1p()
  table.var["hvg"] = True
  table.var["hvg_score"] = rng.random(table.n_vars)
  table.obsm["X_pca"] = rng.normal(size=(table.n_obs, 5))
  table.varm["pca_loadings"] = rng.normal(size=(table.n_vars, 5))
  for key in ["knn_distances", "knn_connectivities"]:
    table.obsp[key] = sp.eye(table.n_obs, format="csr")
  table.uns["normalization_id"] = "log_cp10k"
  table.uns["pca_variance"] = {"variance": np.ones(5)}
  table.uns["knn"] = {"method": "umap"}
  return sdata


def is_metadata(key):
  """Whether `key` of a dataset store is dataset metadata, of any version of it."""
  return (
    key in dataset_metadata.FIELDS or key.startswith("dataset_")
    or key.endswith(("_source", "_method", "_source_description"))
  )


def metadata(store, obs, **par):
  """A valid dataset store for the cell table `obs`, with the id of `store` and the arguments in `par`."""
  human = dataset_metadata.HUMAN in dataset_metadata.distinct(obs["organism_ontology_term_id"])
  defaults = {
    "dataset_id": str(store["dataset_id"]),
    "dataset_name": "Test dataset",
    "dataset_summary": "A dataset to test the validation with.",
    "dataset_description": "A dataset to test the validation with, whose metadata is made up.",
    "dataset_url": "https://example.org/test",
    "dataset_license": dataset_metadata.NO_LICENSE,
    "dataset_data_access": "open" if human else dataset_metadata.NOT_APPLICABLE,
    "dataset_genome_reference": dataset_metadata.NOT_REPORTED,
    "dataset_gene_annotation": dataset_metadata.NOT_REPORTED,
    "dataset_cell_filtering": dataset_metadata.NOT_REPORTED,
  }
  present = dataset_metadata.present_items(dataset_metadata.inventory({}, obs))
  for name in present:
    item = dataset_metadata.ITEMS[name]
    defaults[f"{name}_source"] = "author"
    defaults[f"{name}_source_description"] = f"The authors made the {item.what}."
    if item.annotation:
      defaults[f"{name}_method"] = "manual"
  return dataset_metadata.dataset_store({**defaults, **par}, obs)


def with_metadata(path, name, edit=None, **par):
  """A copy of the AnnData or MuData store at `path` whose dataset metadata is valid, as returned by `metadata`, and
  then changed by `edit`."""
  mudata = path.name.endswith(".mudata.zarr")
  obj = md.read_zarr(path) if mudata else ad.read_zarr(path)
  store = {key: value for key, value in obj.uns.items() if not is_metadata(key)}
  store |= metadata(obj.uns, obj.obs, **par)
  if edit:
    edit(store)
  obj.uns = store
  copy = Path(meta["temp_dir"]) / (name + (".mudata.zarr" if mudata else ".anndata.zarr"))
  shutil.rmtree(copy, ignore_errors=True)
  obj.write_zarr(copy)
  return copy


def broken_metadata(store):
  """Three problems: no licence, an organism that the cell table does not have, and cell types without a method."""
  del store["dataset_license"]
  store["dataset_organism"] = "Danio rerio"
  del store["cell_type_method"]


BROKEN = [
  "uns['dataset_license'] is missing",
  "uns['dataset_organism'] is 'Danio rerio', expected",
  "uns['cell_type_method'] is missing for the cell type annotations",
]

# the test resources can have an older version of the dataset metadata
raw = with_metadata(raw, "raw")
dataset = with_metadata(dataset, "dataset")

print(">> Valid raw and processed datasets pass", flush=True)
for args in [
  ["--input_raw", raw],
  ["--input_dataset", dataset],
  ["--input_raw", raw, "--input_dataset", dataset],
]:
  out = validate(*map(str, args))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A dataset lists every problem with its dataset metadata", flush=True)
for args in [
  ["--input_raw", with_metadata(raw, "broken_raw", broken_metadata)],
  ["--input_dataset", with_metadata(dataset, "broken_dataset", broken_metadata)],
]:
  out = validate(*map(str, args))
  assert out.returncode != 0, args
  assert "does not pass the checks of its contents" in out.stderr, out.stdout + out.stderr
  for message in BROKEN:
    assert message in out.stderr, message + "\n" + out.stdout + out.stderr

print(">> A dataset with a source for an item it does not have fails", flush=True)
adata = ad.read_zarr(raw)
adata.obs["cell_type"] = np.nan
adata.obs["cell_type_ontology_term_id"] = "unknown"
no_cell_types = Path(meta["temp_dir"]) / "no_cell_types.anndata.zarr"
shutil.rmtree(no_cell_types, ignore_errors=True)
adata.write_zarr(no_cell_types)
out = validate("--input_raw", str(no_cell_types))
assert out.returncode != 0
assert "uns['cell_type_source'] is set, but the dataset has no cell type annotations" in out.stderr, (
  out.stdout + out.stderr
)

NOT_COUNTS = "layers['counts'] holds values that are not counts (non-negative whole numbers), such as"


def with_counts(path, name, change, mod=None):
  """A copy of the AnnData or MuData store at `path` whose counts (of modality `mod`) are `change`d."""
  mudata = mod is not None
  obj = md.read_zarr(path) if mudata else ad.read_zarr(path)
  adata = obj.mod[mod] if mudata else obj
  adata.layers["counts"] = change(adata.layers["counts"])
  copy = Path(meta["temp_dir"]) / (name + (".mudata.zarr" if mudata else ".anndata.zarr"))
  shutil.rmtree(copy, ignore_errors=True)
  obj.write_zarr(copy)
  return copy


def negative(counts):
  counts = counts.copy()
  counts.data[0] = -1
  return counts


print(">> Counts that are integer-valued floats or integers pass", flush=True)
for dtype in [np.float64, np.int32]:
  out = validate("--input_raw", str(with_counts(raw, f"counts_{dtype.__name__}", lambda counts: counts.astype(dtype))))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> Counts that are not counts fail", flush=True)
for name, change, shown in [
  ("normalised", lambda counts: counts.log1p(), "such as 0."),
  ("negative", negative, "such as -1.0"),
  ("dense_normalised", lambda counts: np.log1p(counts.toarray()), "such as 0."),
]:
  out = validate("--input_raw", str(with_counts(raw, name, change)))
  assert out.returncode != 0, name
  assert f"  - {NOT_COUNTS}" in out.stderr and shown in out.stderr, out.stdout + out.stderr

print(">> A raw dataset is not a processed dataset", flush=True)
out = validate("--input_dataset", str(raw))
assert out.returncode != 0
assert "is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A raw dataset without a required obs column fails", flush=True)
adata = ad.read_zarr(raw)
del adata.obs["cell_type_ontology_term_id"]
broken = Path(meta["temp_dir"]) / "broken.anndata.zarr"
shutil.rmtree(broken, ignore_errors=True)
adata.write_zarr(broken)
out = validate("--input_raw", str(broken))
assert out.returncode != 0
assert "cell_type_ontology_term_id" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Valid raw and processed multimodal datasets pass", flush=True)
for dataset_id in ["bmmc_cite", "bmmc_multiome"]:
  out = validate(
    "--input_multimodal_raw", str(with_metadata(multimodal / dataset_id / "raw.mudata.zarr", f"{dataset_id}_raw")),
    "--input_multimodal_dataset",
    str(with_metadata(multimodal / dataset_id / "dataset.mudata.zarr", f"{dataset_id}_dataset")),
  )
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A multimodal dataset lists every problem with its dataset metadata", flush=True)
for args in [
  [
    "--input_multimodal_raw",
    with_metadata(multimodal / "bmmc_cite" / "raw.mudata.zarr", "broken_cite_raw", broken_metadata),
  ],
  [
    "--input_multimodal_dataset",
    with_metadata(multimodal / "bmmc_cite" / "dataset.mudata.zarr", "broken_cite_dataset", broken_metadata),
  ],
]:
  out = validate(*map(str, args))
  assert out.returncode != 0, args
  assert "does not pass the checks of its contents" in out.stderr, out.stdout + out.stderr
  for message in BROKEN:
    assert message in out.stderr, message + "\n" + out.stdout + out.stderr

print(">> A modality whose counts are not counts fails", flush=True)
cite_raw = Path(meta["temp_dir"]) / "bmmc_cite_raw.mudata.zarr"
out = validate("--input_multimodal_raw", str(with_counts(cite_raw, "cite_normalised", lambda c: c.log1p(), mod="prot")))
assert out.returncode != 0
assert f"  - .mod['prot'].{NOT_COUNTS}" in out.stderr, out.stdout + out.stderr
assert ".mod['rna']." not in out.stderr, out.stdout + out.stderr

print(">> A raw multimodal dataset is not a processed one", flush=True)
out = validate("--input_multimodal_dataset", str(Path(meta["temp_dir"]) / "bmmc_cite_raw.mudata.zarr"))
assert out.returncode != 0
assert ".mod['rna'] is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Valid raw spatial datasets pass", flush=True)
for make in [spatialdata_test_data.imaging, spatialdata_test_data.spots, spatialdata_test_data.cells]:
  out = validate("--input_spatial_raw", write_store(make(), make.__name__))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A valid processed spatial dataset passes", flush=True)
out = validate("--input_spatial_dataset", write_store(processed(spatialdata_test_data.imaging()), "processed"))
assert out.returncode == 0, out.stdout + out.stderr

print(">> Spatial datasets without ground truth pass", flush=True)
for args in [
  ["--input_spatial_raw", write_store(spatialdata_test_data.unannotated(), "unannotated")],
  ["--input_spatial_raw", write_store(spatialdata_test_data.vendor_only(), "vendor_only")],
  ["--input_spatial_dataset", write_store(processed(spatialdata_test_data.vendor_only()), "vendor_dataset")],
]:
  out = validate(*map(str, args))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A ground truth level that does not follow from the annotations fails", flush=True)
sdata = spatialdata_test_data.unannotated()
sdata.attrs["ground_truth_level"] = "rich"
out = validate("--input_spatial_raw", write_store(sdata, "wrong_level"))
assert out.returncode != 0
# the store has the right format, this is the only problem
problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
assert problems == ["  - attrs['ground_truth_level'] is 'rich', expected 'none': the dataset has no ground truth"], (
  out.stdout + out.stderr
)

print(">> A raw spatial dataset is not a processed one", flush=True)
out = validate("--input_spatial_dataset", write_store(spatialdata_test_data.imaging(), "imaging"))
assert out.returncode != 0
assert "is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A spatial dataset whose counts are not counts fails", flush=True)
sdata = spatialdata_test_data.spots()
table = sdata.tables["table"]
table.layers["counts"] = sp.csr_matrix(table.layers["counts"], dtype=np.float64).log1p()
out = validate("--input_spatial_raw", write_store(sdata, "normalised_counts"))
assert out.returncode != 0
assert f"  - tables['table'].{NOT_COUNTS}" in out.stderr, out.stdout + out.stderr

print(">> A spatial dataset without a required attr fails", flush=True)
sdata = spatialdata_test_data.spots()
del sdata.attrs["dataset_name"]
out = validate("--input_spatial_raw", write_store(sdata, "no_dataset_name"))
assert out.returncode != 0
assert "attrs['dataset_name']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A spatial dataset without a table fails", flush=True)
sdata = spatialdata_test_data.spots()
del sdata.tables["table"]
out = validate("--input_spatial_raw", write_store(sdata, "no_table"))
assert out.returncode != 0
assert "tables['table']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A cell type source without cell types fails", flush=True)
sdata = spatialdata_test_data.cells()
sdata.tables["table"].obs = sdata.tables["table"].obs.drop(columns=["cell_type", "cell_type_ontology_term_id"])
out = validate("--input_spatial_raw", write_store(sdata, "no_cell_type"))
assert out.returncode != 0
assert "cell_type_source" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Something without a source or a description of it fails", flush=True)
for key in ["counts_source", "counts_source_description", "image_source_description", "cell_segmentation_source"]:
  sdata = spatialdata_test_data.imaging()
  del sdata.attrs[key]
  out = validate("--input_spatial_raw", write_store(sdata, f"no_{key}"))
  assert out.returncode != 0
  assert f"attrs['{key}']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A blank description of a source fails", flush=True)
sdata = spatialdata_test_data.imaging()
sdata.attrs["transcripts_source_description"] = " "
out = validate("--input_spatial_raw", write_store(sdata, "blank_description"))
assert out.returncode != 0
assert "attrs['transcripts_source_description'] is ' '" in out.stderr, out.stdout + out.stderr

print(">> Every problem with the sources of a spatial dataset is reported", flush=True)
sdata = spatialdata_test_data.imaging()
del sdata.attrs["cell_segmentation_source"]
sdata.attrs["spatial_domain_source"] = "author"
out = validate("--input_spatial_raw", write_store(sdata, "two_problems"))
assert out.returncode != 0
for key in ["(input_spatial_raw) does not pass the ground truth checks", "attrs['cell_segmentation_source']", "attrs['spatial_domain_source']"]:
  assert key in out.stderr, out.stdout + out.stderr

print(">> Transcripts assigned to a cell that is not in the table fail", flush=True)
sdata = spatialdata_test_data.imaging()
transcripts = sdata.points["transcripts"].compute()
# the imaging store, which passes above, has transcripts with a missing cell_id
assert transcripts["cell_id"].isna().any()
transcripts.loc[transcripts["cell_id"].notna().idxmax(), "cell_id"] = "not_a_cell"
out = validate("--input_spatial_raw", write_store(with_transcripts(sdata, transcripts), "unknown_cell"))
assert out.returncode != 0
for key in ["(input_spatial_raw) does not pass the ground truth checks", "1 transcript assigned to 1 cell", "not_a_cell"]:
  assert key in out.stderr, out.stdout + out.stderr

print(">> Transcripts without a cell_id pass", flush=True)
sdata = spatialdata_test_data.imaging()
transcripts = sdata.points["transcripts"].compute().drop(columns="cell_id")
assignment = spatial_ground_truth.ITEMS["transcript_assignment"]
for key in dataset_metadata.provenance_keys("transcript_assignment", assignment):
  del sdata.attrs[key]
out = validate("--input_spatial_raw", write_store(with_transcripts(sdata, transcripts), "no_cell_id"))
assert out.returncode == 0, out.stdout + out.stderr

print(">> Passing no input fails", flush=True)
assert validate().returncode != 0

print(">> All tests passed", flush=True)
