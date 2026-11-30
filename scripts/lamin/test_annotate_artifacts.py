"""Tests for annotate_artifacts.py that don't need a LaminDB instance.

    uv run --with pytest --with "lamindb[aws,bionty]==2.12.2" --with anndata==0.13.2 \
      --with mudata==0.4.1 --with zarr==3.4.2 --with spatialdata==0.8.0 --with pyyaml \
      pytest scripts/lamin/test_annotate_artifacts.py

The test of curating a SpatialData store creates a throwaway local instance in a temporary
directory, so it needs network access for the ontologies, but no account.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import bionty as bt
import pytest

REPO_ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(REPO_ROOT / "src/utils"))
import annotate_artifacts  # noqa: E402


def test_describe_dataframe_with_nullable_string_index(tmp_path):
  # with pandas 3, anndata writes string indexes as nullable string arrays (a group), as
  # the OP3 loader does
  import anndata as ad
  import numpy as np
  import pandas as pd
  import zarr

  obs = pd.DataFrame({"a": [1, 2, 3], "b": ["x", "y", "z"]}, index=pd.Index(["c1", "c2", None], dtype="string"))
  with ad.settings.override(allow_write_nullable_strings=True):
    ad.AnnData(X=np.zeros((3, 2)), obs=obs).write_zarr(tmp_path / "test.zarr")
  root = zarr.open_group(tmp_path / "test.zarr", mode="r")
  assert isinstance(root["obs"][root["obs"].attrs["_index"]], zarr.Group)

  assert annotate_artifacts._describe_element(root["obs"]) == {"type": "dataframe", "shape": [3, 2]}


@pytest.mark.parametrize("current", [
  None,
  # set by the output rules in src/config/lamin_denbi.config
  "Raw scRNA-seq dataset",
  "Common multimodal dataset",
  "Raw spatial dataset",
  "Common spatial dataset",
  # nf-lamin's default
  "Output artifact for run 12",
])
def test_generic_description_becomes_summary(current):
  assert annotate_artifacts._description(current, "A summary") == "A summary"


def test_specific_description_is_kept():
  assert annotate_artifacts._description("Immune Cell Atlas, three donors", "A summary") == "Immune Cell Atlas, three donors"
  assert annotate_artifacts._description(None, None) is None


def test_slot_schema_name():
  items = [{"name": "normalized"}, {"name": "counts"}]
  assert annotate_artifacts.slot_schema_name("layers", items) == "layers: counts, normalized"
  items = [{"name": f"column_{i}"} for i in range(5)]
  assert annotate_artifacts.slot_schema_name("obs", items) == "obs: 5 features"


def _content(slots, keys=None):
  # what lamindb hashes a composite schema by: its slot keys and their features, not the names
  return frozenset(
    (key, slot, frozenset((i["name"], i["type"], i.get("multiple", False), i.get("required", True)) for i in items))
    for key, (slot, items) in slots.items()
    if keys is None or key in keys
  )


def test_formats_have_distinct_composite_schemas():
  # a composite schema is named after its format, so two formats with the same slots would
  # share one schema, renamed to whichever format was annotated last
  repo = Path(__file__).parents[2]
  full, curated = {}, {}
  for path in annotate_artifacts.SPECS.values():
    fmt = annotate_artifacts.load_spec(repo / path)["info"]["format"]
    slots = annotate_artifacts.slot_items(fmt)
    full.setdefault(_content(slots), []).append(path)
    for modalities in [["rna", "prot"], ["rna", "atac"]] if fmt["type"] == "mudata_zarr" else [None]:
      keys = annotate_artifacts.curated_slot_names(fmt["type"], modalities)
      curated.setdefault(_content(slots, keys), []).append((path, modalities))
  assert [paths for paths in full.values() if len(paths) > 1] == []
  assert [paths for paths in curated.values() if len(paths) > 1] == []


def test_spatialdata_slots():
  fmt = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_dataset.yaml")["info"]["format"]
  slots = annotate_artifacts.slot_items(fmt)
  assert list(slots) == [
    "attrs", "images", "labels", "points", "shapes", "tables", "coordinate_systems",
    "points:transcripts",
    "shapes:cell_boundaries", "shapes:nucleus_boundaries", "shapes:cell_circles", "shapes:spots",
    "tables:table:layers", "tables:table:obs", "tables:table:var", "tables:table:obsm",
    "tables:table:varm", "tables:table:obsp", "tables:table:uns",
  ]
  curated = annotate_artifacts.curated_slot_names("spatialdata_zarr")
  assert curated == ["attrs", "tables:table:obs", "tables:table:var"]
  assert set(curated) <= set(slots)
  # the table's slots are AnnData slots, and the attrs hold what uns holds in an AnnData
  assert slots["tables:table:obs"][0] == "obs"
  assert slots["points:transcripts"][0] == "points:transcripts"
  assert annotate_artifacts.FEATURE_TYPES == {"attrs": "uns"}


def test_spatial_keys():
  class Artifact:
    key = "resources_test/datasets/mouse_brain_xenium/dataset.spatialdata.zarr"

  assert annotate_artifacts.spec_for(Artifact) == REPO_ROOT / "src/api/file_spatial_dataset.yaml"
  Artifact.key = "spatial/10x_xenium_mouse_brain/raw.spatialdata.zarr"
  assert annotate_artifacts.spec_for(Artifact) == REPO_ROOT / "src/api/file_spatial_raw.yaml"
  assert annotate_artifacts.modality_for(Artifact) == "spatial"


def _anndata(n_obs=6, n_vars=4, slots=True):
  import anndata as ad
  import numpy as np
  import pandas as pd
  from scipy import sparse

  rng = np.random.default_rng(0)
  obs = pd.DataFrame(
    {
      "cell_type": pd.Categorical(rng.choice(["B", "T"], n_obs)),
      "donor_id": [f"d{i % 2}" for i in range(n_obs)],
      "size_factors": rng.random(n_obs),
    },
    index=[f"cell{i}" for i in range(n_obs)],
  )
  var = pd.DataFrame(
    {"feature_name": [f"g{i}" for i in range(n_vars)], "hvg": [True, False] * (n_vars // 2)},
    index=[f"gene{i}" for i in range(n_vars)],
  )
  counts = sparse.random(n_obs, n_vars, density=0.5, format="csr", random_state=0)
  # no X either without slots, as anndata 0.13 lists X in layers as `None (.X)`
  adata = ad.AnnData(X=counts.copy() if slots else None, obs=obs, var=var)
  if slots:
    adata.layers["counts"] = counts
    adata.layers["normalized"] = counts.toarray()
    adata.obsm["X_pca"] = rng.random((n_obs, 3))
    adata.obsm["X_umap"] = rng.random((n_obs, 2))
    # mixed case, which zarr sorts by casefold rather than by code point
    adata.obsm["spatial"] = rng.random((n_obs, 2))
    adata.obsp["knn_connectivities"] = sparse.random(n_obs, n_obs, density=0.3, format="csr", random_state=0)
    adata.varm["pca_loadings"] = rng.random((n_vars, 3))
    adata.uns["dataset_id"] = "test"
    adata.uns["dataset_reference"] = ["ref1", "ref2"]
    adata.uns["knn"] = {"params": {"n_neighbors": 15}}
    adata.uns["pca_variance"] = np.arange(3.0)
    adata.uns["n_cells"] = 6
    adata.uns["Organism"] = "human"
  return adata


def _write(data, path):
  # zarr lists the members of a group in the order their metadata arrives, so the library only
  # prints keys in a stable order for a store with consolidated metadata; the readers under
  # test open the store with and without it
  import zarr

  data.write_zarr(path)
  zarr.consolidate_metadata(path)


@pytest.mark.parametrize("consolidated", [True, False])
def test_anndata_repr_matches_library(tmp_path, consolidated):
  import anndata as ad
  import zarr

  _write(_anndata(), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "layers: 'counts', 'normalized', None (.X)" in expected
  assert "obsm: 'spatial', 'X_pca', 'X_umap'" in expected

  root = zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._anndata_repr(root) == expected


def test_anndata_repr_follows_consolidated_order(tmp_path):
  # a store consolidated by another tool can list its members in another order
  import json

  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  meta = json.loads((path / "zarr.json").read_text())
  members = meta["consolidated_metadata"]["metadata"]
  meta["consolidated_metadata"]["metadata"] = dict(reversed(members.items()))
  (path / "zarr.json").write_text(json.dumps(meta))
  expected = repr(ad.read_zarr(path))
  assert "obsm: 'X_umap', 'X_pca', 'spatial'" in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r")) == expected


def test_anndata_repr_without_optional_slots(tmp_path):
  import anndata as ad
  import zarr

  _write(_anndata(slots=False), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "obsm" not in expected and "uns" not in expected and "layers" not in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=False)) == expected


@pytest.mark.parametrize("consolidated", [True, False])
def test_mudata_repr_matches_library(tmp_path, consolidated):
  import mudata
  import numpy as np
  import zarr

  rna = _anndata()
  # mudata writes a missing X as an element with encoding type `null`
  rna.X = None
  prot = _anndata(n_vars=2, slots=False)
  prot.var_names = ["CD4", "CD8"]
  prot.X = np.ones((prot.n_obs, 2))
  prot.obsm["X_svd"] = np.zeros((prot.n_obs, 2))
  prot.obsm["gene_activity"] = np.zeros((prot.n_obs, 2))
  mdata = mudata.MuData({"rna": rna, "prot": prot})
  mdata.obs["batch"] = ["b1", "b2"] * 3
  mdata.obs["donor_id"] = rna.obs["donor_id"]
  mdata.uns["dataset_id"] = "test"
  mdata.uns["dataset_organism"] = ["homo_sapiens"]
  _write(mdata, tmp_path / "test.mudata.zarr")
  expected = repr(mudata.read_zarr(tmp_path / "test.mudata.zarr"))
  assert "2 modalities" in expected and "batch" in expected
  assert "obsm:\t'gene_activity', 'X_svd'" in expected

  root = zarr.open_group(tmp_path / "test.mudata.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._mudata_repr(root) == expected


def test_repr_does_not_read_data(tmp_path):
  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  expected = repr(ad.read_zarr(path))
  # corrupt every chunk of X and the layers; missing chunks would silently read as fill values
  for slot in ["X", "layers"]:
    for chunk in (path / slot).rglob("*"):
      if chunk.is_file() and chunk.name != "zarr.json":
        chunk.write_bytes(b"not a chunk")
  with pytest.raises(Exception):
    ad.read_zarr(path)

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r", use_consolidated=False)) == expected


SYNTHETIC_STORES = ["imaging", "spots", "cells"]
# the published test resources, when they have been synced
RESOURCE_STORES = [
  f"resources_test/common/{dataset}/{file}.spatialdata.zarr"
  for dataset in ["mouse_brain_xenium", "mouse_brain_coronal", "slidetags_human_cortex"]
  for file in ["raw", "dataset"]
]


@pytest.fixture(scope="session")
def synthetic_stores(tmp_path_factory):
  import spatialdata_test_data
  import spatialdata_utils

  root = tmp_path_factory.mktemp("spatialdata")
  for name in SYNTHETIC_STORES:
    spatialdata_utils.write(getattr(spatialdata_test_data, name)(), root / f"{name}.spatialdata.zarr")
  return root


@pytest.fixture(params=SYNTHETIC_STORES + RESOURCE_STORES)
def spatial_store(request, synthetic_stores):
  if request.param in SYNTHETIC_STORES:
    return synthetic_stores / f"{request.param}.spatialdata.zarr"
  path = REPO_ROOT / request.param
  if not path.exists():
    if "mouse_brain_xenium" in request.param:
      pytest.fail(f"{request.param} is missing, sync the test resources")
    pytest.skip(f"{request.param} is not synced")
  return path


def _library_repr(path):
  # the first line names the store, which the annotation leaves out
  import spatialdata as sd

  text = repr(sd.read_zarr(path))
  first, rest = text.split("\n", 1)
  assert first == f"SpatialData object, with associated Zarr store: {Path(path).resolve()}"
  return f"SpatialData object\n{rest}"


@pytest.mark.parametrize("consolidated", [True, False])
def test_spatialdata_inventory_matches_library(spatial_store, consolidated):
  import spatial_ground_truth
  import spatialdata as sd
  import spatialdata_utils

  expected = spatialdata_utils.inventory(sd.read_zarr(spatial_store))
  store = annotate_artifacts.open_spatialdata(spatial_store, use_consolidated=consolidated)
  inventory = annotate_artifacts._spatialdata_inventory(store)

  assert inventory == expected
  assert spatial_ground_truth.flags(inventory) == spatial_ground_truth.flags(expected)


def test_spatialdata_repr_matches_library(spatial_store):
  store = annotate_artifacts.open_spatialdata(spatial_store)
  assert annotate_artifacts._spatialdata_repr(store) == _library_repr(spatial_store)


def test_spatialdata_repr_does_not_read_data(synthetic_stores, tmp_path):
  import shutil

  path = tmp_path / "imaging.spatialdata.zarr"
  shutil.copytree(synthetic_stores / "imaging.spatialdata.zarr", path)
  expected = _library_repr(path)
  # corrupt the chunks of the rasters and the table, and every row group of the parquet files
  for chunk in [*(path / "images").rglob("c/**/*"), *(path / "labels").rglob("c/**/*"), *(path / "tables").rglob("c/**/*")]:
    if chunk.is_file():
      chunk.write_bytes(b"not a chunk")
  for file in [*(path / "points").rglob("*.parquet"), *(path / "shapes").rglob("*.parquet")]:
    if file.is_file():
      data = bytearray(file.read_bytes())
      data[4:len(data) // 2] = b"\0" * (len(data) // 2 - 4)
      file.write_bytes(bytes(data))

  store = annotate_artifacts.open_spatialdata(path, use_consolidated=False)
  assert annotate_artifacts._spatialdata_repr(store) == expected


def test_spatialdata_summary(synthetic_stores):
  store = annotate_artifacts.open_spatialdata(synthetic_stores / "imaging.spatialdata.zarr")
  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_raw.yaml")
  structure = annotate_artifacts._spatialdata_structure(store, spec)
  obs, summary, attrs = annotate_artifacts._spatialdata_summary(store, structure)

  assert obs.shape[0] == 441
  assert attrs["dataset_id"] == "synthetic" and "spatialdata_attrs" not in attrs
  assert summary["n_vars"] == 248
  assert summary["n_transcripts"] == 20000
  assert summary["image_shapes"] == {"image": [1, 512, 512]}
  assert summary["ground_truth_level"] == "moderate"
  assert summary["observation_unit"] == "cell"
  assert summary["has_transcript_assignment"] is True and summary["has_cell_types"] is False
  assert [item["name"] for item in structure["labels"]] == ["cell_labels", "nucleus_labels"]
  assert structure["points"][0]["n_rows"] == 20000
  assert structure["tables"]["table"]["layers"][0]["name"] == "counts"


def test_spatialdata_summary_of_xenium():
  path = REPO_ROOT / "resources_test/common/mouse_brain_xenium/dataset.spatialdata.zarr"
  store = annotate_artifacts.open_spatialdata(path)
  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_dataset.yaml")
  structure = annotate_artifacts._spatialdata_structure(store, spec)
  _, summary, _ = annotate_artifacts._spatialdata_summary(store, structure)

  assert summary["n_transcripts"] == 243974
  assert summary["n_hvg"] == 248 and summary["n_pca_components"] > 0 and summary["knn_n_neighbors"] > 0
  assert summary["ground_truth_level"] == "moderate"


# curates a store against a throwaway local instance, with downloading disabled
CURATE_SCRIPT = """
import json, sys
import lamindb as ln

ln.setup.init(storage=sys.argv[1], modules="bionty")
sys.path.insert(0, sys.argv[2])
import annotate_artifacts

def refuse(*args, **kwargs):
  raise AssertionError("the store was downloaded")

ln.Artifact.load = refuse
ln.Artifact.cache = refuse
ln.Artifact.open = refuse

artifact = ln.Artifact(sys.argv[3], key=sys.argv[4]).save()
steps = [annotate_artifacts.annotate_artifact(artifact, annotate_artifacts.spec_for(artifact), modality="spatial")]
steps.append(annotate_artifacts.annotate_artifact(artifact, annotate_artifacts.spec_for(artifact), modality="spatial"))
artifact = ln.Artifact.get(artifact.uid)
values = artifact.features.get_values()
print(json.dumps({
  "steps": steps,
  "otype": artifact.otype,
  "schema": artifact.schema.name,
  "slots": sorted(artifact.schema.slots),
  "curated_slots": sorted(link.slot for link in artifact._links_schema.all()),
  "n_observations": artifact.n_observations,
  "cell_types": sorted(artifact.cell_types.values_list("ontology_id", flat=True)),
  "organisms": sorted(artifact.organisms.values_list("ontology_id", flat=True)),
  "values": {key: value for key, value in values.items() if key not in ["structure", "repr"]},
  # get_values splits strings at ", " on SQLite, where it undoes a GROUP_CONCAT
  "repr": artifact.json_values.get(feature__name="repr").value,
}, default=lambda labels: sorted(map(str, labels))))
"""


def test_spatialdata_curation_does_not_download(synthetic_stores, tmp_path):
  # anonymous, in its own settings directory, so neither the account nor its instances are touched
  env = {key: value for key, value in os.environ.items() if not key.startswith("LAMIN")}
  env["LAMIN_SETTINGS_DIR"] = str(tmp_path / "settings")
  script = tmp_path / "curate.py"
  script.write_text(CURATE_SCRIPT)
  result = subprocess.run(
    [
      sys.executable, str(script), str(tmp_path / "storage"), str(Path(__file__).parent),
      str(synthetic_stores / "cells.spatialdata.zarr"), "spatial/synthetic/raw.spatialdata.zarr",
    ],
    cwd=tmp_path, env=env, capture_output=True, text=True,
  )
  assert result.returncode == 0, result.stderr[-3000:]
  record = json.loads(result.stdout.strip().splitlines()[-1])

  assert record["steps"] == ["annotate", None]
  assert record["otype"] == "SpatialData"
  assert record["schema"] == "Raw spatial dataset"
  assert "points:transcripts" in record["slots"] and "tables:table:layers" in record["slots"]
  assert record["curated_slots"] == ["attrs", "tables:table:obs", "tables:table:var"]
  assert record["n_observations"] == 484
  assert record["cell_types"] == ["CL:0000127", "CL:0000129", "CL:0000540"]
  assert record["organisms"] == ["NCBITaxon:10090"]
  values = record["values"]
  assert values["dataset_name"] == "Synthetic" and values["cell_type_source"] == "author"
  assert values["has_cell_types"] is True and values["has_cell_type_ontology"] is True
  assert values["has_transcripts"] is False and values["has_cell_segmentation"] is False
  assert values["observation_unit"] == "cell" and values["ground_truth_level"] == "moderate"
  assert values["n_vars"] == 50 and "n_transcripts" not in values
  assert record["repr"] == _library_repr(synthetic_stores / "cells.spatialdata.zarr")


@pytest.mark.parametrize("annotated, has_repr, force, step", [
  (False, False, False, "annotate"),
  (False, True, False, "annotate"),
  # annotated before the repr feature existed
  (True, False, False, "repr"),
  (True, True, False, None),
  (True, True, True, "annotate"),
  (True, False, True, "annotate"),
])
def test_annotation_step(annotated, has_repr, force, step):
  assert annotate_artifacts.annotation_step(annotated, has_repr, force) == step


def test_formats_have_repr():
  assert annotate_artifacts.FORMATS["anndata_zarr"]["repr"] is annotate_artifacts._anndata_repr
  assert annotate_artifacts.FORMATS["mudata_zarr"]["repr"] is annotate_artifacts._mudata_repr
  assert annotate_artifacts.FORMATS["spatialdata_zarr"]["repr"] is annotate_artifacts._spatialdata_repr


def test_placeholder_registries_cover_cellxgene_unknowns():
  # CELLxGENE schema 5 allows "unknown" in these columns (and "na" for ethnicity), so they
  # need a placeholder term to validate; the Census release of 2025-11-08 has unknown cell types
  assert annotate_artifacts.PLACEHOLDER_REGISTRIES == {
    "cell_type_ontology_term_id": bt.CellType,
    "development_stage_ontology_term_id": bt.DevelopmentalStage,
    "self_reported_ethnicity_ontology_term_id": bt.Ethnicity,
    "sex_ontology_term_id": bt.Phenotype,
  }
