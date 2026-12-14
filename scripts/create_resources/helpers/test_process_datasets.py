"""Tests for process_datasets.py, without a LaminDB instance.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
import process_datasets  # noqa: E402

UID = "abcdefghijklmnop0000"
STAGING = "openproblems-bio/openproblems-staging"


def test_scrnaseq_key():
  assert process_datasets.raw_key_to_param("datasets/scrnaseq/cellxgene_census/hlca/raw.anndata.zarr", UID, "openproblems-bio/openproblems-staging") == {
    "id": "cellxgene_census/hlca",
    "input": f"lamin://openproblems-bio/openproblems-staging/artifact/{UID}",
    "output_dataset": "$id/dataset.anndata.zarr",
  }


def test_mudata_key():
  param = process_datasets.raw_key_to_param("datasets/multimodal/openproblems_neurips2021/bmmc_cite/raw.mudata.zarr", UID, "openproblems-bio/openproblems-staging")
  assert param["id"] == "openproblems_neurips2021/bmmc_cite"
  assert param["output_dataset"] == "$id/dataset.mudata.zarr"


def test_op3_key():
  param = process_datasets.raw_key_to_param("datasets/scrnaseq/openproblems_op3/raw.anndata.zarr", UID, "openproblems-bio/openproblems-staging")
  assert param["id"] == "openproblems_op3"


def test_rejects_processed_key():
  with pytest.raises(ValueError):
    process_datasets.raw_key_to_param("datasets/scrnaseq/cellxgene_census/hlca/dataset.anndata.zarr", UID, "openproblems-bio/openproblems-staging")


def test_rejects_test_resource_key():
  with pytest.raises(ValueError):
    process_datasets.raw_key_to_param("resources_test/datasets/cxg_mouse_pancreas_atlas/raw.anndata.zarr", UID, "openproblems-bio/openproblems-staging")


def test_rejects_key_without_datasets_prefix():
  # datasets published before the datasets/ prefix are not processed again
  with pytest.raises(ValueError):
    process_datasets.raw_key_to_param("scrnaseq/cellxgene_census/hlca/raw.anndata.zarr", UID, STAGING)


def test_spatialdata_key():
  assert process_datasets.raw_key_to_param("datasets/spatial/tenx_xenium/xenium/mouse_brain_rep1/raw.spatialdata.zarr", UID, STAGING) == {
    "id": "tenx_xenium/xenium/mouse_brain_rep1",
    "input": f"lamin://{STAGING}/artifact/{UID}",
    "output_dataset": "$id/dataset.spatialdata.zarr",
  }


@pytest.mark.parametrize("key", [
  "datasets/spatial/tenx_xenium/xenium/mouse_brain_rep1/raw.anndata.zarr",
  "datasets/scrnaseq/cellxgene_census/hlca/raw.spatialdata.zarr",
  "datasets/multimodal/openproblems_neurips2021/bmmc_cite/raw.anndata.zarr",
  "datasets/scrnaseq/cellxgene_census/hlca/raw.mudata.zarr",
])
def test_rejects_format_of_another_modality(key):
  with pytest.raises(ValueError, match="format"):
    process_datasets.raw_key_to_param(key, UID, STAGING)


class FakeArtifact:
  """`ln.Artifact.connect(instance).filter(...)`, returning artifacts with these keys."""

  def __init__(self, keys):
    self.keys = keys

  def connect(self, instance):
    return self

  def filter(self, key__startswith, is_latest):
    assert is_latest
    return [
      type("Artifact", (), {"key": key, "uid": f"uid{i:017d}"})
      for i, key in enumerate(self.keys)
      if key.startswith(key__startswith)
    ]


def fake_lamindb(monkeypatch, keys):
  monkeypatch.setitem(sys.modules, "lamindb", type(sys)("lamindb"))
  sys.modules["lamindb"].Artifact = FakeArtifact(keys)


def test_latest_raw_datasets_skips_other_keys(monkeypatch):
  fake_lamindb(monkeypatch, [
    "datasets/spatial/b/raw.spatialdata.zarr",
    "datasets/spatial/b/dataset.spatialdata.zarr",
    "datasets/spatial/a/raw.spatialdata.zarr",
    "datasets/scrnaseq/c/raw.anndata.zarr",
    "spatial/d/raw.spatialdata.zarr",
  ])
  datasets = process_datasets.latest_raw_datasets(STAGING, "spatial")
  assert [dataset["id"] for dataset in datasets] == ["a", "b"]
  assert datasets[0]["input"] == f"lamin://{STAGING}/artifact/uid00000000000000002"


def test_latest_raw_datasets_refuses_the_format_of_another_modality(monkeypatch):
  fake_lamindb(monkeypatch, ["datasets/spatial/a/raw.spatialdata.zarr", "datasets/spatial/b/raw.anndata.zarr"])
  with pytest.raises(ValueError, match="datasets/spatial/b/raw.anndata.zarr"):
    process_datasets.latest_raw_datasets(STAGING, "spatial")


def test_load_scripts():
  names = {module.__name__ for module in process_datasets.LOAD_SCRIPTS}
  assert {"cellxgene_census", "openproblems_op3", "openproblems_neurips2021_bmmc", "openproblems_neurips2022_pbmc"} <= names
  assert not names & {"helpers", "audit", "process_datasets", "test_helpers"}


def test_large_ids_come_from_the_load_scripts():
  assert process_datasets.LARGE_IDS >= {
    "cellxgene_census/tabula_sapiens",
    "cellxgene_census/human_retina_cell_atlas",
    "openproblems_op3",
    "openproblems_neurips2022/pbmc_multiome",
  }
  assert "cellxgene_census/hlca" not in process_datasets.LARGE_IDS


@pytest.mark.parametrize("modality,workflow", [
  ("scrnaseq", "scrnaseq/process_scrnaseq"),
  ("multimodal", "multimodal/process_multimodal"),
  ("spatial", "spatial/process_spatial"),
])
def test_process_workflow(modality, workflow, monkeypatch):
  launched = []
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)
  monkeypatch.delenv("ALLOW_INSTANCE", raising=False)
  monkeypatch.setattr(sys, "argv", ["process_datasets.py", modality, "--dry-run"])
  monkeypatch.setattr(process_datasets, "latest_raw_datasets", lambda instance, modality: [{"id": "foo"}])
  monkeypatch.setattr(process_datasets.helpers, "launch_datasets", lambda *args: launched.append(args[:4]))
  process_datasets.main()
  assert launched == [(workflow, [{"id": "foo", "large": False}], {}, modality)]
