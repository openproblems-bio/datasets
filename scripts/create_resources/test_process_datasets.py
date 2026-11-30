"""Tests for process_datasets.py, without a LaminDB instance.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import process_datasets  # noqa: E402

UID = "abcdefghijklmnop0000"


def test_scrnaseq_key():
  assert process_datasets.raw_key_to_param("scrnaseq/cellxgene_census/hlca/raw.anndata.zarr", UID, "openproblems/data-dev") == {
    "id": "cellxgene_census/hlca",
    "input": f"lamin://openproblems/data-dev/artifact/{UID}",
    "output_dataset": "$id/dataset.anndata.zarr",
  }


def test_mudata_key():
  param = process_datasets.raw_key_to_param("multimodal/openproblems_neurips2021/bmmc_cite/raw.mudata.zarr", UID, "openproblems/data-dev")
  assert param["id"] == "openproblems_neurips2021/bmmc_cite"
  assert param["output_dataset"] == "$id/dataset.mudata.zarr"


def test_spatialdata_key():
  assert process_datasets.raw_key_to_param("spatial/tenx_xenium/xenium/mouse_brain_rep1/raw.spatialdata.zarr", UID, "openproblems/data-dev") == {
    "id": "tenx_xenium/xenium/mouse_brain_rep1",
    "input": f"lamin://openproblems/data-dev/artifact/{UID}",
    "output_dataset": "$id/dataset.spatialdata.zarr",
  }


def test_op3_key():
  param = process_datasets.raw_key_to_param("scrnaseq/openproblems_op3/raw.anndata.zarr", UID, "openproblems/data-dev")
  assert param["id"] == "openproblems_op3"


def test_rejects_processed_key():
  with pytest.raises(ValueError):
    process_datasets.raw_key_to_param("scrnaseq/cellxgene_census/hlca/dataset.anndata.zarr", UID, "openproblems/data-dev")


@pytest.mark.parametrize("key", [
  "spatial/tenx_xenium/xenium/mouse_brain_rep1/raw.anndata.zarr",
  "scrnaseq/cellxgene_census/hlca/raw.spatialdata.zarr",
  "multimodal/openproblems_neurips2021/bmmc_cite/raw.anndata.zarr",
  "scrnaseq/cellxgene_census/hlca/raw.mudata.zarr",
])
def test_rejects_format_of_another_modality(key):
  with pytest.raises(ValueError, match="format"):
    process_datasets.raw_key_to_param(key, UID, "openproblems/data-dev")


def test_rejects_test_resource_key():
  with pytest.raises(ValueError):
    process_datasets.raw_key_to_param("resources_test/datasets/cxg_mouse_pancreas_atlas/raw.anndata.zarr", UID, "openproblems/data-dev")


def test_large_ids_come_from_the_load_scripts():
  assert process_datasets.LARGE_IDS == {
    "cellxgene_census/tabula_sapiens",
    "cellxgene_census/human_retina_cell_atlas",
    "openproblems_op3",
    "openproblems_neurips2022/pbmc_multiome",
  }


@pytest.mark.parametrize("modality,workflow", [
  ("scrnaseq", "scrnaseq/process_scrnaseq"),
  ("multimodal", "multimodal/process_multimodal"),
  ("spatial", "spatial/process_spatial"),
])
def test_process_workflow(modality, workflow, monkeypatch):
  launched = []
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)
  monkeypatch.setattr(sys, "argv", ["process_datasets.py", modality, "--dry-run"])
  monkeypatch.setattr(process_datasets, "latest_raw_datasets", lambda instance, modality: [{"id": "foo"}])
  monkeypatch.setattr(process_datasets.helpers, "launch_datasets", lambda *args: launched.append(args[:4]))
  process_datasets.main()
  assert launched == [(workflow, [{"id": "foo", "large": False}], {}, modality)]
