import anndata as ad
import numpy as np
import pandas as pd
import pytest

from source_keys import check, keys, problems

KEPT = {"obs": {"cell_type": "obs['cell_type']", "donor": "obs['donor_id']"}, "layers": {"counts": "layers['counts']"}}
DROPPED = {"obs": {"is_train": "the split of the competition, which says nothing about the cell"}}


def _adata():
  obs = pd.DataFrame({"cell_type": ["B", "T"], "donor": ["d1", "d2"], "is_train": [True, False]}, index=["a", "b"])
  return ad.AnnData(obs=obs, var=pd.DataFrame(index=["g1"]), layers={"counts": np.ones((2, 1))})


def test_keys():
  found = keys(_adata())
  assert found["obs"] == ["cell_type", "donor", "is_train"] and found["layers"] == ["counts"]
  assert found["var"] == [] and found["uns"] == [] and found["obsm"] == []
  assert keys(_adata(), ["obs"]) == {"obs": ["cell_type", "donor", "is_train"]}


def test_x_is_not_a_key():
  # anndata lists X among the layers, as the key None, from version 0.12
  adata = _adata()
  adata.X = np.zeros((2, 1))
  assert keys(adata)["layers"] == ["counts"]


def test_every_key_is_kept_or_dropped():
  assert problems(keys(_adata()), KEPT, DROPPED) == []
  check(keys(_adata()), KEPT, DROPPED)
  # a key that the source does not have is not a problem: sources differ between datasets
  assert problems({"obs": ["cell_type"]}, KEPT, DROPPED) == []


def test_a_new_key_stops_the_loader():
  adata = _adata()
  adata.obs["leiden"] = ["0", "1"]
  adata.obsm["X_umap"] = np.zeros((2, 2))
  messages = [
    "obs['leiden'] of the source is neither kept nor dropped",
    "obsm['X_umap'] of the source is neither kept nor dropped",
  ]
  assert problems(keys(adata), KEPT, DROPPED) == messages
  with pytest.raises(ValueError, match="add each to KEPT or DROPPED") as error:
    check(keys(adata), KEPT, DROPPED)
  assert all(message in str(error.value) for message in messages)


def test_a_key_is_not_both_and_a_drop_has_a_reason():
  assert problems({}, KEPT, {"obs": {"donor": "duplicate", "is_train": " "}}) == [
    "obs['donor'] of the source is both kept and dropped",
    "obs['is_train'] of the source is dropped without a reason",
  ]
