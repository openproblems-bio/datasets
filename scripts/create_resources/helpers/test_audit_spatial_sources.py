"""Tests for helpers/audit_spatial_sources.py, without downloading anything. They need anndata and h5py and are skipped
without them, so run them with:

    uv run --with pytest --with anndata --with h5py pytest scripts/create_resources/helpers/test_audit_spatial_sources.py -v
"""

import sys
from pathlib import Path

import pytest

ad = pytest.importorskip("anndata")
h5py = pytest.importorskip("h5py")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
from helpers import audit_spatial_sources as sources_audit  # noqa: E402


def write_h5ad(path, x, var_names, totals=None):
  n_obs = x.shape[0]
  rng = np.random.default_rng(0)
  obs = pd.DataFrame(
    {
      "cell_type": pd.Categorical(["B", "T"] * (n_obs // 2), categories=["B", "T"]),
      "leiden": pd.Categorical([str(i % 3) for i in range(n_obs)]),
      "n_counts": np.linspace(1.5, 9.5, n_obs),
    },
    index=[f"cell{i}" for i in range(n_obs)],
  )
  if totals is not None:
    obs["total_counts"] = totals
  spatial = np.column_stack([np.linspace(10, 20, n_obs), rng.uniform(-5, 5, n_obs)])
  adata = ad.AnnData(
    X=x,
    obs=obs,
    var=pd.DataFrame(index=pd.Index(var_names, name="gene_ids")),
    obsm={"spatial": spatial},
    uns={"foo": "bar"},
  )
  adata.layers["counts"] = sp.csr_matrix(np.ones(x.shape, dtype=np.int64))
  adata.write_h5ad(path)
  return adata


def test_summarize_h5ad_counts(tmp_path):
  counts = sp.random(20, 6, density=0.5, format="csr", random_state=0, dtype=np.float32)
  counts.data = np.ceil(counts.data * 10)
  totals = np.asarray(counts.sum(axis=1)).ravel()
  adata = write_h5ad(tmp_path / "a.h5ad", counts, [f"Gene{i}" for i in range(6)], totals)

  with h5py.File(tmp_path / "a.h5ad", "r") as f:
    s = sources_audit.summarize_h5ad(f)

  assert s["n_obs"] == 20
  assert s["n_vars"] == 6

  ct = s["obs"]["cell_type"]
  assert ct["dtype"] == "categorical"
  assert ct["n_categories"] == 2
  assert ct["categories"] == ["B", "T"]
  assert s["obs"]["leiden"]["numeric_categories"] is True
  assert ct["numeric_categories"] is False

  num = s["obs"]["n_counts"]
  assert num["dtype"] == "float64"
  assert num["min"] == 1.5
  assert num["max"] == 9.5

  spatial = s["obsm"]["spatial"]
  assert spatial["shape"] == (20, 2)
  assert spatial["x_range"] == (10.0, 20.0)
  y = adata.obsm["spatial"][:, 1]
  assert spatial["y_range"] == (y.min(), y.max())

  assert s["uns"] == {"foo": "string"}

  assert s["var"]["index_name"] == "gene_ids"
  assert s["var"]["first_names"] == ["Gene0", "Gene1", "Gene2", "Gene3", "Gene4"]
  assert s["var"]["id_kind"] == "symbols"
  assert s["var"]["n_duplicated"] == 0

  assert s["x"]["encoding"] == "csr_matrix"
  assert s["x"]["integer"] is True
  assert s["x"]["totals_column"] == "total_counts"
  assert s["x"]["row_sum_ratio"] == 1.0
  assert s["x"]["stored_zeros"] == 0
  assert s["x"]["share_ones"] == np.mean(counts.data == 1)
  assert s["x"]["median_nonzero"] == np.median(counts.data)
  assert s["layers"]["counts"]["integer"] is True


def test_summarize_h5ad_normalised_dense(tmp_path):
  x = np.random.default_rng(1).normal(size=(20, 3))
  write_h5ad(tmp_path / "b.h5ad", x, ["ENSMUSG00000000001", "ENSMUSG00000000003", "ENSMUSG00000000028"])

  with h5py.File(tmp_path / "b.h5ad", "r") as f:
    s = sources_audit.summarize_h5ad(f)

  assert s["x"]["encoding"] == "array"
  assert s["x"]["integer"] is False
  assert s["x"]["sample_min"] < 0
  assert s["var"]["id_kind"] == "ensembl"


def test_summarize_h5ad_integer_but_not_counts(tmp_path):
  # whole numbers with the sparsity of the counts, as in the Stereo-seq X: integer-valued, not counts
  counts = sp.random(20, 6, density=0.5, format="csr", random_state=0, dtype=np.float32)
  counts.data = np.ceil(counts.data * 50)
  totals = np.asarray(counts.sum(axis=1)).ravel()
  x = sp.csr_matrix((np.floor(np.log1p(counts.data) / 2), counts.indices, counts.indptr), shape=counts.shape)
  assert (x.data == 0).any()
  write_h5ad(tmp_path / "d.h5ad", x, [f"Gene{i}" for i in range(6)], totals)

  with h5py.File(tmp_path / "d.h5ad", "r") as f:
    s = sources_audit.summarize_h5ad(f)

  assert s["x"]["integer"] is True
  assert s["x"]["stored_zeros"] > 0
  assert s["x"]["row_sum_ratio"] < 0.5


def label(n, numeric=False):
  cats = [str(i) for i in range(n)] if numeric else [f"type{i}" for i in range(n)]
  return {"dtype": "categorical", "n_categories": n, "categories": cats, "numeric_categories": numeric}


def test_classify_labels_and_level():
  found = sources_audit.classify_labels({"cluster": label(5), "region": label(3)}, n_obs=100)
  assert found["cell_type"] == [("cluster", 5, "author? unsure")]
  assert found["domain"] == [("region", 3, "author? unsure")]
  assert sources_audit.ground_truth_level(found) == ("rich", 2)

  found = sources_audit.classify_labels({"cluster": label(5, numeric=True)}, n_obs=100)
  assert found["cell_type"] == [("cluster", 5, "computed")]
  assert sources_audit.ground_truth_level(found) == ("none", 0)

  found = sources_audit.classify_labels({"annotation": label(10), "leiden": label(7, numeric=True)}, n_obs=100)
  assert found["cell_type"] == [("annotation", 10, "author? unsure"), ("leiden", 7, "computed")]
  assert sources_audit.ground_truth_level(found) == ("moderate", 1)

  found = sources_audit.classify_labels({"leiden": label(12, numeric=True)}, n_obs=100)
  assert sources_audit.ground_truth_level(found) == ("none", 0)


def test_summarize_h5ad_legacy_categories(tmp_path):
  counts = sp.csr_matrix(np.ones((20, 3), dtype=np.float32))
  write_h5ad(tmp_path / "c.h5ad", counts, ["a", "b", "c"])
  # rewrite cell_type the way anndata 0.7 stored categoricals: codes in obs, categories apart
  with h5py.File(tmp_path / "c.h5ad", "r+") as f:
    codes = f["obs/cell_type/codes"][()]
    del f["obs/cell_type"]
    f["obs/cell_type"] = codes
    f.create_dataset("obs/__categories/cell_type", data=np.array([b"B", b"T"]))

  with h5py.File(tmp_path / "c.h5ad", "r") as f:
    s = sources_audit.summarize_h5ad(f)

  assert s["obs"]["cell_type"]["dtype"] == "categorical"
  assert s["obs"]["cell_type"]["categories"] == ["B", "T"]
  assert "__categories" not in s["obs"]


def test_load_sources():
  missing = [name for name in ["zenodo.py", "zenodo_slidetags.py"] if not (Path(__file__).parent.parent / name).exists()]
  if missing:
    pytest.skip(f"{', '.join(missing)} not there")
  sources = sources_audit.load_sources()
  # every file once: the two seqFISH planes share a file, and the labels of the hippocampus puck
  # are a file of their own
  inputs = [s["input"] for s in sources]
  assert len(inputs) == len(set(inputs)) == 28
  techs = pd.Series([s["id"].split("/")[1] for s in sources]).value_counts().to_dict()
  assert techs == {
    "visium": 2, "dbitseq": 6, "merfish": 5, "seqfish": 1, "slideseqv2": 5,
    "stereoseq": 5, "slidetags": 4,
  }
  assert any("palla2021squidpy_Slide-seqV2_Mouse_Cortex" in input for input in inputs)
  assert all(input.startswith("https://zenodo.org/records/") for input in inputs)
  assert all(s["organism"] for s in sources)
