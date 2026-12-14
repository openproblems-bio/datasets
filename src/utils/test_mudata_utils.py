import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest

from dataset_metadata import check, inventory, read
from mudata_utils import MODALITIES, is_mudata, to_mudata


def _adata(obs_names, n_vars=4, **obs_columns):
  return ad.AnnData(
    layers={"counts": np.ones((len(obs_names), n_vars), dtype=np.int32)},
    obs=pd.DataFrame(obs_columns, index=obs_names),
    var=pd.DataFrame(index=[f"f{i}" for i in range(n_vars)]),
  )


CELLS = ["c1", "c2", "c3"]
HUMAN = {"organism": ["Homo sapiens"] * 3, "organism_ontology_term_id": ["NCBITaxon:9606"] * 3}
PAR = {
  "dataset_id": "x",
  "dataset_name": "X",
  "dataset_summary": "A summary.",
  "dataset_description": "A description.",
  "dataset_url": "https://example.org/x",
  "dataset_reference": ["10.1038/s41587-023-01881-x"],
  "dataset_license": "NOASSERTION",
  "dataset_data_access": "open",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "not_reported",
  "counts_source": "author",
  "counts_source_description": "Counted by the authors.",
  "input": "source.h5ad",
}


def test_modalities_maps_source_labels():
  assert MODALITIES == {"GEX": "rna", "ADT": "prot", "ATAC": "atac"}


def test_to_mudata_moves_shared_columns():
  rna = _adata(CELLS, cell_type=["a", "b", "a"], n_genes=[1, 2, 3])
  prot = _adata(CELLS, cell_type=["a", "b", "a"])
  mdata = to_mudata({"rna": rna, "prot": prot}, PAR)

  assert list(mdata.obs.columns) == ["cell_type"]
  assert list(mdata["rna"].obs.columns) == ["n_genes"]
  assert list(mdata["prot"].obs.columns) == []
  assert mdata.uns["dataset_id"] == "x"


def test_to_mudata_keeps_columns_that_differ():
  rna = _adata(CELLS, quality=[1, 2, 3])
  prot = _adata(CELLS, quality=[3, 2, 1])
  mdata = to_mudata({"rna": rna, "prot": prot}, PAR)

  assert "quality" not in mdata.obs.columns
  assert list(mdata["rna"].obs["quality"]) == [1, 2, 3]


def test_to_mudata_rejects_different_cells():
  rna = _adata(CELLS)
  prot = _adata(["c1", "c2", "c4"])
  with pytest.raises(ValueError, match="Modalities have different cells"):
    to_mudata({"rna": rna, "prot": prot}, PAR)


def test_to_mudata_has_no_prefixed_columns(tmp_path):
  rna = _adata(CELLS, cell_type=["a", "b", "a"], n_genes=[1, 2, 3])
  prot = _adata(CELLS, cell_type=["a", "b", "a"])
  path = tmp_path / "x.mudata.zarr"
  to_mudata({"rna": rna, "prot": prot}, PAR).write_zarr(path)

  back = md.read_zarr(path)
  assert list(back.obs.columns) == ["cell_type"]
  assert all(":" not in col for col in back.obs.columns)
  assert all(":" not in col for col in back["rna"].obs.columns)


def test_is_mudata(tmp_path):
  rna = _adata(CELLS)
  to_mudata({"rna": rna}, PAR).write_zarr(tmp_path / "x.mudata.zarr")
  rna.write_zarr(tmp_path / "x.anndata.zarr")

  assert is_mudata(str(tmp_path / "x.mudata.zarr"))
  assert not is_mudata(str(tmp_path / "x.anndata.zarr"))


def test_the_global_uns_is_the_dataset_store(tmp_path):
  rna = _adata(CELLS, **HUMAN)
  prot = _adata(CELLS, **HUMAN)
  mdata = to_mudata({"rna": rna, "prot": prot}, PAR)

  # the arguments that are not fields stay out, and the organism follows from the global obs
  assert "input" not in mdata.uns
  assert mdata.uns["dataset_organism_ontology_term_id"] == "NCBITaxon:9606"
  assert mdata.uns["dataset_schema_version"] == "2.0.0"
  assert check(inventory(*read(mdata))) == []
  mdata.write_zarr(tmp_path / "x.mudata.zarr")
  assert check(inventory(*read(md.read_zarr(tmp_path / "x.mudata.zarr")))) == []


def test_to_mudata_drops_the_dataset_metadata_of_modalities():
  rna = _adata(CELLS, **HUMAN)
  rna.uns = {"dataset_id": "source_id", "dataset_organism": "human", "counts_source": "vendor", "genome": "GRCh38"}
  mdata = to_mudata({"rna": rna}, PAR)

  assert dict(mdata["rna"].uns) == {"genome": "GRCh38"}
  assert mdata.uns["dataset_id"] == "x"
  assert mdata.uns["counts_source"] == "author"


def test_to_mudata_stops_on_annotation_columns_without_a_source():
  rna = _adata(CELLS, **HUMAN, lineage=["a", "b", "a"])
  with pytest.raises(ValueError, match="annotation_columns_source"):
    to_mudata({"rna": rna}, {**PAR, "annotation_columns": ["lineage"]})
