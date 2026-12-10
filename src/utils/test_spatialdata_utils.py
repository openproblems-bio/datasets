import json
import os
import shutil

import anndata as ad
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import spatialdata as sd
from spatialdata.models import PointsModel, ShapesModel
from spatialdata.transformations import Identity, Scale, Sequence, Translation, get_transformation

import dataset_metadata
from spatial_ground_truth import ITEMS, check, flags
from spatialdata_test_data import cells, imaging, spots, unannotated, vendor_only
from spatialdata_utils import (
  add_obs_constants,
  add_obs_disease,
  annotate,
  check_members,
  check_store,
  circles,
  coords_to_global,
  count,
  filter_table,
  inventory,
  read_table,
  region_as_list,
  remove_store,
  replace_points,
  set_dataset_attrs,
  temporary_directory,
  to_global,
  update_attrs,
  write,
)

CATEGORIES = ["images", "labels", "points", "shapes", "tables"]

PAR = {
  "input": "source.zarr",
  "dataset_id": "x",
  "dataset_name": "X",
  "dataset_summary": "Summary.",
  "dataset_description": "Description.",
  "dataset_url": "https://example.org/x",
  "dataset_reference": ["10.1000/a", "10.1000/b"],
  "dataset_source_id": None,
  "dataset_license": "CC0-1.0",
  "dataset_license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "unfiltered",
  "counts_source": "vendor",
  "counts_source_description": "Made by a pipeline.",
  "cell_type_source": "author",
  "cell_type_method": "manual",
  "cell_type_source_description": "Made by people.",
  "spatial_domain_source": None,
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": None,
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}


def _table(n_obs=3):
  return ad.AnnData(obs=pd.DataFrame(index=[f"c{i}" for i in range(n_obs)]))


@pytest.mark.parametrize(("make", "level"), [
  (imaging, "moderate"), (spots, "moderate"), (cells, "moderate"), (vendor_only, "none"), (unannotated, "none"),
])
def test_test_data_is_consistent(make, level):
  sdata = make()
  contents = inventory(sdata)
  assert check(contents) == []
  check_store(sdata, "The store is inconsistent:")
  assert flags(contents)["ground_truth_level"] == level == sdata.attrs["ground_truth_level"]


@pytest.mark.parametrize(("make", "lost"), [(vendor_only, "cell_type"), (unannotated, "spatial_domain")])
def test_test_data_without_ground_truth(make, lost):
  sdata = make()
  assert not {key for key in sdata.attrs if key.startswith(f"{lost}_")}
  assert flags(inventory(sdata))["ground_truth"] == []
  assert not flags(inventory(sdata))[{"cell_type": "has_cell_types", "spatial_domain": "has_spatial_domains"}[lost]]


def test_imaging_transcripts_are_assigned_to_cells_of_the_table():
  sdata = imaging()
  cell_id = sdata["transcripts"]["cell_id"].compute()

  assert str(cell_id.dtype) == "string"
  # some transcripts are not assigned to a cell, every other one to a cell of the table
  assert 0 < cell_id.isna().sum() < len(cell_id)
  assert cell_id.dropna().isin(sdata["table"].obs_names).all()


def test_imaging_polygons_and_transcripts_are_scaled_to_global():
  sdata = imaging()
  scale = 1 / sdata.attrs["micrometers_per_unit"]
  for name in ["transcripts", "cell_boundaries"]:
    affine = get_transformation(sdata[name], "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
    assert np.allclose(affine, np.diag([scale, scale, 1])), (name, affine)

  # in global, each polygon holds its cell's centroid and each assigned transcript lies in its cell's mask
  table = sdata["table"]
  polygons = sd.transform(sdata["cell_boundaries"], to_coordinate_system="global")
  centroids = gpd.GeoSeries(gpd.points_from_xy(*table.obsm["spatial"].T), index=table.obs_names)
  assert polygons.geometry.contains(centroids.loc[polygons.index]).all()
  transcripts = sdata["transcripts"].compute().dropna(subset=["cell_id"])
  x, y = (transcripts[["x", "y"]].to_numpy() * scale).T
  labels = np.asarray(sdata["cell_labels"]["scale0"]["image"])
  expected = table.obs["instance_id"].loc[transcripts["cell_id"]].to_numpy()
  assert np.array_equal(labels[y.astype(int), x.astype(int)], expected)


def _codecs(array_dir):
  with open(array_dir / "zarr.json") as f:
    return [codec["name"] for codec in json.load(f)["codecs"]]


def test_write_roundtrip(tmp_path):
  sdata = imaging()
  path = tmp_path / "raw.spatialdata.zarr"
  write(sdata, path)
  back = sd.read_zarr(path)

  for category in CATEGORIES:
    assert sorted(getattr(back, category)) == sorted(getattr(sdata, category)), category
  assert back.attrs == sdata.attrs
  assert back.coordinate_systems == ["global"]

  with open(path / "zarr.json") as f:
    root = json.load(f)
  assert root["zarr_format"] == 3
  assert "consolidated_metadata" in root

  # every array of the counts layer, which is sparse, is stored in shards
  counts = path / "tables" / "table" / "layers" / "counts"
  arrays = [meta.parent for meta in counts.rglob("zarr.json") if json.loads(meta.read_text())["node_type"] == "array"]
  assert arrays
  for array in arrays:
    assert _codecs(array) == ["sharding_indexed"], array


def test_write_replaces_existing_store(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(cells(), path)
  write(spots(), path)
  assert sorted(sd.read_zarr(path).shapes) == ["spots"]


def test_remove_store(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(cells(), path)
  remove_store(path)
  assert not path.exists()
  # a path that does not exist is fine, also as a string
  remove_store(str(path))
  assert list(tmp_path.iterdir()) == []


# the name that NFS gives a file that is deleted while it is open
NFS_NAME = ".nfs0000000000000001"


def _open_in_this_process(path):
  """Whether this process has the file at `path` open."""
  targets = set()
  for fd in os.listdir("/proc/self/fd"):
    try:
      targets.add(os.readlink(f"/proc/self/fd/{fd}"))
    except OSError:
      pass
  return os.path.realpath(path) in targets


def _delete_as_on_nfs(monkeypatch):
  """Make deleting a file do what NFS does while this process has it open: rename it to `.nfs...` in its directory,
  which can then not be removed until the file is closed."""
  unlink = os.unlink

  def fake(path, *, dir_fd=None):
    full = os.path.join(os.readlink(f"/proc/self/fd/{dir_fd}"), path) if dir_fd is not None else path
    if not _open_in_this_process(full):
      return unlink(path, dir_fd=dir_fd)
    os.rename(path, os.path.join(os.path.dirname(path), NFS_NAME), src_dir_fd=dir_fd, dst_dir_fd=dir_fd)

  monkeypatch.setattr(os, "unlink", fake)


def test_temporary_directory(tmp_path):
  with temporary_directory(tmp_path, ".loader_") as path:
    assert path.parent == tmp_path and path.name.startswith(".loader_") and path.is_dir()
    (path / "sub").mkdir()
    (path / "sub" / "file.txt").write_text("data")
  assert list(tmp_path.iterdir()) == []


def test_temporary_directory_survives_a_failed_removal(tmp_path, monkeypatch, capsys):
  output = tmp_path / "raw.spatialdata.zarr"
  _delete_as_on_nfs(monkeypatch)
  with temporary_directory(tmp_path, ".loader_") as path:
    (path / "outs").mkdir()
    (path / "outs" / "cells.zarr.zip").write_text("still open")
    (path / "outs" / "other.parquet").write_text("closed")
    handle = open(path / "outs" / "cells.zarr.zip")
    output.write_text("written")
    result = "the result of the block"
  try:
    # the block's output and result are kept, and what is left is named in one line, with the file that is open
    assert output.read_text() == "written" and result == "the result of the block"
    assert sorted(p.relative_to(path).as_posix() for p in path.rglob("*")) == ["outs", f"outs/{NFS_NAME}"]
    assert path.parent == tmp_path
    lines = [line for line in capsys.readouterr().out.splitlines() if line.startswith(">> Could not remove")]
    assert len(lines) == 1, lines
    assert f"'{path}'" in lines[0] and f"{path / 'outs'} (Directory not empty)" in lines[0]
    assert lines[0].endswith(f"files of it that are still open: outs/{NFS_NAME}")
  finally:
    handle.close()


def test_temporary_directory_closes_what_only_cycles_reference(tmp_path, monkeypatch, capsys):
  _delete_as_on_nfs(monkeypatch)

  class Lazy:
    """An object that keeps a file open until it is collected, like a lazily read element."""

    def __init__(self, path):
      self.file = open(path)
      self.myself = self

    def __del__(self):
      self.file.close()

  with temporary_directory(tmp_path, ".loader_") as path:
    (path / "cells.zarr.zip").write_text("open while referenced")
    lazy = Lazy(path / "cells.zarr.zip")
    del lazy
    assert _open_in_this_process(path / "cells.zarr.zip")
  assert not path.exists() and capsys.readouterr().out == ""


def test_temporary_directory_raises_the_error_of_the_block(tmp_path):
  with pytest.raises(ValueError, match="the block failed"):
    with temporary_directory(tmp_path, ".loader_") as path:
      (path / "file.txt").write_text("data")
      raise ValueError("the block failed")
  assert not path.exists()


def test_temporary_directory_raises_the_error_of_the_block_when_the_removal_fails(tmp_path, monkeypatch, capsys):
  _delete_as_on_nfs(monkeypatch)
  with pytest.raises(ValueError, match="the block failed"):
    with temporary_directory(tmp_path, ".loader_") as path:
      (path / "cells.zarr.zip").write_text("still open")
      handle = open(path / "cells.zarr.zip")
      raise ValueError("the block failed")
  handle.close()
  assert [p.name for p in path.iterdir()] == [NFS_NAME]
  assert ">> Could not remove the temporary directory" in capsys.readouterr().out


def test_temporary_directory_that_the_block_removed(tmp_path, capsys):
  with temporary_directory(tmp_path, ".loader_") as path:
    shutil.rmtree(path)
  assert list(tmp_path.iterdir()) == [] and capsys.readouterr().out == ""


def test_coords_to_global():
  coords = np.array([[1.0, 1.0], [0.5, 2.0]])
  scale = _shapes(**{"global": Scale([2.0, 4.0], axes=("x", "y"))})
  assert np.allclose(coords_to_global(scale, coords), [[2.0, 4.0], [1.0, 8.0]])
  # first scaled, then moved
  both = Sequence([Scale([2.0, 4.0], axes=("x", "y")), Translation([10.0, 20.0], axes=("x", "y"))])
  assert np.allclose(coords_to_global(_shapes(**{"global": both}), coords), [[12.0, 24.0], [11.0, 28.0]])


def _points(df, **kwargs):
  return PointsModel.parse(
    dd.from_pandas(df, npartitions=2), transformations={"global": Scale([2.0, 2.0], axes=("x", "y"))}, **kwargs
  )


def test_replace_points():
  df = pd.DataFrame({
    "x": [1.0, 2.0, 3.0], "y": [4.0, 5.0, 6.0], "gene": pd.Categorical(["a", "b", "a"]),
    "cell_id": pd.array(["c1", None, "c2"], dtype="string"), "qv": [30.0, 20.0, 10.0],
  })
  points = _points(df, feature_key="gene", instance_key="cell_id")
  # another frame, with the columns in another order
  new = df.iloc[:2][["qv", "cell_id", "gene", "y", "x"]]
  replaced = replace_points(points, new)

  assert list(replaced.columns) == ["qv", "cell_id", "gene", "y", "x"]
  assert replaced.attrs["spatialdata_attrs"] == {"feature_key": "gene", "instance_key": "cell_id"}
  assert get_transformation(replaced, get_all=True) == get_transformation(points, get_all=True)
  assert replaced.npartitions == points.npartitions
  pd.testing.assert_frame_equal(replaced.compute(), new)


def test_replace_points_keeps_points_without_keys():
  df = pd.DataFrame({"x": [1.0, 2.0], "y": [3.0, 4.0], "qv": [1.0, 2.0]})
  points = _points(df)
  replaced = replace_points(points, dd.from_pandas(df, npartitions=1))
  assert "spatialdata_attrs" not in replaced.attrs
  assert replaced.npartitions == 1
  pd.testing.assert_frame_equal(replaced.compute(), df)


def test_read_table_reads_group(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(imaging(), path)
  expected = sd.read_zarr(path)["table"]

  _assert_same_table(read_table(path), expected)

  # the other elements are not needed to read the table
  for category in ["images", "labels", "points", "shapes"]:
    shutil.rmtree(path / category)
  _assert_same_table(read_table(path), expected)


def _assert_same_table(table, expected):
  pd.testing.assert_frame_equal(table.obs, expected.obs)
  pd.testing.assert_frame_equal(table.var, expected.var)
  assert list(table.layers) == list(expected.layers)
  assert (table.layers["counts"] != expected.layers["counts"]).nnz == 0
  assert list(table.obsm) == list(expected.obsm)
  assert np.array_equal(table.obsm["spatial"], expected.obsm["spatial"])
  assert table.uns == expected.uns
  assert table.uns["spatialdata_attrs"] == {
    "region": "cell_labels", "region_key": "region", "instance_key": "instance_id",
  }


def test_region_as_list():
  table = annotate(_table(), "cell_labels")
  table.uns["spatialdata_attrs"]["region"] = np.array(["cell_labels"])
  assert region_as_list(table).uns["spatialdata_attrs"]["region"] == ["cell_labels"]
  assert region_as_list(_table()).uns == {}


def _shapes(**transformations):
  return ShapesModel.parse(np.array([[1.0, 2.0]]), geometry=0, radius=np.ones(1), transformations=transformations)


def test_to_global():
  scale = Scale([2.0, 2.0], axes=("x", "y"))

  sdata = sd.SpatialData(shapes={"a": _shapes(aligned=scale)})
  to_global(sdata)
  assert sdata.coordinate_systems == ["global"]
  assert get_transformation(sdata["a"], "global") == scale

  sdata = sd.SpatialData(shapes={"a": _shapes(aligned=scale, pixels=Identity())})
  to_global(sdata, source="aligned")
  assert list(get_transformation(sdata["a"], get_all=True)) == ["global"]
  assert get_transformation(sdata["a"], "global") == scale


def test_to_global_requires_source():
  with pytest.raises(ValueError, match="aligned"):
    to_global(sd.SpatialData(shapes={"a": _shapes(pixels=Identity())}), source="aligned")
  with pytest.raises(ValueError, match="several coordinate systems \\(pixels, aligned\\)"):
    to_global(sd.SpatialData(shapes={"a": _shapes(pixels=Identity(), aligned=Identity())}))


def test_to_global_without_transformations():
  sdata = sd.SpatialData(shapes={"a": _shapes()})
  sdata["a"].attrs["transform"] = {}
  with pytest.raises(ValueError, match="'a' has no coordinate system"):
    to_global(sdata)


def test_add_obs_constants():
  table = _table()
  add_obs_constants(table, PAR)

  assert "assay" not in table.obs
  for key in ["organism", "organism_ontology_term_id", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id"]:
    assert isinstance(table.obs[key].dtype, pd.CategoricalDtype), key
    assert list(table.obs[key]) == [PAR[key]] * 3, key


def test_add_obs_constants_adds_the_disease_when_given():
  table = _table()
  add_obs_constants(table, {**PAR, **DISEASE})
  assert [list(table.obs[key]) for key in DISEASE] == [[value] * 3 for value in DISEASE.values()]
  table = _table()
  add_obs_constants(table, PAR)
  assert not set(dataset_metadata.DISEASE_COLUMNS) & set(table.obs)
  with pytest.raises(ValueError, match="only given together"):
    add_obs_constants(_table(), {**PAR, "disease": "melanoma"})


@pytest.mark.parametrize("key", ["organism", "organism_ontology_term_id", "tissue_ontology_term_id"])
def test_add_obs_constants_requires_the_organism_and_ontology_ids(key):
  with pytest.raises(ValueError, match=f"Argument '{key}' is required"):
    add_obs_constants(_table(), {**PAR, key: None})


DISEASE = {"disease": "breast carcinoma", "disease_ontology_term_id": "MONDO:0004989"}


def test_add_obs_disease():
  table = _table()
  add_obs_disease(table, {**PAR, **DISEASE})
  for key, value in DISEASE.items():
    assert isinstance(table.obs[key].dtype, pd.CategoricalDtype), key
    assert list(table.obs[key]) == [value] * 3, key


def test_add_obs_disease_writes_nothing_without_a_disease():
  table = _table()
  add_obs_disease(table, {**PAR, "disease": None, "disease_ontology_term_id": None})
  add_obs_disease(table, PAR)
  assert not set(dataset_metadata.DISEASE_COLUMNS) & set(table.obs)


@pytest.mark.parametrize("key", ["disease", "disease_ontology_term_id"])
def test_add_obs_disease_needs_both(key):
  table = _table()
  with pytest.raises(ValueError, match="disease and disease_ontology_term_id are only given together"):
    add_obs_disease(table, {**PAR, **DISEASE, key: None})
  assert not set(dataset_metadata.DISEASE_COLUMNS) & set(table.obs)


def _cells_without_attrs():
  sdata = cells()
  sdata.attrs = {}
  return sdata


def test_set_dataset_attrs():
  sdata = _cells_without_attrs()
  sdata.tables["table"].obs["tissue"] = pd.Categorical(["brain"] * 60 + ["heart"] * (sdata["table"].n_obs - 60))
  set_dataset_attrs(sdata, {**PAR, "positions_source": "author", "positions_source_description": "Made by people."},
                    micrometers_per_unit=0.2125, other=None)
  assert sdata.attrs == {
    "dataset_id": "x",
    "dataset_name": "X",
    "dataset_summary": "Summary.",
    "dataset_description": "Description.",
    "dataset_url": "https://example.org/x",
    "dataset_reference": ["10.1000/a", "10.1000/b"],
    "dataset_license": "CC0-1.0",
    "dataset_license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
    "dataset_data_access": "not_applicable",
    "dataset_genome_reference": "not_reported",
    "dataset_gene_annotation": "not_reported",
    "dataset_cell_filtering": "unfiltered",
    "positions_source": "author",
    "positions_source_description": "Made by people.",
    "counts_source": "vendor",
    "counts_source_description": "Made by a pipeline.",
    "cell_type_source": "author",
    "cell_type_method": "manual",
    "cell_type_source_description": "Made by people.",
    "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
    # the values of the table, not of the arguments
    "dataset_organism": "Mus musculus",
    "dataset_organism_ontology_term_id": "NCBITaxon:10090",
    "dataset_assay": "spatial transcriptomics by high-throughput sequencing",
    "dataset_assay_ontology_term_id": "EFO:0030005",
    "dataset_tissue": "mixed",
    "dataset_tissue_ontology_term_id": "UBERON:0000955",
    "micrometers_per_unit": 0.2125,
    "ground_truth_level": "moderate",
  }
  check_store(sdata, "The store is inconsistent:")


@pytest.mark.parametrize(("method", "level"), [("manual", "moderate"), ("both", "moderate"), ("unknown", "none")])
def test_set_dataset_attrs_derives_the_ground_truth_level(method, level):
  sdata = _cells_without_attrs()
  par = {**PAR, "cell_type_method": method, "positions_source": "author", "positions_source_description": "Made."}
  set_dataset_attrs(sdata, par)
  assert sdata.attrs["ground_truth_level"] == level
  assert "micrometers_per_unit" not in sdata.attrs


def test_set_dataset_attrs_needs_the_organism_in_the_table():
  sdata = _cells_without_attrs()
  sdata.tables["table"].obs = sdata["table"].obs.drop(columns="organism")
  set_dataset_attrs(sdata, PAR)
  assert "dataset_organism" not in sdata.attrs
  with pytest.raises(ValueError, match="the cell table has no organism column"):
    check_store(sdata, "The store is inconsistent:")


def test_update_attrs_after_losing_an_annotation():
  sdata = imaging()
  before = dict(sdata.attrs)
  obs = sdata["table"].obs
  for column in ["cell_type", "cell_type_ontology_term_id"]:
    obs[column] = pd.Categorical([None] * len(obs), categories=["neuron"])
  obs["organism"] = pd.Categorical(["Homo sapiens"] * len(obs))
  obs["organism_ontology_term_id"] = pd.Categorical(["NCBITaxon:9606"] * 3 + ["NCBITaxon:10090"] * (len(obs) - 3))
  with pytest.raises(ValueError, match="cell_type_source"):
    check_store(sdata, "The store is inconsistent:")

  update_attrs(sdata)
  lost = {"cell_type_source", "cell_type_method", "cell_type_source_description"}
  assert set(before) - set(sdata.attrs) == lost
  assert sdata.attrs["dataset_organism"] == "Homo sapiens"
  assert sdata.attrs["dataset_organism_ontology_term_id"] == "mixed"
  assert (before["ground_truth_level"], sdata.attrs["ground_truth_level"]) == ("moderate", "none")
  unchanged = set(before) - lost - {"dataset_organism", "dataset_organism_ontology_term_id", "ground_truth_level"}
  assert {key: sdata.attrs[key] for key in unchanged} == {key: before[key] for key in unchanged}
  # the human observations now ask for how their data can be accessed
  sdata.attrs["dataset_data_access"] = "open"
  check_store(sdata, "The store is inconsistent:")


def test_update_attrs_after_losing_an_element():
  sdata = imaging()
  del sdata.labels["nucleus_labels"]
  sdata.attrs["nucleus_segmentation_method"] = "manual"
  sdata.attrs["ground_truth_level"] = "rich"
  update_attrs(sdata)
  assert not {key for key in sdata.attrs if key.startswith("nucleus_segmentation_")}
  assert sdata.attrs["ground_truth_level"] == "moderate"
  check_store(sdata, "The store is inconsistent:")


def test_update_attrs_keeps_a_consistent_store():
  for make in [imaging, spots, cells, vendor_only, unannotated]:
    sdata = make()
    before = dict(sdata.attrs)
    update_attrs(sdata)
    assert sdata.attrs == before, make.__name__


def test_circles():
  coords = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
  shapes = circles(coords, ["a", "b", "c"], radius=2.5)

  assert list(shapes.index) == ["a", "b", "c"]
  assert np.array_equal(np.column_stack([shapes.geometry.x, shapes.geometry.y]), coords)
  assert list(shapes["radius"]) == [2.5] * 3
  assert list(get_transformation(shapes, get_all=True)) == ["global"]


def test_annotate():
  table = annotate(_table(), "cell_circles")

  assert table.uns["spatialdata_attrs"] == {
    "region": "cell_circles",
    "region_key": "region",
    "instance_key": "instance_id",
  }
  assert list(table.obs["region"]) == ["cell_circles"] * 3
  assert list(table.obs["instance_id"]) == ["c0", "c1", "c2"]


def test_annotate_keeps_instance_key():
  table = _table()
  table.obs["label"] = [3, 1, 2]
  table = annotate(table, "cell_labels", instance_key="label")

  assert table.uns["spatialdata_attrs"]["instance_key"] == "label"
  assert list(table.obs["label"]) == [3, 1, 2]
  assert "instance_id" not in table.obs


def test_inventory():
  contents = inventory(imaging())
  sdata = imaging()
  store, obs, slot = dataset_metadata.read(sdata)
  expected = dataset_metadata.inventory(store, obs, slot)
  assert {key: contents[key] for key in expected} == expected

  assert contents["images"] == ["image"]
  assert sorted(contents["labels"]) == ["cell_labels", "nucleus_labels"]
  assert contents["shapes"] == ["cell_boundaries"]
  assert contents["points"] == {"transcripts": ["x", "y", "feature_name", "cell_id"]}
  assert contents["table"]["regions"] == ["cell_labels"]
  assert contents["table"]["n_cell_types"] == 3
  assert contents["table"]["n_spatial_domains"] == 0
  assert contents["table"]["n_obs"] == imaging()["table"].n_obs
  assert contents["slot"] == "attrs"
  assert "spatialdata_attrs" not in contents["store"]
  assert contents["store"]["cell_segmentation_source"] == "vendor"
  assert contents["obs_columns"] == contents["table"]["obs_columns"]
  assert contents["values"]["cell_type"] == ["astrocyte", "microglial cell", "neuron"]
  assert contents["values"]["organism_ontology_term_id"] == ["NCBITaxon:10090"]
  assert set(contents["coordinate_systems"]) == {
    "image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries",
  }
  assert all(systems == ["global"] for systems in contents["coordinate_systems"].values())
  assert json.loads(json.dumps(contents)) == contents


def test_inventory_counts_cell_types():
  contents = inventory(cells())
  assert contents["table"]["n_cell_types"] == 3
  assert "cell_type" in contents["table"]["obs_columns"]


@pytest.mark.parametrize(("terms", "expected"), [
  (["CL:0000540"], 1),
  (["CL:0000540", "unknown", "", None], 1),
  (["unknown", "", " ", "nan", None], 0),
  ([None], 0),
])
def test_inventory_counts_cell_type_ontology_terms(terms, expected):
  sdata = cells()
  table = sdata["table"]
  table.obs["cell_type_ontology_term_id"] = pd.Categorical([terms[i % len(terms)] for i in range(table.n_obs)])
  contents = inventory(sdata)
  assert contents["table"]["n_cell_type_ontology_terms"] == expected
  assert flags(contents)["has_cell_types"] is True
  assert flags(contents)["has_cell_type_ontology"] is (expected > 0)


def test_inventory_without_cell_type_ontology_terms():
  contents = inventory(spots())
  assert contents["table"]["n_cell_type_ontology_terms"] == 0


@pytest.mark.parametrize("label", ["", " ", "nan", "Unknown"])
def test_check_store_without_real_cell_types(label):
  sdata = cells()
  # neither the names nor the ontology terms are labels
  for column in ["cell_type", "cell_type_ontology_term_id"]:
    sdata["table"].obs[column] = pd.Categorical([label] * sdata["table"].n_obs)
  with pytest.raises(ValueError, match="'cell_type_source'] is set, but the dataset has no cell type annotations"):
    check_store(sdata, "The store is inconsistent:")
  update_attrs(sdata)
  assert sdata.attrs["ground_truth_level"] == "none"
  check_store(sdata, "The store is inconsistent:")


def test_inventory_counts_spatial_domains():
  contents = inventory(spots())
  assert contents["table"]["n_spatial_domains"] == 3
  assert contents["table"]["n_cell_types"] == 0


def _with_cell_id(sdata, cell_id):
  """`sdata` with `cell_id` as the cell ids of its transcripts, in 4 partitions."""
  points = sdata.points["transcripts"]
  transcripts = points.compute()
  transcripts["cell_id"] = cell_id
  sdata.points["transcripts"] = PointsModel.parse(
    dd.from_pandas(transcripts, npartitions=4),
    coordinates={"x": "x", "y": "y"},
    feature_key="feature_name",
    transformations=get_transformation(points, get_all=True),
  )
  return sdata


def _categorical(cell_id, extra):
  """`cell_id` as a categorical with every value and `extra` as categories."""
  return pd.Categorical(cell_id, categories=sorted({*cell_id.dropna(), *extra}))


def test_check_store():
  check_store(imaging(), "The store is inconsistent:")


def test_check_store_with_categorical_cell_ids():
  sdata = imaging()
  cell_id = sdata.points["transcripts"]["cell_id"].compute()
  # categories that no transcript has, as a subset of a categorical keeps them
  check_store(_with_cell_id(sdata, _categorical(cell_id, ["unused"])), "The store is inconsistent:")


def test_check_store_lists_every_problem():
  sdata = imaging()
  del sdata.attrs["cell_segmentation_source"]
  sdata.attrs["spatial_domain_source"] = "author"
  sdata.attrs["ground_truth_level"] = "rich"
  with pytest.raises(ValueError) as error:
    check_store(sdata, "The store is inconsistent:")
  assert str(error.value).splitlines() == [
    "The store is inconsistent:",
    *[f"  - {problem}" for problem in check(inventory(sdata))],
  ]
  assert len(str(error.value).splitlines()) == 4


def test_check_store_takes_a_store_without_ground_truth():
  sdata = imaging()
  sdata.attrs["cell_type_method"] = "algorithmic"
  with pytest.raises(ValueError, match="'ground_truth_level'] is 'moderate', expected 'none'"):
    check_store(sdata, "The store is inconsistent:")
  update_attrs(sdata)
  check_store(sdata, "The store is inconsistent:")


@pytest.mark.parametrize("categorical", [False, True])
def test_check_store_finds_transcripts_of_cells_not_in_the_table(categorical):
  sdata = imaging()
  cell_id = sdata.points["transcripts"]["cell_id"].compute().reset_index(drop=True)
  assigned = cell_id.index[cell_id.notna()]
  cell_id[[assigned[0], assigned[-1]]] = "not_a_cell"
  if categorical:
    cell_id = _categorical(cell_id, ["unused"])
  message = r"2 transcripts assigned to 1 cell not in the table: \['not_a_cell'\]$"
  with pytest.raises(ValueError, match=message):
    check_store(_with_cell_id(sdata, cell_id), "The store is inconsistent:")


def test_count():
  assert [count(n, "cell") for n in [0, 1, 2]] == ["0 cells", "1 cell", "2 cells"]
  assert [count(n, "nucleus") for n in [1, 2]] == ["1 nucleus", "2 nuclei"]


def _counts(feature_names=("Gene0", "Gene1", "Gene2")):
  """4 spots x 3 genes: the spots have 10, 3, 2 and 8 counts of 1, 3, 1 and 2 genes, the genes 15, 5 and 3 counts
  in 3, 2 and 2 spots."""
  counts = sp.csr_matrix(np.array([[10, 0, 0], [1, 1, 1], [0, 0, 2], [4, 4, 0]], dtype=np.int32))
  return ad.AnnData(
    X=counts,
    obs=pd.DataFrame(index=[f"s{i}" for i in range(4)]),
    var=pd.DataFrame({"feature_name": list(feature_names)}, index=[f"g{i}" for i in range(3)]),
  )


@pytest.mark.parametrize(("key", "value", "spots", "genes"), [
  ("spot_filter_min_counts", 5, ["s0", "s3"], ["g0", "g1", "g2"]),
  ("spot_filter_min_genes", 2, ["s1", "s3"], ["g0", "g1", "g2"]),
  ("gene_filter_min_counts", 4, ["s0", "s1", "s2", "s3"], ["g0", "g1"]),
  ("gene_filter_min_spots", 3, ["s0", "s1", "s2", "s3"], ["g0"]),
])
@pytest.mark.parametrize("dense", [False, True])
def test_filter_table(key, value, spots, genes, dense):
  table = _counts()
  if dense:
    table.X = table.X.toarray()
  table = filter_table(table, {key: value}, "spot")
  assert list(table.obs_names) == spots
  assert list(table.var_names) == genes
  assert not table.is_view
  assert (sp.csr_matrix(table.X) != _counts()[spots, genes].X).nnz == 0


def test_filter_table_filters_genes_on_the_spots_that_are_left():
  # g1 and g2 are in 2 spots of all 4, but only g0 is in both of the spots with at least 5 counts
  table = filter_table(_counts(), {"spot_filter_min_counts": 5, "gene_filter_min_spots": 2}, "spot")
  assert list(table.obs_names) == ["s0", "s3"]
  assert list(table.var_names) == ["g0"]


def test_filter_table_removes_mitochondrial_genes_after_the_filters():
  # the gene filter leaves only the mitochondrial genes
  par = {"gene_filter_min_counts": 4, "remove_mitochondrial": True}
  with pytest.raises(ValueError, match=r"^The filters remove every gene \(remove_mitochondrial\)$"):
    filter_table(_counts(["mt-Co1", "MT-ND1", "Gene2"]), par, "spot")


def test_filter_table_without_filters():
  for par in [{}, {
    "spot_filter_min_counts": None, "spot_filter_min_genes": None, "gene_filter_min_counts": None,
    "gene_filter_min_spots": None, "remove_mitochondrial": False,
  }]:
    table = filter_table(_counts(["MT-CO1", "mt-Nd1", "mt:CoI"]), par, "spot")
    assert list(table.obs_names) == list(_counts().obs_names)
    assert list(table.var_names) == list(_counts().var_names)
    assert (table.X != _counts().X).nnz == 0


@pytest.mark.parametrize(("key", "value", "message"), [
  ("spot_filter_min_counts", 100, "every nucleus (spot_filter_min_counts = 100)"),
  ("spot_filter_min_genes", 4, "every nucleus (spot_filter_min_genes = 4)"),
  ("gene_filter_min_counts", 100, "every gene (gene_filter_min_counts = 100)"),
  ("gene_filter_min_spots", 5, "every gene (gene_filter_min_spots = 5)"),
])
def test_filter_table_fails_when_nothing_is_left(key, value, message):
  with pytest.raises(ValueError) as error:
    filter_table(_counts(), {key: value}, "nucleus")
  assert str(error.value) == f"The filters remove {message}"


@pytest.mark.parametrize("name", ["MT-CO1", "mt-Co1", "mt:CoI"])
def test_filter_table_removes_mitochondrial_genes(name):
  table = filter_table(_counts(["Gene0", name, "Mtor"]), {"remove_mitochondrial": True}, "spot")
  assert list(table.var["feature_name"]) == ["Gene0", "Mtor"]
  assert list(table.var_names) == ["g0", "g2"]


@pytest.mark.parametrize("name", ["../escaped.txt", "a/../../escaped.txt", "/etc/escaped.txt"])
def test_check_members_refuses_members_outside_the_directory(tmp_path, name):
  with pytest.raises(ValueError, match=f"Archive member '{name}' would be extracted outside the extraction directory"):
    check_members(["a/b.txt", name], tmp_path / "extracted")


def test_check_members(tmp_path):
  check_members([".", "a", "a/b.txt", "a/../c.txt"], tmp_path / "extracted")


def test_check_store_without_cell_ids():
  sdata = imaging()
  points = sdata.points["transcripts"]
  sdata.points["transcripts"] = PointsModel.parse(
    points.compute().drop(columns="cell_id"),
    coordinates={"x": "x", "y": "y"},
    feature_key="feature_name",
    transformations=get_transformation(points, get_all=True),
  )
  update_attrs(sdata)
  assert "transcript_assignment_source" not in sdata.attrs
  check_store(sdata, "The store is inconsistent:")
  del sdata.points["transcripts"]
  update_attrs(sdata)
  assert not {key for key in sdata.attrs if key.startswith("transcripts_")}
  check_store(sdata, "The store is inconsistent:")
  assert set(dataset_metadata.provenance_keys("counts", ITEMS["counts"])) <= set(sdata.attrs)
