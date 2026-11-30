import json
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
from spatialdata.transformations import Identity, Scale, get_transformation

from spatial_ground_truth import check, flags
from spatialdata_test_data import cells, imaging, spots
from spatialdata_utils import (
  add_obs_constants,
  annotate,
  check_members,
  check_store,
  circles,
  count,
  dataset_attrs,
  filter_table,
  inventory,
  read_table,
  region_as_list,
  to_global,
  write,
)

CATEGORIES = ["images", "labels", "points", "shapes", "tables"]

PAR = {
  "input": "source.zarr",
  "dataset_id": "x",
  "dataset_name": "X",
  "dataset_url": None,
  "dataset_reference": ["@article{a}", "@article{b}"],
  "dataset_summary": "Summary.",
  "dataset_description": "Description.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": None,
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}


def _table(n_obs=3):
  return ad.AnnData(obs=pd.DataFrame(index=[f"c{i}" for i in range(n_obs)]))


@pytest.mark.parametrize(("make", "level"), [(imaging, "moderate"), (spots, "minimal"), (cells, "moderate")])
def test_test_data_is_consistent(make, level):
  contents = inventory(make())
  assert check(contents) == []
  assert flags(contents)["ground_truth_level"] == level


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


def test_add_obs_constants_requires_ontology_ids():
  with pytest.raises(ValueError, match="tissue_ontology_term_id"):
    add_obs_constants(_table(), {**PAR, "tissue_ontology_term_id": None})


def test_dataset_attrs():
  attrs = dataset_attrs(PAR, cell_type_source="author", spatial_domain_source=None, micrometers_per_unit=0.2125)
  assert attrs == {
    "dataset_id": "x",
    "dataset_name": "X",
    "dataset_reference": ["@article{a}", "@article{b}"],
    "dataset_summary": "Summary.",
    "dataset_description": "Description.",
    "cell_type_source": "author",
    "micrometers_per_unit": 0.2125,
  }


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

  assert contents["images"] == ["image"]
  assert sorted(contents["labels"]) == ["cell_labels", "nucleus_labels"]
  assert contents["shapes"] == ["cell_boundaries"]
  assert contents["points"] == {"transcripts": ["x", "y", "feature_name", "cell_id"]}
  assert contents["table"]["regions"] == ["cell_labels"]
  assert contents["table"]["n_cell_types"] == 0
  assert contents["table"]["n_spatial_domains"] == 0
  assert contents["table"]["n_obs"] == imaging()["table"].n_obs
  assert contents["table"]["n_vars"] == imaging()["table"].n_vars
  assert "spatialdata_attrs" not in contents["attrs"]
  assert contents["attrs"]["segmentation_source"] == "vendor"
  assert set(contents["coordinate_systems"]) == {
    "image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries",
  }
  assert all(systems == ["global"] for systems in contents["coordinate_systems"].values())
  assert json.loads(json.dumps(contents)) == contents


def test_inventory_counts_cell_types():
  contents = inventory(cells())
  assert contents["table"]["n_cell_types"] == 3
  assert "cell_type" in contents["table"]["obs_columns"]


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
  del sdata.attrs["segmentation_source"]
  sdata.attrs["cell_type_source"] = "author"
  with pytest.raises(ValueError) as error:
    check_store(sdata, "The store is inconsistent:")
  assert str(error.value).splitlines() == [
    "The store is inconsistent:",
    *[f"  - {problem}" for problem in check(inventory(sdata))],
  ]
  assert len(str(error.value).splitlines()) == 3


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
def test_filter_table(key, value, spots, genes):
  table = filter_table(_counts(), {key: value}, "spot")
  assert list(table.obs_names) == spots
  assert list(table.var_names) == genes
  assert not table.is_view
  assert (table.X != _counts()[spots, genes].X).nnz == 0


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
  del sdata.attrs["transcript_assignment_source"]
  check_store(sdata, "The store is inconsistent:")
  del sdata.points["transcripts"]
  check_store(sdata, "The store is inconsistent:")
