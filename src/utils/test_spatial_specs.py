from pathlib import Path

import pytest
import yaml

API = Path(__file__).resolve().parents[1] / "api"

CATEGORIES = ["attrs", "images", "labels", "points", "shapes", "tables", "coordinate_systems"]
TABLE_SLOTS = ["layers", "obs", "obsm", "obsp", "var", "varm", "varp", "uns"]
PROCESSED_SPECS = ["file_normalized.yaml", "file_hvg.yaml", "file_pca.yaml", "file_knn.yaml"]

# the core schema for `spatialdata_zarr` only has `attrs` on a branch, so these tests
# run against a checkout of that branch next to this repo until the schema is released
CORE_CHECKOUT = "core-spatialdata-attrs"


def _read(name):
  with open(API / name) as f:
    return yaml.safe_load(f)


def _format(name):
  return _read(name)["info"]["format"]


def _by_name(items):
  return {item["name"]: item for item in items or []}


def _table(spec_format):
  return _by_name(spec_format["tables"])["table"]


def _assert_same(raw_item, dataset_item, where):
  assert dataset_item is not None, f"{where} is missing from the dataset spec"
  for key in ["type", "required"]:
    assert dataset_item.get(key) == raw_item.get(key), f"{where}.{key} differs"


def test_spatial_dataset_spec_extends_raw():
  raw = _format("file_spatial_raw.yaml")
  dataset = _format("file_spatial_dataset.yaml")

  for category in CATEGORIES:
    raw_items = _by_name(raw.get(category))
    dataset_items = _by_name(dataset.get(category))
    assert raw_items, f"raw spec has no {category}"
    for name, raw_item in raw_items.items():
      where = f"{category}.{name}"
      _assert_same(raw_item, dataset_items.get(name), where)
      raw_columns = _by_name(raw_item.get("columns"))
      dataset_columns = _by_name(dataset_items[name].get("columns"))
      for column, raw_column in raw_columns.items():
        _assert_same(raw_column, dataset_columns.get(column), f"{where}.columns.{column}")
      if category != "tables":
        continue
      for slot in TABLE_SLOTS:
        dataset_slot = _by_name(dataset_items[name].get(slot))
        for field, raw_field in _by_name(raw_item.get(slot)).items():
          _assert_same(raw_field, dataset_slot.get(field), f"{where}.{slot}.{field}")


def test_spatial_dataset_spec_adds_processed_slots():
  table = _table(_format("file_spatial_dataset.yaml"))

  expected = []
  for spec in PROCESSED_SPECS:
    spec_format = _format(spec)
    for slot in TABLE_SLOTS:
      expected += [(spec, slot, item) for item in spec_format.get(slot) or []]
  assert {(slot, item["name"]) for _, slot, item in expected} == {
    ("layers", "normalized"),
    ("obs", "size_factors"),
    ("var", "hvg"),
    ("var", "hvg_score"),
    ("obsm", "X_pca"),
    ("varm", "pca_loadings"),
    ("obsp", "knn_distances"),
    ("obsp", "knn_connectivities"),
    ("uns", "normalization_id"),
    ("uns", "pca_variance"),
    ("uns", "knn"),
  }

  for spec, slot, item in expected:
    field = _by_name(table.get(slot)).get(item["name"])
    assert field is not None, f"table.{slot}.{item['name']} (from {spec}) is missing"
    for key in ["type", "required", "description"]:
      assert field.get(key) == item.get(key), f"table.{slot}.{item['name']}.{key} differs from {spec}"


def test_spatial_specs_have_distinct_labels():
  raw_label = _read("file_spatial_raw.yaml")["label"]
  dataset_label = _read("file_spatial_dataset.yaml")["label"]
  assert raw_label != dataset_label

  spatial = {"file_spatial_raw.yaml", "file_spatial_dataset.yaml"}
  others = {path.name: _read(path.name)["label"] for path in API.glob("file_*.yaml") if path.name not in spatial}
  for label in [raw_label, dataset_label]:
    assert label not in others.values(), f"label {label!r} is also used by {others}"


def _core_schemas():
  here = Path(__file__).resolve()
  for parent in here.parents:
    schemas = parent / CORE_CHECKOUT / "schemas"
    if schemas.is_dir():
      return schemas
  pytest.skip(f"no {CORE_CHECKOUT} checkout found next to this repo")


@pytest.mark.parametrize("spec", ["file_spatial_raw.yaml", "file_spatial_dataset.yaml"])
def test_spatial_specs_match_core_schema(spec):
  jsonschema = pytest.importorskip("jsonschema")
  referencing = pytest.importorskip("referencing")
  schemas = _core_schemas()

  def _schema(name):
    with open(schemas / name) as f:
      return yaml.safe_load(f)

  registry = referencing.Registry().with_resources(
    (name, referencing.Resource.from_contents(_schema(name)))
    for name in ["schema_openproblems_definitions.yaml", "schema_viash.yaml"]
  )
  spatialdata = {"$ref": "schema_openproblems_definitions.yaml#/definitions/SpatialDataZarrFormat"}

  # the whole file against the file format schema, and the format on its own against
  # the spatialdata definition, which reports errors more precisely than its `oneOf`
  errors = []
  for schema, instance in [(_schema("api_file_format.yaml"), _read(spec)), (spatialdata, _format(spec))]:
    validator = jsonschema.Draft7Validator(schema, registry=registry)
    errors += [f"{list(error.absolute_path)}: {error.message[:200]}" for error in validator.iter_errors(instance)]
  assert not errors, "\n".join(errors)
