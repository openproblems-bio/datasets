"""The specs in `src/api` say about the dataset metadata exactly what `dataset_metadata` checks."""

import re
from pathlib import Path

import pandas as pd
import pytest
import yaml

import dataset_metadata
import spatial_ground_truth
from dataset_metadata import CONSTANT_COLUMNS, REQUIRED_COLUMNS, present_items

API = Path(__file__).resolve().parents[1] / "api"

# what every dataset has: the items whose sources are required
ALWAYS = ["counts"]
# a dataset with nothing that it can do without
EMPTY = {"values": {}}
EMPTY_SPATIAL = {**EMPTY, "images": [], "labels": [], "points": {}, "shapes": [], "table": {"n_spatial_domains": 0}}

# per spec: the name of the dataset store, how its description calls the store and the cell table, the items a dataset
# can have, and the entries of the store that are not dataset metadata
SPECS = {
  "file_scrnaseq_raw.yaml": ("uns", "`uns`", "`obs`", dataset_metadata.ITEMS, []),
  "file_multimodal_raw.yaml": ("uns", "the global `uns`", "the global `obs`", dataset_metadata.ITEMS, []),
  "file_multimodal_dataset.yaml": ("uns", "the global `uns`", "the global `obs`", dataset_metadata.ITEMS, []),
  "file_spatial_raw.yaml": (
    "attrs", "the `attrs` of the store", "the `obs` of the table", spatial_ground_truth.ITEMS,
    ["ground_truth_level", "micrometers_per_unit"],
  ),
  "file_spatial_dataset.yaml": (
    "attrs", "the `attrs` of the store", "the `obs` of the table", spatial_ground_truth.ITEMS,
    ["ground_truth_level", "micrometers_per_unit"],
  ),
}
# the specs that get the dataset metadata of `file_scrnaseq_raw.yaml` by merging it
MERGED = ["file_normalized.yaml", "file_hvg.yaml", "file_pca.yaml", "file_knn.yaml", "file_svd.yaml"]


def _read(name):
  with open(API / name) as f:
    return yaml.safe_load(f)


def _entry(entry):
  """An entry of a spec as `dataset_metadata` gives it: every key, and no line break at the end of the description."""
  return {"multiple": False, **entry, "description": entry["description"].strip()}


def _store(name):
  return [_entry(entry) for entry in _read(name)["info"]["format"][SPECS[name][0]]]


def _columns(name):
  spec_format = _read(name)["info"]["format"]
  if "tables" in spec_format:
    (table,) = [table for table in spec_format["tables"] if table["name"] == spatial_ground_truth.TABLE]
    return {column["name"]: column for column in table["obs"]}
  return {column["name"]: column for column in spec_format["obs"]}


def _assert_same(actual, expected, where):
  """Compare two lists of entries one by one, so a failure names the entry and shows what it should be."""
  for position, (one, other) in enumerate(zip(actual, expected)):
    expected_entry = yaml.safe_dump(other, sort_keys=False)
    assert one == other, f"{where}: entry {position} ('{one['name']}') should be\n{expected_entry}"
  assert [entry["name"] for entry in actual] == [entry["name"] for entry in expected], where


@pytest.mark.parametrize("name", SPECS)
def test_spec_has_the_dataset_metadata(name):
  _, _, _, items, others = SPECS[name]
  columns = {column: entry["required"] for column, entry in _columns(name).items()}
  store = _store(name)

  metadata = [entry for entry in store if entry["name"] not in others]
  _assert_same(metadata, dataset_metadata.spec_entries(columns, items, ALWAYS), name)
  # the other entries come after the dataset metadata
  assert [entry["name"] for entry in store[len(metadata):]] == others


@pytest.mark.parametrize(
  ("items", "empty"), [(dataset_metadata.ITEMS, EMPTY), (spatial_ground_truth.ITEMS, EMPTY_SPATIAL)]
)
def test_specs_require_the_sources_of_what_every_dataset_has(items, empty):
  assert present_items(empty, items) == ALWAYS


@pytest.mark.parametrize("name", SPECS)
def test_spec_has_the_columns_that_the_dataset_metadata_summarises(name):
  columns = _columns(name)
  for column in CONSTANT_COLUMNS:
    assert column in columns, f"{name} has no {column} column"
    assert columns[column]["type"] == "string", (name, column)
  for column in REQUIRED_COLUMNS:
    assert columns[column]["required"] is True, f"{name} does not require the {column} column"
  for column in ["donor_id", "sample_id", "batch", "cell_type", "cell_type_ontology_term_id"]:
    assert column in columns, f"{name} has no {column} column"


@pytest.mark.parametrize("name", SPECS)
def test_spec_describes_the_dataset_metadata(name):
  _, store, table, _, _ = SPECS[name]
  assert dataset_metadata.description(store, table) in _read(name)["description"], name


def test_spatial_loader_describes_the_sources():
  description = _read("comp_spatial_loader.yaml")["info"]["type_info"]["description"]
  assert dataset_metadata.vocabulary_description() in description
  for key in ["`<item>_source`", "`<item>_method`", "`<item>_source_description`", "`ground_truth_level`"]:
    assert key in description, key


@pytest.mark.parametrize("name", ["file_spatial_raw.yaml", "file_spatial_dataset.yaml"])
def test_spatial_spec_has_the_ground_truth_level(name):
  (entry,) = [entry for entry in _store(name) if entry["name"] == "ground_truth_level"]
  assert entry == {
    "type": "string", "name": "ground_truth_level", "description": spatial_ground_truth.level_description(),
    "required": True, "multiple": False,
  }
  for level in spatial_ground_truth.LEVELS:
    assert f"`{level}`" in entry["description"], level
  for kind in spatial_ground_truth.GROUND_TRUTH:
    assert kind in entry["description"], kind
  kinds = {item.ground_truth for item in spatial_ground_truth.ITEMS.values() if item.ground_truth}
  assert kinds == set(spatial_ground_truth.GROUND_TRUTH)


@pytest.mark.parametrize("name", MERGED)
def test_processed_specs_get_the_dataset_metadata_of_the_raw_spec(name):
  # viash adds the entries of the merged file, so a spec that lists one itself would have it twice
  spec, merged = _read(name), set()
  while "__merge__" in spec:
    merged.add(spec["__merge__"])
    spec = _read(spec["__merge__"])
  assert "file_scrnaseq_raw.yaml" in merged, name
  own = {entry["name"] for entry in _read(name)["info"]["format"].get("uns") or []}
  assert not own & {entry["name"] for entry in _store("file_scrnaseq_raw.yaml")}, name


def _arguments(name):
  group = _read(name)
  return [
    {"multiple": False, "choices": [], **argument, "description": argument["description"].strip()}
    for argument in group["arguments"]
  ]


def test_loader_arguments_are_the_fields():
  expected = dataset_metadata.field_arguments()
  _assert_same(_arguments("arguments_dataset_metadata.yaml"), expected, "arguments_dataset_metadata.yaml")
  # a loader derives the rest of the dataset store
  # only the list of sentences has its own separator, which viash would otherwise split each sentence on
  separators = {argument["name"]: argument["multiple_sep"] for argument in expected if "multiple_sep" in argument}
  assert separators == {"--annotation_columns_source_description": dataset_metadata.DESCRIPTION_SEPARATOR}
  # the Nextflow runner of viash splits on it as a regular expression, so it has to be literal
  assert re.escape(dataset_metadata.DESCRIPTION_SEPARATOR) == dataset_metadata.DESCRIPTION_SEPARATOR != ";"
  derived = [key for key, field in dataset_metadata.FIELDS.items() if not field.argument]
  assert derived == ["dataset_schema_version"]
  assert not {f"--{key}" for key in derived} & {argument["name"] for argument in expected}


def test_loader_arguments_are_the_sources():
  expected = dataset_metadata.source_arguments(dataset_metadata.ITEMS, ALWAYS)
  _assert_same(_arguments("arguments_dataset_sources.yaml"), expected, "arguments_dataset_sources.yaml")
  assert [argument["name"] for argument in expected if argument["required"]] == [
    "--counts_source", "--counts_source_description",
  ]
  choices = {argument["name"]: argument["choices"] for argument in expected}
  assert choices["--cell_type_source"] == list(dataset_metadata.SOURCES)
  assert choices["--cell_type_method"] == list(dataset_metadata.METHODS)
  assert choices["--cell_type_source_description"] == []


def test_spatial_loader_arguments_are_the_spatial_sources():
  spatial = {name: item for name, item in spatial_ground_truth.ITEMS.items() if name not in dataset_metadata.ITEMS}
  expected = dataset_metadata.source_arguments(spatial, always=())
  _assert_same(_arguments("arguments_spatial_sources.yaml"), expected, "arguments_spatial_sources.yaml")
  # with the sources of the items that every dataset can have, every item of a spatial dataset has its arguments
  names = {argument["name"] for argument in [*expected, *_arguments("arguments_dataset_sources.yaml")]}
  assert names == {
    f"--{key}"
    for name, item in spatial_ground_truth.ITEMS.items()
    for key in dataset_metadata.provenance_keys(name, item)
  }


def test_loader_arguments_fill_the_dataset_store():
  # every argument is one that `dataset_store` reads
  arguments = [*_arguments("arguments_dataset_metadata.yaml"), *_arguments("arguments_dataset_sources.yaml")]
  names = [argument["name"].removeprefix("--") for argument in arguments]
  assert len(set(names)) == len(names)
  par = {
    name: (["cell_type_lineage"] if name == "annotation_columns" else ["author"] if argument["multiple"] else "author")
    for name, argument in zip(names, arguments)
  }
  obs = pd.DataFrame({column: ["a", "a"] for column in CONSTANT_COLUMNS})

  store = dataset_metadata.dataset_store(par, obs)
  lists = {f"annotation_columns_{suffix}" for suffix in ["source", "method", "source_description"]}
  assert set(names) - lists <= set(store), set(names) - lists - set(store)
  for suffix in ["source", "method", "source_description"]:
    assert store[f"cell_type_lineage_{suffix}"] == "author"
