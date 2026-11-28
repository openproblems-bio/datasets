import copy

import pytest

from spatial_ground_truth import check, count_annotations, flags


def _imaging():
  return {
    "attrs": {"dataset_id": "x", "segmentation_source": "vendor", "transcript_assignment_source": "vendor"},
    "images": ["image"],
    "labels": ["cell_labels", "nucleus_labels"],
    "points": {"transcripts": ["x", "y", "feature_name", "cell_id"]},
    "shapes": ["cell_boundaries"],
    "table": {
      "obs_columns": ["instance_id", "region", "organism_ontology_term_id"],
      "regions": ["cell_labels"],
      "n_cell_types": 0,
      "n_spatial_domains": 0,
      "n_obs": 400,
      "n_vars": 300,
    },
    "coordinate_systems": {
      name: ["global"] for name in ["image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries"]
    },
  }


def _spots():
  return {
    "attrs": {"dataset_id": "x"},
    "images": ["he_image"],
    "labels": [],
    "points": {},
    "shapes": ["spots"],
    "table": {
      "obs_columns": ["instance_id", "region"],
      "regions": ["spots"],
      "n_cell_types": 0,
      "n_spatial_domains": 0,
      "n_obs": 400,
      "n_vars": 300,
    },
    "coordinate_systems": {"he_image": ["global"], "spots": ["global"]},
  }


def _cells():
  return {
    "attrs": {"dataset_id": "x", "cell_type_source": "author"},
    "images": [],
    "labels": [],
    "points": {},
    "shapes": ["cell_circles"],
    "table": {
      "obs_columns": ["instance_id", "region", "cell_type", "cell_type_ontology_term_id"],
      "regions": ["cell_circles"],
      "n_cell_types": 3,
      "n_spatial_domains": 0,
      "n_obs": 500,
      "n_vars": 300,
    },
    "coordinate_systems": {"cell_circles": ["global"]},
  }


def _with(inventory, **changes):
  """A copy of `inventory` with `changes` applied; keys with dots reach into nested dicts."""
  inventory = copy.deepcopy(inventory)
  for key, value in changes.items():
    *parents, last = key.split(".")
    target = inventory
    for parent in parents:
      target = target[parent]
    target[last] = value
  return inventory


def test_flags_returns_exactly_the_documented_keys():
  assert set(flags(_imaging())) == {
    "has_cell_types",
    "has_cell_type_ontology",
    "has_cell_segmentation",
    "has_nucleus_segmentation",
    "has_transcripts",
    "has_transcript_assignment",
    "has_spatial_domains",
    "has_he_image",
    "has_morphology_image",
    "observation_unit",
    "ground_truth_level",
  }


@pytest.mark.parametrize(("values", "expected"), [
  (["a", "b", "a", None], 2),
  (["neuron", "Neuron"], 2),
  (["unknown", "Unknown", "UNKNOWN", None], 0),
  ([None, float("nan")], 0),
  ([], 0),
])
def test_count_annotations_skips_null_and_unknown(values, expected):
  assert count_annotations(values) == expected


@pytest.mark.parametrize(("n_cell_types", "expected"), [(0, False), (1, True), (12, True)])
def test_has_cell_types(n_cell_types, expected):
  assert flags(_with(_cells(), **{"table.n_cell_types": n_cell_types}))["has_cell_types"] is expected


def test_has_cell_types_is_false_when_only_unknown():
  inventory = _with(_cells(), **{"table.n_cell_types": count_annotations(["unknown", None, "Unknown"])})
  assert "cell_type" in inventory["table"]["obs_columns"]
  assert flags(inventory)["has_cell_types"] is False


def test_has_cell_type_ontology():
  assert flags(_cells())["has_cell_type_ontology"] is True
  assert flags(_with(_cells(), **{"table.obs_columns": ["cell_type"]}))["has_cell_type_ontology"] is False


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["cell_labels"], [], True),
  ([], ["cell_boundaries"], True),
  (["nucleus_labels"], ["nucleus_boundaries", "cell_circles"], False),
])
def test_has_cell_segmentation(labels, shapes, expected):
  assert flags(_with(_imaging(), labels=labels, shapes=shapes))["has_cell_segmentation"] is expected


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["nucleus_labels"], [], True),
  ([], ["nucleus_boundaries"], True),
  (["cell_labels"], ["cell_boundaries"], False),
])
def test_has_nucleus_segmentation(labels, shapes, expected):
  assert flags(_with(_imaging(), labels=labels, shapes=shapes))["has_nucleus_segmentation"] is expected


def test_has_transcripts():
  assert flags(_imaging())["has_transcripts"] is True
  assert flags(_spots())["has_transcripts"] is False


def test_has_transcript_assignment():
  assert flags(_imaging())["has_transcript_assignment"] is True
  unassigned = _with(_imaging(), points={"transcripts": ["x", "y", "feature_name"]})
  assert flags(unassigned)["has_transcript_assignment"] is False
  assert flags(_spots())["has_transcript_assignment"] is False


@pytest.mark.parametrize(("n_spatial_domains", "expected"), [(0, False), (5, True)])
def test_has_spatial_domains(n_spatial_domains, expected):
  inventory = _with(_spots(), **{"table.n_spatial_domains": n_spatial_domains})
  assert flags(inventory)["has_spatial_domains"] is expected


def test_has_he_image():
  assert flags(_spots())["has_he_image"] is True
  assert flags(_imaging())["has_he_image"] is False


def test_has_morphology_image():
  assert flags(_imaging())["has_morphology_image"] is True
  assert flags(_spots())["has_morphology_image"] is False


@pytest.mark.parametrize(("regions", "expected"), [
  (["cell_labels"], "cell"),
  (["cell_boundaries"], "cell"),
  (["cell_circles"], "cell"),
  (["spots"], "spot"),
  (["nucleus_labels"], None),
  (["cell_labels", "spots"], None),
  ([], None),
])
def test_observation_unit(regions, expected):
  assert flags(_with(_imaging(), **{"table.regions": regions}))["observation_unit"] == expected


@pytest.mark.parametrize(("n_cell_types", "labels", "n_spatial_domains", "expected"), [
  (0, [], 0, "minimal"),
  (3, [], 0, "moderate"),
  (0, ["nucleus_labels"], 0, "moderate"),
  (0, [], 4, "moderate"),
  (3, ["cell_labels"], 0, "rich"),
  (3, ["cell_labels", "nucleus_labels"], 4, "rich"),
])
def test_ground_truth_level(n_cell_types, labels, n_spatial_domains, expected):
  inventory = _with(
    _spots(),
    labels=labels,
    **{"table.n_cell_types": n_cell_types, "table.n_spatial_domains": n_spatial_domains},
  )
  assert flags(inventory)["ground_truth_level"] == expected


def test_ground_truth_level_counts_segmentation_once():
  inventory = _with(_spots(), labels=["cell_labels", "nucleus_labels"], shapes=["spots", "cell_boundaries"])
  assert flags(inventory)["ground_truth_level"] == "moderate"


@pytest.mark.parametrize("inventory", [_imaging(), _spots(), _cells()], ids=["imaging", "spots", "cells"])
def test_check_consistent(inventory):
  assert check(inventory) == []


def _one_message(inventory, *names):
  messages = check(inventory)
  assert len(messages) == 1, messages
  for name in names:
    assert name in messages[0]
  return messages[0]


def test_check_provenance_values():
  inventory = _with(_imaging(), **{"attrs.segmentation_source": "openproblems"})
  _one_message(inventory, "segmentation_source", "openproblems")


def test_check_cell_type_source():
  message = _one_message(_with(_cells(), **{"table.n_cell_types": 0}), "cell_type_source")
  assert message == "attrs['cell_type_source'] is set, but the dataset has no cell_type annotations in the table"
  message = _one_message(_with(_cells(), attrs={"dataset_id": "x"}), "cell_type_source")
  assert message == "attrs['cell_type_source'] is missing, but the dataset has cell_type annotations in the table"


def test_check_segmentation_source():
  _one_message(_with(_cells(), shapes=["cell_circles", "nucleus_boundaries"], **{
    "coordinate_systems.nucleus_boundaries": ["global"],
  }), "segmentation_source")
  attrs = {"dataset_id": "x", "transcript_assignment_source": "vendor"}
  _one_message(_with(_imaging(), attrs=attrs), "segmentation_source")
  _one_message(_with(_spots(), **{"attrs.segmentation_source": "vendor"}), "segmentation_source")


def test_check_transcript_assignment_source():
  _one_message(_with(_imaging(), points={"transcripts": ["x", "y", "feature_name"]}), "transcript_assignment_source")
  attrs = {"dataset_id": "x", "segmentation_source": "vendor"}
  _one_message(_with(_imaging(), attrs=attrs), "transcript_assignment_source")


def test_check_spatial_domain_source():
  _one_message(_with(_spots(), **{"table.n_spatial_domains": 3}), "spatial_domain_source")
  _one_message(_with(_spots(), **{"attrs.spatial_domain_source": "author"}), "spatial_domain_source")


def test_check_table_annotates_one_region():
  messages = check(_with(_imaging(), **{"table.regions": ["cell_labels", "cell_boundaries"]}))
  assert any("cell_labels" in message and "cell_boundaries" in message for message in messages)


def test_check_region_exists():
  messages = check(_with(_cells(), **{"table.regions": ["cell_boundaries"]}))
  assert any("cell_boundaries" in message and "does not exist" in message for message in messages)


def test_check_observation_unit():
  inventory = _with(_imaging(), **{"table.regions": ["nucleus_labels"]})
  _one_message(inventory, "nucleus_labels", "observation_unit")


def test_check_coordinate_systems():
  _one_message(_with(_imaging(), **{"coordinate_systems.transcripts": ["global", "aligned"]}), "transcripts", "aligned")
  _one_message(_with(_imaging(), **{"coordinate_systems.image": ["pixels"]}), "image", "global")
  missing = _with(_imaging())
  del missing["coordinate_systems"]["cell_boundaries"]
  _one_message(missing, "cell_boundaries", "global")


def test_check_empty_table():
  message = _one_message(_with(_spots(), **{"table.n_obs": 0}), "table")
  assert message == "the table has no observations"
  message = _one_message(_with(_spots(), **{"table.n_vars": 0}), "table")
  assert message == "the table has no genes"
