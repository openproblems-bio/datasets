import copy

import pytest

from spatial_ground_truth import SOURCES, check, count_annotations, flags


def _imaging():
  return {
    "attrs": {
      "dataset_id": "x",
      "cell_type_source": "author",
      "segmentation_source": "vendor",
      "transcript_assignment_source": "vendor",
    },
    "images": ["image"],
    "labels": ["cell_labels", "nucleus_labels"],
    "points": {"transcripts": ["x", "y", "feature_name", "cell_id"]},
    "shapes": ["cell_boundaries"],
    "table": {
      "obs_columns": ["instance_id", "region", "cell_type", "cell_type_ontology_term_id"],
      "regions": ["cell_labels"],
      "n_cell_types": 3,
      "n_cell_type_ontology_terms": 3,
      "n_spatial_domains": 0,
      "n_obs": 400,
    },
    "coordinate_systems": {
      name: ["global"] for name in ["image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries"]
    },
  }


def _spots():
  return {
    "attrs": {"dataset_id": "x", "spatial_domain_source": "author"},
    "images": ["he_image"],
    "labels": [],
    "points": {},
    "shapes": ["spots"],
    "table": {
      "obs_columns": ["instance_id", "region", "spatial_domain"],
      "regions": ["spots"],
      "n_cell_types": 0,
      "n_cell_type_ontology_terms": 0,
      "n_spatial_domains": 4,
      "n_obs": 400,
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
      "n_cell_type_ontology_terms": 3,
      "n_spatial_domains": 0,
      "n_obs": 500,
    },
    "coordinate_systems": {"cell_circles": ["global"]},
  }


def _unannotated():
  return _with(_spots(), attrs={"dataset_id": "x"}, **{"table.n_spatial_domains": 0})


def _vendor_only():
  attrs = {"dataset_id": "x", "segmentation_source": "vendor", "transcript_assignment_source": "vendor"}
  return _with(_imaging(), attrs=attrs, **{"table.n_cell_types": 0})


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
  (["nan", "NaN", "NAN", " nan "], 0),
  (["", " ", "\t\n", " unknown "], 0),
  (["nan", "", "neuron", "unassigned", "Nanog+ cell"], 3),
  ([0, 1, 1], 2),
  ([], 0),
])
def test_count_annotations_skips_values_that_are_not_labels(values, expected):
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
  # without a real term (the column can be missing, or only hold missing, empty or unknown terms)
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 0}))["has_cell_type_ontology"] is False
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 1}))["has_cell_type_ontology"] is True
  assert flags(_with(_cells(), **{"table.n_cell_types": 0}))["has_cell_type_ontology"] is False


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["cell_labels"], [], True),
  ([], ["cell_boundaries"], True),
  (["nucleus_labels"], ["nucleus_boundaries", "cell_circles"], False),
])
def test_has_cell_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes, **{"attrs.segmentation_source": "author"})
  assert flags(inventory)["has_cell_segmentation"] is expected


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["nucleus_labels"], [], True),
  ([], ["nucleus_boundaries"], True),
  (["cell_labels"], ["cell_boundaries"], False),
])
def test_has_nucleus_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes, **{"attrs.segmentation_source": "author"})
  assert flags(inventory)["has_nucleus_segmentation"] is expected


def test_has_transcripts():
  assert flags(_imaging())["has_transcripts"] is True
  assert flags(_spots())["has_transcripts"] is False


def test_has_transcript_assignment():
  inventory = _with(_imaging(), **{"attrs.transcript_assignment_source": "author"})
  assert flags(inventory)["has_transcript_assignment"] is True
  unassigned = _with(inventory, points={"transcripts": ["x", "y", "feature_name"]})
  assert flags(unassigned)["has_transcript_assignment"] is False
  assert flags(_spots())["has_transcript_assignment"] is False


@pytest.mark.parametrize(("n_spatial_domains", "expected"), [(0, False), (5, True)])
def test_has_spatial_domains(n_spatial_domains, expected):
  inventory = _with(_spots(), **{"table.n_spatial_domains": n_spatial_domains})
  assert flags(inventory)["has_spatial_domains"] is expected


@pytest.mark.parametrize("source", ["vendor", "derived", None])
def test_flags_need_author_as_source(source):
  inventory = _with(_imaging(), attrs={}, **{"table.n_spatial_domains": 4})
  for key in SOURCES:
    inventory["attrs"][key] = "author"
  result = flags(inventory)
  for key, names in {
    "cell_type_source": {"has_cell_types", "has_cell_type_ontology"},
    "segmentation_source": {"has_cell_segmentation", "has_nucleus_segmentation"},
    "transcript_assignment_source": {"has_transcript_assignment"},
    "spatial_domain_source": {"has_spatial_domains"},
  }.items():
    changed = flags(_with(inventory, **{f"attrs.{key}": source}))
    assert {name for name in result if changed[name] != result[name]} == names, key
    for name in names:
      assert (result[name], changed[name]) == (True, False), name


def test_flags_of_the_content_do_not_depend_on_a_source():
  result = flags(_vendor_only())
  assert result["has_transcripts"] is True
  assert result["has_morphology_image"] is True
  assert result["observation_unit"] == "cell"
  assert flags(_unannotated())["has_he_image"] is True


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
  (0, [], 0, None),
  (3, [], 0, "moderate"),
  (0, ["nucleus_labels"], 0, "moderate"),
  (0, [], 4, "moderate"),
  (3, ["cell_labels"], 0, "rich"),
  (3, ["cell_labels", "nucleus_labels"], 4, "rich"),
])
def test_ground_truth_level(n_cell_types, labels, n_spatial_domains, expected):
  inventory = _with(
    _spots(),
    attrs=dict.fromkeys(SOURCES, "author"),
    labels=labels,
    **{"table.n_cell_types": n_cell_types, "table.n_spatial_domains": n_spatial_domains},
  )
  assert flags(inventory)["ground_truth_level"] == expected


def test_ground_truth_level_counts_segmentation_once():
  inventory = _with(
    _unannotated(),
    attrs={"segmentation_source": "author"},
    labels=["cell_labels", "nucleus_labels"],
    shapes=["spots", "cell_boundaries"],
  )
  assert flags(inventory)["ground_truth_level"] == "moderate"


def test_ground_truth_level_skips_vendor_items():
  assert flags(_imaging())["ground_truth_level"] == "moderate"
  assert flags(_with(_imaging(), **{"attrs.segmentation_source": "author"}))["ground_truth_level"] == "rich"
  assert flags(_vendor_only())["ground_truth_level"] is None


def test_ground_truth_level_does_not_count_transcript_assignment():
  inventory = _with(_vendor_only(), **{"attrs.transcript_assignment_source": "author"})
  assert flags(inventory)["ground_truth_level"] is None
  _one_message(inventory, "no ground truth")


@pytest.mark.parametrize("inventory", [
  _imaging(),
  _spots(),
  _cells(),
  _with(_vendor_only(), **{"attrs.segmentation_source": "author"}),
], ids=["imaging", "spots", "cells", "author segmentation"])
def test_check_consistent(inventory):
  assert check(inventory) == []


def _one_message(inventory, *names):
  messages = check(inventory)
  assert len(messages) == 1, messages
  for name in names:
    assert name in messages[0]
  return messages[0]


def test_check_no_annotations():
  assert check(_unannotated()) == [
    "the dataset has no ground truth, at least one of these must be provided or verified by people (source 'author'): "
    "cell types (there are none), a cell or nucleus segmentation (there is none), spatial domains (there are none)"
  ]


def test_check_vendor_only():
  assert check(_vendor_only()) == [
    "the dataset has no ground truth, at least one of these must be provided or verified by people (source 'author'): "
    "cell types (there are none), a cell or nucleus segmentation (segmentation_source is 'vendor'), "
    "spatial domains (there are none)"
  ]


@pytest.mark.parametrize("inventory", [_unannotated(), _vendor_only()], ids=["no annotations", "vendor only"])
def test_check_without_requiring_ground_truth(inventory):
  assert check(inventory, require_ground_truth=False) == []
  # the other checks still run
  assert check(_with(inventory, **{"table.regions": ["cell_circles"]}), require_ground_truth=False) != []


@pytest.mark.parametrize(("key", "value", "expected"), [
  ("cell_type_source", "vendor", "author"),
  ("cell_type_source", "derived", "author"),
  ("segmentation_source", "derived", "author or vendor"),
  ("segmentation_source", "openproblems", "author or vendor"),
  ("transcript_assignment_source", "derived", "author or vendor"),
  ("spatial_domain_source", "vendor", "author"),
  ("spatial_domain_source", "derived", "author"),
])
def test_check_provenance_values(key, value, expected):
  # author cell types or spatial domains next to the changed source, so that there is ground truth
  inventory = _with(_imaging(), **{"attrs.spatial_domain_source": "author", "table.n_spatial_domains": 4})
  message = _one_message(_with(inventory, **{f"attrs.{key}": value}))
  assert message == f"attrs['{key}'] is '{value}', expected {expected}"


def test_check_cell_type_source():
  # spatial domains as ground truth next to the cell types
  cells = _with(_cells(), **{"attrs.spatial_domain_source": "author", "table.n_spatial_domains": 4})
  message = _one_message(_with(cells, **{"table.n_cell_types": 0}))
  assert message == "attrs['cell_type_source'] is set, but the dataset has no cell_type annotations in the table"
  message = _one_message(_with(cells, **{"attrs.cell_type_source": None}))
  assert message == "attrs['cell_type_source'] is missing, but the dataset has cell_type annotations in the table"


def test_check_annotations_without_a_source_are_not_ground_truth():
  messages = check(_with(_cells(), attrs={"dataset_id": "x"}))
  assert len(messages) == 2, messages
  assert "attrs['cell_type_source'] is missing" in messages[0]
  assert "cell types (cell_type_source is missing)" in messages[1]


def test_check_segmentation_source():
  _one_message(_with(_cells(), shapes=["cell_circles", "nucleus_boundaries"], **{
    "coordinate_systems.nucleus_boundaries": ["global"],
  }), "segmentation_source")
  attrs = {"dataset_id": "x", "cell_type_source": "author", "transcript_assignment_source": "vendor"}
  _one_message(_with(_imaging(), attrs=attrs), "segmentation_source")
  _one_message(_with(_spots(), **{"attrs.segmentation_source": "vendor"}), "segmentation_source")


def test_check_transcript_assignment_source():
  _one_message(_with(_imaging(), points={"transcripts": ["x", "y", "feature_name"]}), "transcript_assignment_source")
  attrs = {"dataset_id": "x", "cell_type_source": "author", "segmentation_source": "vendor"}
  _one_message(_with(_imaging(), attrs=attrs), "transcript_assignment_source")


def test_check_spatial_domain_source():
  _one_message(_with(_cells(), **{"table.n_spatial_domains": 3}), "spatial_domain_source")
  _one_message(_with(_cells(), **{"attrs.spatial_domain_source": "author"}), "spatial_domain_source")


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
