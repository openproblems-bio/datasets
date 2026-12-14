import copy

import pytest

import dataset_metadata
from dataset_metadata import GROUND_TRUTH_METHODS, METHODS, SCHEMA_VERSION, provenance_keys
from spatial_ground_truth import (
  GROUND_TRUTH,
  ITEMS,
  LEVELS,
  check,
  flags,
  ground_truth_level,
  present_items,
)

DESCRIPTION = "Made by someone."
VENDOR_ITEMS = ["image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "counts"]
ANNOTATIONS = [name for name, item in ITEMS.items() if item.annotation]
CELL_TYPES = ["neuron", "astrocyte", "microglial cell"]
CELL_TYPE_TERMS = ["CL:0000540", "CL:0000127", "CL:0000129"]
CONSTANTS = {
  "organism": ["Mus musculus"],
  "organism_ontology_term_id": ["NCBITaxon:10090"],
  "assay_ontology_term_id": ["EFO:0022615"],
  "tissue_ontology_term_id": ["UBERON:0000955"],
}


def _sources(**sources):
  """The keys that say where each item comes from: a source, or a source and a method, by item."""
  store = {}
  for name, source in sources.items():
    source, method = source if isinstance(source, tuple) else (source, None)
    store |= {f"{name}_source": source, f"{name}_source_description": DESCRIPTION}
    if method is not None:
      store[f"{name}_method"] = method
  return store


def _inventory(sources, level, images=(), labels=(), points=None, shapes=(), regions=(), cell_types=0, domains=0):
  """The inventory of a mouse dataset with the given items and sources, which has no problems when `level` is right."""
  values = {**CONSTANTS}
  if cell_types:
    values |= {"cell_type": CELL_TYPES[:cell_types], "cell_type_ontology_term_id": CELL_TYPE_TERMS[:cell_types]}
  obs_columns = [*values, "instance_id", "region", *(["spatial_domain"] if domains else [])]
  points = points or {}
  return {
    "slot": "attrs",
    "store": {
      "dataset_id": "x",
      "dataset_name": "X",
      "dataset_summary": "A dataset.",
      "dataset_description": "A dataset for tests.",
      "dataset_url": "https://example.org/x",
      "dataset_license": "CC-BY-4.0",
      "dataset_license_url": "https://example.org/x/licence",
      "dataset_data_access": "not_applicable",
      "dataset_genome_reference": "not_reported",
      "dataset_gene_annotation": "not_reported",
      "dataset_cell_filtering": "unfiltered",
      "dataset_schema_version": SCHEMA_VERSION,
      **{f"dataset_{column}": value for column, (value,) in CONSTANTS.items()},
      **_sources(**sources),
      "ground_truth_level": level,
    },
    "obs_columns": obs_columns,
    "values": values,
    "images": list(images),
    "labels": list(labels),
    "points": points,
    "shapes": list(shapes),
    "table": {
      "obs_columns": obs_columns,
      "regions": list(regions),
      "n_cell_types": cell_types,
      "n_cell_type_ontology_terms": cell_types,
      "n_spatial_domains": domains,
      "n_obs": 400,
    },
    "coordinate_systems": {name: ["global"] for name in [*images, *labels, *points, *shapes]},
  }


def _imaging():
  algorithmic = ("vendor", "algorithmic")
  return _inventory(
    {
      "image": "vendor", "transcripts": "vendor", "nucleus_segmentation": algorithmic, "cell_segmentation": algorithmic,
      "transcript_assignment": algorithmic, "counts": "vendor", "cell_type": ("author", "manual"),
    },
    "moderate",
    images=["image"], labels=["cell_labels", "nucleus_labels"],
    points={"transcripts": ["x", "y", "feature_name", "cell_id"]}, shapes=["cell_boundaries"], regions=["cell_labels"],
    cell_types=3,
  )


def _spots():
  return _inventory(
    {"he_image": "author", "positions": "vendor", "counts": "vendor", "spatial_domain": ("author", "manual")},
    "moderate",
    images=["he_image"], shapes=["spots"], regions=["spots"], domains=4,
  )


def _cells():
  return _inventory(
    {"positions": "author", "counts": "author", "cell_type": ("author", "both")},
    "moderate",
    shapes=["cell_circles"], regions=["cell_circles"], cell_types=3,
  )


def _vendor_only():
  return _without(_with(_imaging(), **{"store.ground_truth_level": "none"}), "cell_type", cell_types=0)


def _unannotated():
  return _without(_with(_spots(), **{"store.ground_truth_level": "none"}), "spatial_domain", domains=0)


def _without(inventory, *items, cell_types=None, domains=None):
  """A copy of `inventory` without the keys of `items`, and with other numbers of cell types or domains."""
  keys = {key for name in items for key in provenance_keys(name, ITEMS[name])}
  inventory = _with(inventory, store={key: value for key, value in inventory["store"].items() if key not in keys})
  return _annotated(inventory, cell_types, domains)


def _annotated(inventory, cell_types=None, domains=None):
  """A copy of `inventory` with `cell_types` distinct cell types and ontology terms, and `domains` spatial domains."""
  inventory = copy.deepcopy(inventory)
  if cell_types is not None:
    inventory["values"] |= {
      "cell_type": CELL_TYPES[:cell_types], "cell_type_ontology_term_id": CELL_TYPE_TERMS[:cell_types],
    }
    inventory["table"] |= {"n_cell_types": cell_types, "n_cell_type_ontology_terms": cell_types}
  if domains is not None:
    inventory["table"]["n_spatial_domains"] = domains
  return inventory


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


def _leveled(inventory):
  """`inventory` with the `ground_truth_level` that its content gives, so that only the other rules apply."""
  return _with(inventory, **{"store.ground_truth_level": ground_truth_level(inventory)})


def _one_message(inventory, *names):
  messages = check(inventory)
  assert len(messages) == 1, messages
  for name in names:
    assert name in messages[0]
  return messages[0]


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
    "ground_truth",
    "observation_unit",
    "ground_truth_level",
  }


@pytest.mark.parametrize(("cell_types", "expected"), [(0, False), (1, True), (3, True)])
def test_has_cell_types(cell_types, expected):
  assert flags(_annotated(_cells(), cell_types=cell_types))["has_cell_types"] is expected


def test_has_cell_types_is_false_when_only_unknown():
  inventory = _with(
    _cells(), **{"values.cell_type": ["unknown", None, "Unknown"], "values.cell_type_ontology_term_id": [None]}
  )
  assert "cell_type" in inventory["obs_columns"]
  assert flags(inventory)["has_cell_types"] is False


def test_has_cell_type_ontology():
  assert flags(_cells())["has_cell_type_ontology"] is True
  # without a real term (the column can be missing, or only hold missing, empty or unknown terms)
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 0}))["has_cell_type_ontology"] is False
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 1}))["has_cell_type_ontology"] is True
  assert flags(_annotated(_cells(), cell_types=0))["has_cell_type_ontology"] is False
  # whichever method made the cell types
  assert flags(_with(_cells(), **{"store.cell_type_method": "algorithmic"}))["has_cell_type_ontology"] is True


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["cell_labels"], [], True),
  ([], ["cell_boundaries"], True),
  (["nucleus_labels"], ["nucleus_boundaries", "cell_circles"], False),
])
def test_has_cell_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes)
  assert flags(inventory)["has_cell_segmentation"] is expected


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["nucleus_labels"], [], True),
  ([], ["nucleus_boundaries"], True),
  (["cell_labels"], ["cell_boundaries"], False),
])
def test_has_nucleus_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes)
  assert flags(inventory)["has_nucleus_segmentation"] is expected


def test_has_transcripts():
  assert flags(_imaging())["has_transcripts"] is True
  assert flags(_spots())["has_transcripts"] is False


def test_has_transcript_assignment():
  inventory = _imaging()
  assert flags(inventory)["has_transcript_assignment"] is True
  unassigned = _with(inventory, points={"transcripts": ["x", "y", "feature_name"]})
  assert flags(unassigned)["has_transcript_assignment"] is False
  assert flags(_spots())["has_transcript_assignment"] is False


@pytest.mark.parametrize(("domains", "expected"), [(0, False), (5, True)])
def test_has_spatial_domains(domains, expected):
  assert flags(_annotated(_spots(), domains=domains))["has_spatial_domains"] is expected


def _everything(method):
  """A dataset with every item, each annotation with `method`."""
  sources = {name: ("author", method) if item.annotation else "author" for name, item in ITEMS.items()}
  inventory = _inventory(
    sources, "rich", images=["image", "he_image"], labels=["cell_labels", "nucleus_labels"],
    points={"transcripts": ["x", "y", "cell_id"]}, shapes=["cell_boundaries", "cell_circles"], regions=["cell_labels"],
    cell_types=3, domains=4,
  )
  return _with(inventory, values={**inventory["values"], "batch": ["a", "b"]})


# the flag that says that a dataset has an annotation, by item
ANNOTATION_FLAGS = {
  "nucleus_segmentation": "has_nucleus_segmentation",
  "cell_segmentation": "has_cell_segmentation",
  "transcript_assignment": "has_transcript_assignment",
  "cell_type": "has_cell_types",
  "spatial_domain": "has_spatial_domains",
}


def test_every_annotation_has_a_flag():
  assert list(ANNOTATION_FLAGS) == ANNOTATIONS


@pytest.mark.parametrize("method", GROUND_TRUTH_METHODS)
def test_ground_truth_lists_the_annotations_people_made_or_verified(method):
  inventory = _everything(method)
  assert check(inventory) == []
  assert flags(inventory)["ground_truth"] == ANNOTATIONS


@pytest.mark.parametrize("method", GROUND_TRUTH_METHODS)
@pytest.mark.parametrize("other", [*(set(METHODS) - set(GROUND_TRUTH_METHODS)), "Manual", None])
def test_ground_truth_needs_a_ground_truth_method(method, other):
  inventory = _everything(method)
  result = flags(inventory)
  for name in ITEMS:
    changed = flags(_with(inventory, **{f"store.{name}_method": other}))
    # a method changes only the ground truth (and its level), never whether the dataset has an item
    assert {flag: value for flag, value in changed.items() if flag.startswith("has_")} == {
      flag: value for flag, value in result.items() if flag.startswith("has_")
    }, name
    expected = [annotation for annotation in ANNOTATIONS if annotation != name]
    assert changed["ground_truth"] == expected, name


@pytest.mark.parametrize("name", ANNOTATIONS)
def test_has_flags_mean_presence_whatever_the_method(name):
  for method in [*METHODS, None]:
    assert flags(_with(_everything("manual"), **{f"store.{name}_method": method}))[ANNOTATION_FLAGS[name]] is True


def test_ground_truth_only_lists_annotations_the_dataset_has():
  assert flags(_imaging())["ground_truth"] == ["cell_type"]
  assert flags(_spots())["ground_truth"] == ["spatial_domain"]
  assert flags(_vendor_only())["ground_truth"] == []
  assert flags(_unannotated())["ground_truth"] == []
  assert flags(_annotated(_cells(), cell_types=0))["ground_truth"] == []
  segmented = _with(
    _imaging(), **{"store.cell_segmentation_method": "manual", "store.nucleus_segmentation_method": "both"}
  )
  assert flags(segmented)["ground_truth"] == ["nucleus_segmentation", "cell_segmentation", "cell_type"]


@pytest.mark.parametrize("source", ["author", "vendor", "third_party", "loader", None])
def test_flags_do_not_depend_on_who_made_an_annotation(source):
  inventory = _everything("manual")
  changed = _with(inventory, **{f"store.{name}_source": source for name in ITEMS})
  assert flags(changed) == flags(inventory)


def test_flags_of_the_content_do_not_depend_on_a_method():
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


def test_levels():
  assert list(LEVELS) == ["rich", "moderate", "none"]
  assert list(GROUND_TRUTH) == ["cell types", "a cell or nucleus segmentation", "spatial domains"]


@pytest.mark.parametrize(("cell_types", "labels", "domains", "expected"), [
  (0, [], 0, "none"),
  (3, [], 0, "moderate"),
  (0, ["nucleus_labels"], 0, "moderate"),
  (0, [], 4, "moderate"),
  (3, ["cell_labels"], 0, "rich"),
  (0, ["cell_labels"], 4, "rich"),
  (3, ["cell_labels", "nucleus_labels"], 4, "rich"),
])
def test_ground_truth_level(cell_types, labels, domains, expected):
  inventory = _annotated(_with(_everything("manual"), labels=labels, shapes=["spots"]), cell_types, domains)
  assert flags(inventory)["ground_truth_level"] == expected
  assert ground_truth_level(inventory) == expected


def test_ground_truth_level_counts_segmentation_once():
  inventory = _with(
    _unannotated(),
    store={
      **_unannotated()["store"],
      **_sources(cell_segmentation=("author", "manual"), nucleus_segmentation=("vendor", "both")),
    },
    labels=["cell_labels", "nucleus_labels"],
    shapes=["spots", "cell_boundaries"],
  )
  assert flags(inventory)["ground_truth_level"] == "moderate"


@pytest.mark.parametrize("item", ["cell_segmentation", "nucleus_segmentation"])
@pytest.mark.parametrize("method", GROUND_TRUTH_METHODS)
def test_ground_truth_level_counts_either_segmentation(item, method):
  assert flags(_with(_imaging(), **{f"store.{item}_method": method}))["ground_truth_level"] == "rich"
  assert flags(_with(_vendor_only(), **{f"store.{item}_method": method}))["ground_truth_level"] == "moderate"


def test_ground_truth_level_skips_algorithmic_annotations():
  assert flags(_imaging())["ground_truth_level"] == "moderate"
  assert flags(_vendor_only())["ground_truth_level"] == "none"
  assert flags(_with(_imaging(), **{"store.cell_type_method": "unknown"}))["ground_truth_level"] == "none"


def test_ground_truth_level_skips_annotations_the_dataset_does_not_have():
  # the method of cell types that are all unknown, which `check` reports
  inventory = _annotated(_cells(), cell_types=0)
  assert flags(inventory)["ground_truth_level"] == "none"


@pytest.mark.parametrize(("make", "level"), [
  (_imaging, "moderate"), (_spots, "moderate"), (_cells, "moderate"), (_vendor_only, "none"), (_unannotated, "none"),
])
def test_check_consistent(make, level):
  inventory = make()
  assert check(inventory) == []
  assert inventory["store"]["ground_truth_level"] == level


@pytest.mark.parametrize("make", [_vendor_only, _unannotated])
def test_a_dataset_without_ground_truth_is_valid(make):
  assert check(make()) == []
  assert flags(make())["ground_truth_level"] == "none"


@pytest.mark.parametrize(("value", "expected", "because"), [
  (None, "moderate", "the dataset has ground truth of cell types"),
  ("rich", "moderate", "the dataset has ground truth of cell types"),
  ("none", "moderate", "the dataset has ground truth of cell types"),
  ("Moderate", "moderate", "the dataset has ground truth of cell types"),
])
def test_check_ground_truth_level_of_imaging(value, expected, because):
  shown = "missing" if value is None else f"'{value}'"
  message = _one_message(_with(_imaging(), **{"store.ground_truth_level": value}))
  assert message == f"attrs['ground_truth_level'] is {shown}, expected '{expected}': {because}"


def test_check_ground_truth_level_without_ground_truth():
  message = _one_message(_with(_vendor_only(), **{"store.ground_truth_level": "moderate"}))
  assert message == "attrs['ground_truth_level'] is 'moderate', expected 'none': the dataset has no ground truth"
  message = _one_message(_with(_vendor_only(), **{"store.ground_truth_level": None}))
  assert message == "attrs['ground_truth_level'] is missing, expected 'none': the dataset has no ground truth"


def test_check_ground_truth_level_names_every_kind():
  message = _one_message(_with(_everything("both"), **{"store.ground_truth_level": "moderate"}))
  assert message == (
    "attrs['ground_truth_level'] is 'moderate', expected 'rich': the dataset has ground truth of "
    f"{', '.join(sorted(GROUND_TRUTH))}"
  )


def test_check_uses_the_dataset_metadata():
  # what `dataset_metadata.check` finds, here with the items of a spatial dataset
  for inventory in [_imaging(), _spots(), _cells(), _with(_imaging(), **{"store.dataset_license": "CC BY"})]:
    found = dataset_metadata.check(inventory, ITEMS)
    assert check(inventory)[:len(found)] == found
  _one_message(_with(_imaging(), **{"store.dataset_license": "CC BY"}), "attrs['dataset_license'] is 'CC BY'")
  _one_message(_with(_imaging(), **{"store.dataset_organism": "Homo sapiens"}), "attrs['dataset_organism']")


def test_check_every_dataset_has_an_organism():
  inventory = _imaging()
  inventory["obs_columns"].remove("organism")
  del inventory["values"]["organism"], inventory["store"]["dataset_organism"]
  assert check(inventory) == ["the cell table has no organism column"]


def test_items():
  assert list(ITEMS) == [
    "image", "he_image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment",
    "positions", "counts", "batch", "cell_type", "spatial_domain",
  ]
  assert ANNOTATIONS == [
    "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "cell_type", "spatial_domain",
  ]
  # the items of every dataset are those of the dataset metadata
  assert {name: ITEMS[name] for name in dataset_metadata.ITEMS} == dataset_metadata.ITEMS


def test_items_by_kind_of_ground_truth():
  kinds = {name: item.ground_truth for name, item in ITEMS.items() if item.ground_truth is not None}
  assert kinds == {
    "nucleus_segmentation": "a cell or nucleus segmentation",
    "cell_segmentation": "a cell or nucleus segmentation",
    "cell_type": "cell types",
    "spatial_domain": "spatial domains",
  }


EMPTY = {
  "values": {}, "images": [], "labels": [], "points": {}, "shapes": [],
  "table": {"n_cell_types": 0, "n_cell_type_ontology_terms": 0, "n_spatial_domains": 0},
}


@pytest.mark.parametrize(("changes", "expected"), [
  ({}, set()),
  ({"images": ["image"]}, {"image"}),
  ({"images": ["he_image"]}, {"he_image"}),
  ({"points": {"transcripts": ["x", "y"]}}, {"transcripts"}),
  ({"points": {"transcripts": ["x", "y", "cell_id"]}}, {"transcripts", "transcript_assignment"}),
  ({"points": {"other": ["cell_id"]}}, set()),
  ({"labels": ["nucleus_labels"]}, {"nucleus_segmentation"}),
  ({"shapes": ["nucleus_boundaries"]}, {"nucleus_segmentation"}),
  ({"labels": ["cell_labels"]}, {"cell_segmentation"}),
  ({"shapes": ["cell_boundaries"]}, {"cell_segmentation"}),
  ({"shapes": ["cell_circles"]}, {"positions"}),
  ({"shapes": ["spots"]}, {"positions"}),
  ({"values": {"batch": ["a"]}}, {"batch"}),
  ({"values": {"cell_type": ["neuron", None]}}, {"cell_type"}),
  ({"values": {"cell_type": ["unknown"]}}, set()),
  ({"table.n_spatial_domains": 2}, {"spatial_domain"}),
])
def test_present_items(changes, expected):
  # every dataset has counts
  assert set(present_items(_with(EMPTY, **changes))) == {"counts", *expected}


def _has(inventory, name):
  return name in present_items(inventory)


def _maker(name, has=True):
  """The first of the test datasets that has (or that does not have) the item `name`."""
  return next(make for make in [_imaging, _spots, _cells, lambda: _everything("manual")] if _has(make(), name) is has)


@pytest.mark.parametrize("name", ITEMS)
def test_check_content_without_its_keys(name):
  inventory = _maker(name)()
  keys = provenance_keys(name, ITEMS[name])
  for key in keys:
    for store in [{k: v for k, v in inventory["store"].items() if k != key}, {**inventory["store"], key: None}]:
      changed = _leveled(_with(inventory, store=store))
      assert _one_message(changed) == f"attrs['{key}'] is missing for the {ITEMS[name].what}"
  messages = check(_leveled(_with(inventory, store={k: v for k, v in inventory["store"].items() if k not in keys})))
  assert messages == [f"attrs['{key}'] is missing for the {ITEMS[name].what}" for key in keys]


@pytest.mark.parametrize("name", [name for name in ITEMS if name != "counts"])
def test_check_keys_without_content(name):
  inventory = _maker(name, has=False)()
  source, *method, description = provenance_keys(name, ITEMS[name])
  for store, keys in [
    ({source: "author"}, [source]),
    ({description: DESCRIPTION}, [description]),
    ({description: " "}, [description]),
    *([({method[0]: "manual"}, method)] if method else []),
    (_sources(**{name: ("author", "manual") if method else "author"}), [source, *method, description]),
  ]:
    messages = check(_with(inventory, store={**inventory["store"], **store}))
    assert messages == [f"attrs['{key}'] is set, but the dataset has no {ITEMS[name].what}" for key in keys]


@pytest.mark.parametrize("name", ITEMS)
@pytest.mark.parametrize("value", ["derived", "openproblems", "Vendor", ""])
def test_check_source_values(name, value):
  message = _one_message(_with(_maker(name)(), **{f"store.{name}_source": value}))
  assert message == f"attrs['{name}_source'] is '{value}', expected author or vendor or third_party or loader"


@pytest.mark.parametrize("name", ANNOTATIONS)
@pytest.mark.parametrize("value", ["drawn", "Manual", ""])
def test_check_method_values(name, value):
  inventory = _with(_maker(name)(), **{f"store.{name}_method": value})
  message = _one_message(_leveled(inventory))
  assert message == f"attrs['{name}_method'] is '{value}', expected manual or algorithmic or both or unknown"


@pytest.mark.parametrize("name", [name for name, item in ITEMS.items() if not item.annotation])
def test_check_only_annotations_have_a_method(name):
  message = _one_message(_with(_maker(name)(), **{f"store.{name}_method": "manual"}))
  assert message.startswith(f"attrs['{name}_method'] is set, but only annotations have a method")


@pytest.mark.parametrize("value", ["", " ", "\t\n", "​", " ​﻿\n", 3, ["Made by someone."]])
@pytest.mark.parametrize("name", ITEMS)
def test_check_description_is_text(name, value):
  key = f"{name}_source_description"
  message = _one_message(_with(_maker(name)(), **{f"store.{key}": value}))
  assert message == f"attrs['{key}'] is {value!r}, expected one or two sentences"


@pytest.mark.parametrize("value", ["Made by someone.", "x", "Made​by someone", "5 µm", "作者"])
def test_check_description_with_printable_characters(value):
  assert check(_with(_cells(), **{"store.counts_source_description": value})) == []


def test_check_annotations_without_a_method_are_not_ground_truth():
  store = {key: value for key, value in _cells()["store"].items() if key != "cell_type_method"}
  messages = check(_with(_cells(), store=store))
  assert messages == [
    "attrs['cell_type_method'] is missing for the cell type annotations",
    "attrs['ground_truth_level'] is 'moderate', expected 'none': the dataset has no ground truth",
  ]


def test_check_each_segmentation_has_its_own_keys():
  for name in ["nucleus_segmentation", "cell_segmentation"]:
    _one_message(_with(_imaging(), **{f"store.{name}_source": None}), f"attrs['{name}_source'] is missing")
    _one_message(_with(_imaging(), **{f"store.{name}_method": None}), f"attrs['{name}_method'] is missing")
  # a key that the two replace says nothing about either
  inventory = _without(_imaging(), "cell_segmentation", "nucleus_segmentation")
  messages = check(_with(inventory, **{"store.segmentation_source": "vendor"}))
  assert len(messages) == 7, messages
  assert "attrs['segmentation_source'] is the source of 'segmentation'" in messages[-1]


def test_check_table_annotates_one_region():
  messages = check(_with(_imaging(), **{"table.regions": ["cell_labels", "cell_boundaries"]}))
  assert "the table annotates 2 regions (cell_labels, cell_boundaries), expected exactly one" in messages


def test_check_region_exists():
  message = _one_message(_with(_cells(), **{"table.regions": ["cell_boundaries"]}))
  assert message == "the table annotates 'cell_boundaries', which does not exist as a labels or shapes element"


def test_check_observation_unit():
  inventory = _with(_imaging(), **{"table.regions": ["nucleus_labels"]})
  _one_message(inventory, "nucleus_labels", "observation_unit")


def test_check_coordinate_systems():
  _one_message(_with(_imaging(), **{"coordinate_systems.transcripts": ["global", "aligned"]}), "transcripts", "aligned")
  _one_message(_with(_imaging(), **{"coordinate_systems.image": ["pixels"]}), "image", "global")
  missing = _with(_imaging())
  del missing["coordinate_systems"]["cell_boundaries"]
  _one_message(missing, "cell_boundaries", "global")
