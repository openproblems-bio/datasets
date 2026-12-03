"""Ground-truth flags and consistency checks for spatial datasets.

Both work on an inventory: a plain dict listing what a SpatialData store contains (see
`spatialdata_utils.inventory`). This module only uses the standard library, so the flags can
also be computed from the metadata of a store without loading it.
"""

# element names of `file_spatial_raw.yaml`
IMAGES = ("image", "he_image")
LABELS = ("cell_labels", "nucleus_labels")
POINTS = ("transcripts",)
SHAPES = ("cell_boundaries", "nucleus_boundaries", "cell_circles", "spots")
TABLE = "table"

# the elements a table of cells or of spots annotates
CELL_REGIONS = ("cell_labels", "cell_boundaries", "cell_circles")
SPOT_REGIONS = ("spots",)

# The values each provenance key can have. `author` is provided or verified by people: the authors, or the curators of
# a vendor. `vendor` is the output of an automated vendor pipeline, which can be stored but is not ground truth.
SOURCES = {
  "cell_type_source": ("author",),
  "segmentation_source": ("author", "vendor"),
  "transcript_assignment_source": ("author", "vendor"),
  "spatial_domain_source": ("author",),
}
COORDINATE_SYSTEM = "global"

# not a label, in any case; loaders map the other markers of their source to missing
NOT_LABELS = ("", "nan", "unknown")


def count_annotations(values):
  """Number of distinct annotations in `values`, not counting nulls, blank strings, 'nan' and 'unknown'."""
  return len({value for value in values if value is not None and str(value).strip().lower() not in NOT_LABELS})


def _region(inventory):
  regions = inventory["table"]["regions"]
  return regions[0] if len(regions) == 1 else None


def _observation_unit(region):
  if region in CELL_REGIONS:
    return "cell"
  if region in SPOT_REGIONS:
    return "spot"
  return None


def _content(inventory):
  """What a dataset contains, whichever source it has."""
  labels, shapes, table = inventory["labels"], inventory["shapes"], inventory["table"]
  return {
    "cell_types": table["n_cell_types"] > 0,
    "cell_type_ontology": table["n_cell_types"] > 0 and table["n_cell_type_ontology_terms"] > 0,
    "cell_segmentation": "cell_labels" in labels or "cell_boundaries" in shapes,
    "nucleus_segmentation": "nucleus_labels" in labels or "nucleus_boundaries" in shapes,
    "transcript_assignment": "cell_id" in inventory["points"].get("transcripts", []),
    "spatial_domains": table["n_spatial_domains"] > 0,
  }


def flags(inventory):
  """What a dataset contains, and which of its annotations are ground truth (those with source `author`)."""
  content = _content(inventory)
  author = {key: inventory["attrs"].get(key) == "author" for key in SOURCES}
  result = {
    "has_cell_types": content["cell_types"] and author["cell_type_source"],
    "has_cell_type_ontology": content["cell_type_ontology"] and author["cell_type_source"],
    "has_cell_segmentation": content["cell_segmentation"] and author["segmentation_source"],
    "has_nucleus_segmentation": content["nucleus_segmentation"] and author["segmentation_source"],
    "has_transcripts": "transcripts" in inventory["points"],
    "has_transcript_assignment": content["transcript_assignment"] and author["transcript_assignment_source"],
    "has_spatial_domains": content["spatial_domains"] and author["spatial_domain_source"],
    "has_he_image": "he_image" in inventory["images"],
    "has_morphology_image": "image" in inventory["images"],
    "observation_unit": _observation_unit(_region(inventory)),
  }
  n = sum([
    result["has_cell_types"],
    result["has_cell_segmentation"] or result["has_nucleus_segmentation"],
    result["has_spatial_domains"],
  ])
  # a dataset without ground truth has no level, `check` reports it
  result["ground_truth_level"] = "rich" if n >= 2 else "moderate" if n == 1 else None
  return result


def _missing_ground_truth(attrs, name, key, present, absent):
  """Why a dataset has no ground truth of one kind."""
  if not present:
    return f"{name} ({absent})"
  return f"{name} ({key} is missing)" if attrs.get(key) is None else f"{name} ({key} is '{attrs[key]}')"


def check(inventory, require_ground_truth=True):
  """Problems with the provenance, table and coordinate systems of a dataset, one message each.

  `require_ground_truth` is False for the output of a loader that can't add the annotations itself."""
  attrs, table = inventory["attrs"], inventory["table"]
  content, flag = _content(inventory), flags(inventory)
  has_segmentation = content["cell_segmentation"] or content["nucleus_segmentation"]
  messages = []

  for key, values in SOURCES.items():
    if attrs.get(key) is not None and attrs[key] not in values:
      messages.append(f"attrs['{key}'] is '{attrs[key]}', expected {' or '.join(values)}")

  # a source is declared exactly when there is something it is the source of
  for key, present, what in [
    ("cell_type_source", content["cell_types"], "cell_type annotations in the table"),
    (
      "segmentation_source",
      has_segmentation,
      "segmentation elements (cell_labels, nucleus_labels, cell_boundaries or nucleus_boundaries)",
    ),
    (
      "transcript_assignment_source",
      content["transcript_assignment"],
      "transcripts assigned to cells (a cell_id column in transcripts)",
    ),
    ("spatial_domain_source", content["spatial_domains"], "spatial_domain annotations in the table"),
  ]:
    if present and attrs.get(key) is None:
      messages.append(f"attrs['{key}'] is missing, but the dataset has {what}")
    if not present and attrs.get(key) is not None:
      messages.append(f"attrs['{key}'] is set, but the dataset has no {what}")

  if require_ground_truth and flag["ground_truth_level"] is None:
    missing = [
      _missing_ground_truth(attrs, name, key, present, absent)
      for name, key, present, absent in [
        ("cell types", "cell_type_source", content["cell_types"], "there are none"),
        ("a cell or nucleus segmentation", "segmentation_source", has_segmentation, "there is none"),
        ("spatial domains", "spatial_domain_source", content["spatial_domains"], "there are none"),
      ]
    ]
    messages.append(
      "the dataset has no ground truth, at least one of these must be provided or verified by people "
      f"(source 'author'): {', '.join(missing)}"
    )

  regions = table["regions"]
  if len(regions) != 1:
    messages.append(f"the table annotates {len(regions)} regions ({', '.join(regions)}), expected exactly one")
  elif regions[0] not in [*inventory["labels"], *inventory["shapes"]]:
    messages.append(f"the table annotates '{regions[0]}', which does not exist as a labels or shapes element")
  if len(regions) == 1 and flag["observation_unit"] is None:
    messages.append(
      f"the table annotates '{regions[0]}', so the observation_unit is undefined; "
      f"expected one of {', '.join([*CELL_REGIONS, *SPOT_REGIONS])}"
    )

  elements = [*inventory["images"], *inventory["labels"], *inventory["points"], *inventory["shapes"]]
  for name in elements:
    systems = inventory["coordinate_systems"].get(name, [])
    if list(systems) != [COORDINATE_SYSTEM]:
      messages.append(
        f"element '{name}' has transformations to [{', '.join(systems)}], expected only '{COORDINATE_SYSTEM}'"
      )

  return messages
