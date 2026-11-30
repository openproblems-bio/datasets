"""Ground-truth flags and consistency checks for spatial datasets.

Both work on an inventory: a plain dict listing what a SpatialData store contains (see
`spatialdata_utils.inventory`). This module only uses the standard library, so the flags can
also be computed from the metadata of a store without loading it.
"""

import math

# element names of `file_spatial_raw.yaml`
IMAGES = ("image", "he_image")
LABELS = ("cell_labels", "nucleus_labels")
POINTS = ("transcripts",)
SHAPES = ("cell_boundaries", "nucleus_boundaries", "cell_circles", "spots")
TABLE = "table"

# the elements a table of cells or of spots annotates
CELL_REGIONS = ("cell_labels", "cell_boundaries", "cell_circles")
SPOT_REGIONS = ("spots",)

PROVENANCE = ("author", "vendor", "derived")
SOURCE_KEYS = ("cell_type_source", "segmentation_source", "transcript_assignment_source", "spatial_domain_source")
COORDINATE_SYSTEM = "global"


def count_annotations(values):
  """Number of distinct annotations in `values`, not counting nulls and 'unknown' in any case."""
  return len({
    value for value in values
    if value is not None
    and not (isinstance(value, float) and math.isnan(value))
    and str(value).lower() != "unknown"
  })


def _region(inventory):
  regions = inventory["table"]["regions"]
  return regions[0] if len(regions) == 1 else None


def _observation_unit(region):
  if region in CELL_REGIONS:
    return "cell"
  if region in SPOT_REGIONS:
    return "spot"
  return None


def flags(inventory):
  """What ground truth a dataset carries, derived from its inventory."""
  labels, shapes, table = inventory["labels"], inventory["shapes"], inventory["table"]
  result = {
    "has_cell_types": table["n_cell_types"] > 0,
    "has_cell_type_ontology": "cell_type_ontology_term_id" in table["obs_columns"],
    "has_cell_segmentation": "cell_labels" in labels or "cell_boundaries" in shapes,
    "has_nucleus_segmentation": "nucleus_labels" in labels or "nucleus_boundaries" in shapes,
    "has_transcripts": "transcripts" in inventory["points"],
    "has_transcript_assignment": "cell_id" in inventory["points"].get("transcripts", []),
    "has_spatial_domains": table["n_spatial_domains"] > 0,
    "has_he_image": "he_image" in inventory["images"],
    "has_morphology_image": "image" in inventory["images"],
    "observation_unit": _observation_unit(_region(inventory)),
  }
  n = sum([
    result["has_cell_types"],
    result["has_cell_segmentation"] or result["has_nucleus_segmentation"],
    result["has_spatial_domains"],
  ])
  result["ground_truth_level"] = "rich" if n >= 2 else "moderate" if n == 1 else "minimal"
  return result


def check(inventory):
  """Problems with the provenance, table and coordinate systems of a dataset, one message each."""
  attrs, table = inventory["attrs"], inventory["table"]
  flag = flags(inventory)
  messages = []

  for key in SOURCE_KEYS:
    if attrs.get(key) is not None and attrs[key] not in PROVENANCE:
      messages.append(f"attrs['{key}'] is '{attrs[key]}', expected one of {', '.join(PROVENANCE)}")

  # a source is declared exactly when there is something it is the source of
  has_segmentation = flag["has_cell_segmentation"] or flag["has_nucleus_segmentation"]
  for key, present, what in [
    ("cell_type_source", flag["has_cell_types"], "cell_type annotations in the table"),
    (
      "segmentation_source",
      has_segmentation,
      "segmentation elements (cell_labels, nucleus_labels, cell_boundaries or nucleus_boundaries)",
    ),
    (
      "transcript_assignment_source",
      flag["has_transcript_assignment"],
      "transcripts assigned to cells (a cell_id column in transcripts)",
    ),
    ("spatial_domain_source", flag["has_spatial_domains"], "spatial_domain annotations in the table"),
  ]:
    if present and attrs.get(key) is None:
      messages.append(f"attrs['{key}'] is missing, but the dataset has {what}")
    if not present and attrs.get(key) is not None:
      messages.append(f"attrs['{key}'] is set, but the dataset has no {what}")

  if table["n_obs"] == 0:
    messages.append("the table has no observations")
  if table["n_vars"] == 0:
    messages.append("the table has no genes")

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
