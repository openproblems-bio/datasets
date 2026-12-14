"""Ground-truth flags and consistency checks for spatial datasets.

Both work on an inventory: a plain dict listing what a SpatialData store contains, next to what
`dataset_metadata.inventory` lists (see `spatialdata_utils.inventory`). This module only uses the
standard library, so the flags can also be computed from the metadata of a store without loading it.
"""

import dataset_metadata
from dataset_metadata import GROUND_TRUTH_METHODS, TABLE, Item
from dataset_metadata import ITEMS as DATASET_ITEMS

# element names of `file_spatial_raw.yaml`
IMAGES = ("image", "he_image")
LABELS = ("cell_labels", "nucleus_labels")
POINTS = ("transcripts",)
SHAPES = ("cell_boundaries", "nucleus_boundaries", "cell_circles", "spots")

# the elements a table of cells or of spots annotates
CELL_REGIONS = ("cell_labels", "cell_boundaries", "cell_circles")
SPOT_REGIONS = ("spots",)

# the kinds of ground truth that `ground_truth_level` counts
GROUND_TRUTH = ("cell types", "a cell or nucleus segmentation", "spatial domains")


# every item of a spatial dataset: who made it and, for an annotation, how; in the order of the attrs in
# `file_spatial_raw.yaml`
ITEMS = {
  "image": Item("morphology image (`image`)", lambda inventory: "image" in inventory["images"]),
  "he_image": Item("H&E image (`he_image`)", lambda inventory: "he_image" in inventory["images"]),
  "transcripts": Item("transcript locations (`transcripts`)", lambda inventory: "transcripts" in inventory["points"]),
  "nucleus_segmentation": Item(
    "nucleus segmentation (`nucleus_labels`, `nucleus_boundaries`)",
    lambda inventory: "nucleus_labels" in inventory["labels"] or "nucleus_boundaries" in inventory["shapes"],
    annotation=True, ground_truth="a cell or nucleus segmentation",
  ),
  "cell_segmentation": Item(
    "cell segmentation (`cell_labels`, `cell_boundaries`)",
    lambda inventory: "cell_labels" in inventory["labels"] or "cell_boundaries" in inventory["shapes"],
    annotation=True, ground_truth="a cell or nucleus segmentation",
  ),
  "transcript_assignment": Item(
    "assignment of transcripts to cells (`cell_id` of the `transcripts`)",
    lambda inventory: "cell_id" in inventory["points"].get("transcripts", []),
    annotation=True,
  ),
  "positions": Item(
    "cell or spot positions (`cell_circles`, `spots`)",
    lambda inventory: "cell_circles" in inventory["shapes"] or "spots" in inventory["shapes"],
  ),
  **DATASET_ITEMS,
  "spatial_domain": Item(
    "spatial domain annotations", lambda inventory: inventory["table"]["n_spatial_domains"] > 0,
    annotation=True, ground_truth="spatial domains",
  ),
}

# how much ground truth a dataset has, stored as `ground_truth_level`: the number of kinds of `GROUND_TRUTH`
LEVELS = {"rich": "two or more kinds", "moderate": "one kind", "none": "no ground truth"}


def level_description():
  """What the spec says about `ground_truth_level`."""
  *levels, level = [f"`{level}` ({text})" for level, text in LEVELS.items()]
  *kinds, kind = GROUND_TRUTH
  methods = " or ".join(f"`{method}`" for method in GROUND_TRUTH_METHODS)
  return (
    f"How much ground truth the dataset has: {', '.join(levels)} or {level}. The kinds of ground truth are "
    f"{', '.join(kinds)} and {kind}. An annotation is ground truth when its method is {methods}."
  )


COORDINATE_SYSTEM = "global"


def present_items(inventory):
  """The items of `ITEMS` that a dataset has, whoever made them."""
  return dataset_metadata.present_items(inventory, ITEMS)


def _region(inventory):
  regions = inventory["table"]["regions"]
  return regions[0] if len(regions) == 1 else None


def _observation_unit(region):
  if region in CELL_REGIONS:
    return "cell"
  if region in SPOT_REGIONS:
    return "spot"
  return None


def ground_truth_level(inventory):
  """The value of `LEVELS` that the kinds of ground truth of a dataset give."""
  n = len(dataset_metadata.ground_truth(inventory, ITEMS))
  return "rich" if n >= 2 else "moderate" if n == 1 else "none"


def flags(inventory):
  """What a dataset contains, as `has_*` flags that say whether it has an item, whoever made it and however; the
  `ground_truth`: the names of the annotations that it has and that people made or verified (a method in
  `GROUND_TRUTH_METHODS`), in the order of `ITEMS`; its `observation_unit` and its `ground_truth_level`."""
  present, store = present_items(inventory), inventory["store"]
  return {
    "has_cell_types": "cell_type" in present,
    "has_cell_type_ontology": "cell_type" in present and inventory["table"]["n_cell_type_ontology_terms"] > 0,
    "has_cell_segmentation": "cell_segmentation" in present,
    "has_nucleus_segmentation": "nucleus_segmentation" in present,
    "has_transcripts": "transcripts" in present,
    "has_transcript_assignment": "transcript_assignment" in present,
    "has_spatial_domains": "spatial_domain" in present,
    "has_he_image": "he_image" in present,
    "has_morphology_image": "image" in present,
    "ground_truth": [
      name for name in present if ITEMS[name].annotation and store.get(f"{name}_method") in GROUND_TRUTH_METHODS
    ],
    "observation_unit": _observation_unit(_region(inventory)),
    "ground_truth_level": ground_truth_level(inventory),
  }


def _check_level(inventory):
  """Problems with `ground_truth_level`, which follows from the annotations of a dataset and their methods."""
  where, value = f"{inventory['slot']}['ground_truth_level']", inventory["store"].get("ground_truth_level")
  expected, kinds = ground_truth_level(inventory), dataset_metadata.ground_truth(inventory, ITEMS)
  if value == expected:
    return []
  because = f"the dataset has ground truth of {', '.join(kinds)}" if kinds else "the dataset has no ground truth"
  shown = "missing" if value is None else f"{value!r}"
  return [f"{where} is {shown}, expected '{expected}': {because}"]


def check(inventory):
  """Problems with the dataset metadata, the ground truth level, the table and the coordinate systems of a dataset,
  one message each."""
  table, flag = inventory["table"], flags(inventory)
  messages = [*dataset_metadata.check(inventory, ITEMS), *_check_level(inventory)]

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
