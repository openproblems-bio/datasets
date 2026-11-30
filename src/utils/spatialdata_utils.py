"""Helpers for the components that read or write spatial SpatialData stores."""

import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from spatialdata.models import ShapesModel, TableModel
from spatialdata.transformations import get_transformation, set_transformation
from xarray import DataTree

from spatial_ground_truth import COORDINATE_SYSTEM, TABLE, check, count_annotations

DATASET_KEYS = [
  "dataset_id", "dataset_name", "dataset_url", "dataset_reference", "dataset_summary", "dataset_description",
]

# the arguments of a spatial loader that are stored as constant columns of the table's `obs`
OBS_CONSTANTS = ["organism", "assay", "tissue"]

# the start of the names of mitochondrial genes: human, mouse and Drosophila
MITOCHONDRIAL_PREFIXES = ("MT-", "mt-", "mt:")

# the nouns whose plural does not end in s
PLURALS = {"nucleus": "nuclei"}


def count(n, noun):
  """`n` and `noun`, in the plural unless `n` is one."""
  return f"{n} {noun}" if n == 1 else f"{n} {PLURALS.get(noun, noun + 's')}"


def dataset_attrs(par, **extra):
  """The store attrs of a loader: its `dataset_*` arguments and `extra`, leaving out unset values."""
  attrs = {key: par.get(key) for key in DATASET_KEYS} | extra
  return {key: value for key, value in attrs.items() if value is not None}


def add_obs_constants(table, par):
  """Store the organism, assay and tissue of a loader as constant categorical columns of `table.obs`."""
  for label in OBS_CONSTANTS:
    term_id = f"{label}_ontology_term_id"
    if par.get(term_id) is None:
      raise ValueError(f"Argument '{term_id}' is required")
    for key in [label, term_id]:
      if par.get(key) is not None:
        table.obs[key] = pd.Categorical([par[key]] * table.n_obs)


def check_members(names, directory):
  """Refuse an archive with members `names` that would be extracted outside `directory`."""
  root = Path(directory).resolve()
  for member in names:
    target = (root / member).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")


def filter_table(table, par, noun):
  """Apply the spot_filter_* / gene_filter_* arguments one after the other, then remove_mitochondrial;
  raise a ValueError naming the argument when no `noun` or no gene is left."""
  import scanpy as sc

  shape = table.shape
  for function, key, kwarg in [
    (sc.pp.filter_cells, "spot_filter_min_counts", "min_counts"),
    (sc.pp.filter_cells, "spot_filter_min_genes", "min_genes"),
    (sc.pp.filter_genes, "gene_filter_min_counts", "min_counts"),
    (sc.pp.filter_genes, "gene_filter_min_spots", "min_cells"),
  ]:
    if par.get(key):
      keep, _ = function(table, **{kwarg: par[key]}, inplace=False)
      table = table[keep] if function is sc.pp.filter_cells else table[:, keep]
      if table.n_obs == 0:
        raise ValueError(f"The filters remove every {noun} ({key} = {par[key]})")
      if table.n_vars == 0:
        raise ValueError(f"The filters remove every gene ({key} = {par[key]})")
  print(
    f">> Removed {count(shape[0] - table.n_obs, noun)} and {count(shape[1] - table.n_vars, 'gene')}", flush=True
  )
  if par.get("remove_mitochondrial"):
    mitochondrial = table.var["feature_name"].str.startswith(MITOCHONDRIAL_PREFIXES).to_numpy()
    print(f">> Removing {count(mitochondrial.sum(), 'mitochondrial gene')}", flush=True)
    table = table[:, ~mitochondrial]
    if table.n_vars == 0:
      raise ValueError("The filters remove every gene (remove_mitochondrial)")
  return table.copy()


def to_global(sdata, source=None):
  """Make `global` the only coordinate system, using each element's transformation to `source`.

  When `source` is not given, each element must have exactly one coordinate system, which is used.
  """
  for _, name, element in sdata.gen_spatial_elements():
    transformations = get_transformation(element, get_all=True)
    if not transformations:
      raise ValueError(f"Element '{name}' has no coordinate system")
    if source is None and len(transformations) > 1:
      raise ValueError(f"Element '{name}' has several coordinate systems ({', '.join(transformations)}), pass `source`")
    key = source or next(iter(transformations))
    if key not in transformations:
      raise ValueError(f"Element '{name}' has no transformation to '{key}'")
    set_transformation(element, {COORDINATE_SYSTEM: transformations[key]}, set_all=True)


def circles(coords, index, radius):
  """A shapes element of circles of `radius` around `coords` (an n x 2 array of x, y), in `global`."""
  return ShapesModel.parse(
    np.asarray(coords, dtype=float),
    geometry=0,
    radius=np.full(len(coords), radius, dtype=float),
    index=pd.Index(index, dtype=str),
  )


def annotate(table, region, instance_key="instance_id"):
  """Link `table` to the element `region`; the obs names become the instance key when it is not set yet."""
  table.obs["region"] = pd.Categorical([region] * table.n_obs)
  if instance_key not in table.obs:
    table.obs[instance_key] = table.obs_names
  return TableModel.parse(table, region=region, region_key="region", instance_key=instance_key)


def rechunk_rasters(sdata, size=1024):
  """Give every scale of the images and labels regular chunks of `size` pixels, which zarr 3 requires."""
  for rasters in [sdata.images, sdata.labels]:
    for name, element in rasters.items():
      # multiscale rasters only expose their dims on the scales; the channel axis stays one chunk
      dims = element["scale0"].dims if isinstance(element, DataTree) else element.dims
      rasters[name] = element.chunk({dim: -1 if dim == "c" else size for dim in dims})


def write(sdata, path):
  """Write `sdata` to `path`, replacing any existing store, with consolidated metadata."""
  path = Path(path)
  if path.exists():
    shutil.rmtree(path)
  rechunk_rasters(sdata)
  sdata.write(path, consolidate_metadata=True)


def region_as_list(table):
  """`table` with a list of regions in its spatialdata attrs, which anndata reads as an array, as a list again."""
  attrs = table.uns.get(TableModel.ATTRS_KEY)
  if attrs is not None and isinstance(attrs.get("region"), np.ndarray):
    attrs["region"] = attrs["region"].tolist()
  return table


def read_table(path, name="table"):
  """Read a table of a SpatialData store, without reading the other elements."""
  return region_as_list(ad.read_zarr(Path(path) / "tables" / name))


def inventory(sdata):
  """What a SpatialData object contains, as the plain dict that `spatial_ground_truth` works on."""
  table = sdata.tables[TABLE]
  region = table.uns[TableModel.ATTRS_KEY]["region"]
  obs = table.obs
  return {
    "attrs": {key: value for key, value in sdata.attrs.items() if key != "spatialdata_attrs"},
    "images": list(sdata.images),
    "labels": list(sdata.labels),
    "points": {name: list(points.columns) for name, points in sdata.points.items()},
    "shapes": list(sdata.shapes),
    "table": {
      "obs_columns": list(obs.columns),
      "regions": [region] if isinstance(region, str) else list(region),
      "n_cell_types": count_annotations(obs["cell_type"].dropna()) if "cell_type" in obs else 0,
      "n_spatial_domains": count_annotations(obs["spatial_domain"].dropna()) if "spatial_domain" in obs else 0,
      "n_obs": table.n_obs,
      "n_vars": table.n_vars,
    },
    "coordinate_systems": {
      name: list(get_transformation(element, get_all=True)) for _, name, element in sdata.gen_spatial_elements()
    },
  }


def unknown_cell_ids(sdata):
  """The number of transcripts per `cell_id` that is not an obs name of the table, read one partition at a time."""
  points = sdata.points.get("transcripts")
  if points is None or "cell_id" not in points.columns:
    return pd.Series(dtype="int64")
  cell_id = points["cell_id"].dropna()
  unknown = cell_id[~cell_id.isin(list(sdata.tables[TABLE].obs_names))]
  counts = unknown.value_counts().compute()
  # a categorical column also counts the categories that no transcript has
  return counts[counts > 0]


def check_store(sdata, header):
  """Raise a `ValueError` with `header` and one line per problem of `sdata`: what `spatial_ground_truth.check` finds,
  and transcripts assigned to cells that are not in the table."""
  problems = check(inventory(sdata))
  counts = unknown_cell_ids(sdata)
  if len(counts) > 0:
    problems.append(
      f"{count(counts.sum(), 'transcript')} assigned to {count(len(counts), 'cell')} not in the table: "
      f"{sorted(counts.index)[:5]}"
    )
  if problems:
    raise ValueError("\n".join([header, *[f"  - {problem}" for problem in problems]]))
