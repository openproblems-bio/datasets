"""Helpers for the components that read or write spatial SpatialData stores."""

import contextlib
import gc
import os
import shutil
import tempfile
from pathlib import Path

import anndata as ad
import dask.dataframe as dd
import numpy as np
import pandas as pd
import scipy.sparse as sp
from spatialdata.models import PointsModel, ShapesModel, TableModel
from spatialdata.transformations import get_transformation, set_transformation
from xarray import DataTree

import dataset_metadata
from dataset_metadata import CONSTANTS, DISEASE_COLUMNS, REQUIRED_COLUMNS, count_annotations
from spatial_ground_truth import COORDINATE_SYSTEM, ITEMS, TABLE, check, flags


# the start of the names of mitochondrial genes: human, mouse and Drosophila
MITOCHONDRIAL_PREFIXES = ("MT-", "mt-", "mt:")

# the nouns whose plural does not end in s
PLURALS = {"nucleus": "nuclei"}

# the arguments of `filter_table`, in the order it applies them: by observation (axis 1 summed), then by gene
FILTERS = [
  ("spot_filter_min_counts", 0, "counts"),
  ("spot_filter_min_genes", 0, "detected"),
  ("gene_filter_min_counts", 1, "counts"),
  ("gene_filter_min_spots", 1, "detected"),
]


def count(n, noun):
  """`n` and `noun`, in the plural unless `n` is one."""
  return f"{n} {noun}" if n == 1 else f"{n} {PLURALS.get(noun, noun + 's')}"


def check_members(names, directory):
  """Refuse an archive with members `names` that would be extracted outside `directory`."""
  root = Path(directory).resolve()
  for member in names:
    target = (root / member).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")


def filter_table(table, par, noun):
  """Apply the arguments of `FILTERS` to the counts in `table.X` one after the other, as `scanpy.pp.filter_cells`
  and `filter_genes` do, then `remove_mitochondrial`. Raise a ValueError naming the argument when no `noun` (such as
  'spot') or no gene is left."""
  shape = table.shape
  for key, axis, statistic in FILTERS:
    if not par.get(key):
      continue
    counts = sp.csr_matrix(table.X)
    # observations sum over the genes (axis 1), genes over the observations (axis 0)
    values = counts.sum(axis=1 - axis) if statistic == "counts" else (counts > 0).sum(axis=1 - axis)
    keep = np.asarray(values).ravel() >= par[key]
    table = table[keep] if axis == 0 else table[:, keep]
    if table.n_obs == 0:
      raise ValueError(f"The filters remove every {noun} ({key} = {par[key]})")
    if table.n_vars == 0:
      raise ValueError(f"The filters remove every gene ({key} = {par[key]})")
  print(
    f">> Removed {count(shape[0] - table.n_obs, noun)} and {count(shape[1] - table.n_vars, 'gene')}", flush=True
  )
  if par.get("remove_mitochondrial"):
    mitochondrial = table.var["feature_name"].astype(str).str.startswith(MITOCHONDRIAL_PREFIXES).to_numpy()
    print(f">> Removing {count(mitochondrial.sum(), 'mitochondrial gene')}", flush=True)
    table = table[:, ~mitochondrial]
    if table.n_vars == 0:
      raise ValueError("The filters remove every gene (remove_mitochondrial)")
  return table.copy()


def add_obs_constants(table, par):
  """Store the organism, assay and tissue of a loader as constant categorical columns of `table.obs`, and its disease
  when it is given one (see `add_obs_disease`)."""
  for label in CONSTANTS:
    term_id = f"{label}_ontology_term_id"
    for key in [label, term_id]:
      if par.get(key) is None and (key == term_id or key in REQUIRED_COLUMNS):
        raise ValueError(f"Argument '{key}' is required")
      if par.get(key) is not None:
        table.obs[key] = pd.Categorical([par[key]] * table.n_obs)
  add_obs_disease(table, par)


def add_obs_disease(table, par):
  """Store the disease of a loader and its ontology term id as constant categorical columns of `table.obs`, when it is
  given them; they are given together or not at all (see `dataset_metadata.disease_problems`)."""
  problems = dataset_metadata.disease_problems(par)
  if problems:
    raise ValueError("; ".join(problems))
  for key in DISEASE_COLUMNS:
    if par.get(key) is not None:
      table.obs[key] = pd.Categorical([par[key]] * table.n_obs)


def set_dataset_attrs(sdata, par, **extra):
  """Give `sdata` the attrs of a loader with arguments `par`: the dataset store of its table (see
  `dataset_metadata.dataset_store`), `extra` without its unset values, and the `ground_truth_level` of its content.
  The organism, assay and tissue must be in the `obs` of the table already (see `add_obs_constants`)."""
  attrs = dataset_metadata.dataset_store(par, sdata.tables[TABLE].obs, ITEMS)
  sdata.attrs = attrs | {key: value for key, value in extra.items() if value is not None}
  sdata.attrs["ground_truth_level"] = flags(inventory(sdata))["ground_truth_level"]


def update_attrs(sdata):
  """Bring the attrs of `sdata` back in line with its content after that changed, for example after a crop: the
  organism, assay and tissue of the observations that are left, no sources of the items that are gone, and the
  `ground_truth_level` of what remains."""
  dataset_metadata.update_constants(sdata)
  dataset_metadata.drop_absent(sdata.attrs, inventory(sdata), ITEMS)
  sdata.attrs["ground_truth_level"] = flags(inventory(sdata))["ground_truth_level"]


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


def coords_to_global(element, coords):
  """`coords` (an n x 2 array of x, y in the intrinsic units of `element`) in `global`."""
  affine = get_transformation(element, COORDINATE_SYSTEM).to_affine_matrix(
    input_axes=("x", "y"), output_axes=("x", "y")
  )
  return coords @ affine[:2, :2].T + affine[:2, 2]


def replace_points(points, df):
  """`df` as a points element, with the transformations and the feature and instance keys of `points`, and the
  columns in the order of `df`. A pandas `df` gets as many partitions as `points`."""
  if isinstance(df, pd.DataFrame):
    df = dd.from_pandas(df, npartitions=points.npartitions)
  keys = points.attrs.get(PointsModel.ATTRS_KEY, {})
  parsed = PointsModel.parse(
    df,
    feature_key=keys.get(PointsModel.FEATURE_KEY),
    instance_key=keys.get(PointsModel.INSTANCE_KEY),
    transformations=get_transformation(points, get_all=True),
    # for a dask frame this only skips the check that the index is sorted, which reads all the data
    sort=True,
  )
  # the parser adds the other columns in the order of a set, which differs between runs
  return parsed[list(df.columns)]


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


@contextlib.contextmanager
def temporary_directory(parent, prefix):
  """A new directory in `parent`, whose name starts with `prefix`, as a `Path` that is removed with what is in it when
  the block ends, also when the block fails; an error of the block is raised as it is.

  The block should drop its references (`del`) to objects that read from the directory lazily, such as a SpatialData
  object with elements read from it, so that the files they keep open are closed before the removal; objects that are
  only referenced by each other are collected first. On a network filesystem a file that is still open is not deleted
  but renamed to `.nfs...`, and its directory cannot be removed until the file is closed. What cannot be removed is
  left, and named in one printed line, rather than failing a block whose results are written already."""
  path = Path(tempfile.mkdtemp(dir=parent, prefix=prefix))
  try:
    yield path
  finally:
    gc.collect()
    _remove_directory(path)


def _remove_directory(path):
  """Remove the directory `path` and what is in it, as far as possible; print what is left."""
  failures = []

  def failed(function, name, error):
    if not isinstance(error, FileNotFoundError):
      failures.append(f"{name} ({error.strerror or error})")

  shutil.rmtree(path, onexc=failed)
  if failures:
    more = f"; and {len(failures) - 5} more" if len(failures) > 5 else ""
    print(
      f">> Could not remove the temporary directory '{path}', which is left: {'; '.join(failures[:5])}{more}; files "
      f"of it that are still open: {', '.join(_open_files(path)) or 'none'}",
      flush=True,
    )


def _open_files(path):
  """The files in the directory `path` that this process has open, as far as `/proc/self/fd` (Linux) tells."""
  root = os.path.realpath(path)
  inside = []
  with contextlib.suppress(OSError):
    for fd in os.listdir("/proc/self/fd"):
      with contextlib.suppress(OSError):
        target = os.readlink(f"/proc/self/fd/{fd}")
        if target.startswith(f"{root}{os.sep}"):
          inside.append(os.path.relpath(target.removesuffix(" (deleted)"), root))
  return sorted(set(inside))


def remove_store(path):
  """Delete the store at `path`, if there is one."""
  path = Path(path)
  if path.exists():
    shutil.rmtree(path)


def write(sdata, path):
  """Write `sdata` to `path`, replacing any existing store, with consolidated metadata."""
  remove_store(path)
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


def _n_annotations(obs, column):
  return count_annotations(obs[column].dropna().unique()) if column in obs else 0


def inventory(sdata):
  """What a SpatialData object contains, as the plain dict that `spatial_ground_truth` works on: what
  `dataset_metadata.inventory` lists of its attrs and the `obs` of its table, and its elements."""
  store, obs, slot = dataset_metadata.read(sdata)
  # the version of the format that spatialdata writes, not dataset metadata
  store = {key: value for key, value in store.items() if key != "spatialdata_attrs"}
  table = sdata.tables[TABLE]
  region = table.uns[TableModel.ATTRS_KEY]["region"]
  return {
    **dataset_metadata.inventory(store, obs, slot),
    "images": list(sdata.images),
    "labels": list(sdata.labels),
    "points": {name: list(points.columns) for name, points in sdata.points.items()},
    "shapes": list(sdata.shapes),
    "table": {
      "obs_columns": list(obs.columns),
      "regions": [region] if isinstance(region, str) else list(region),
      "n_cell_types": _n_annotations(obs, "cell_type"),
      "n_cell_type_ontology_terms": _n_annotations(obs, "cell_type_ontology_term_id"),
      "n_spatial_domains": _n_annotations(obs, "spatial_domain"),
      "n_obs": table.n_obs,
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


def raise_problems(problems, header):
  """Raise a `ValueError` with `header` and one line per problem, when there are any."""
  if problems:
    raise ValueError("\n".join([header, *[f"  - {problem}" for problem in problems]]))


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
  raise_problems(problems, header)
