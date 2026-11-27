import sys

import dask.array as da
import numpy as np
import spatialdata as sd
from spatialdata.models import TableModel
from xarray import DataTree

### VIASH START
par = {
  "input": "resources_test/common/mouse_brain_xenium/raw.spatialdata.zarr",
  "output": "crop.spatialdata.zarr",
  "min_x": 1000.0,
  "max_x": 1500.0,
  "min_y": 1000.0,
  "max_y": 1400.0,
}
meta = {
  "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from spatial_ground_truth import COORDINATE_SYSTEM, TABLE, check
from spatialdata_utils import inventory, write

for axis in ["x", "y"]:
  if par[f"min_{axis}"] >= par[f"max_{axis}"]:
    raise ValueError(f"min_{axis} ({par[f'min_{axis}']}) must be smaller than max_{axis} ({par[f'max_{axis}']})")


def inside(coords):
  """Whether each of `coords` (an n x 2 array of x, y) lies inside the box."""
  x, y = coords[:, 0], coords[:, 1]
  return (x >= par["min_x"]) & (x <= par["max_x"]) & (y >= par["min_y"]) & (y <= par["max_y"])


def keep_labels(labels, instances):
  """`labels` with every label that is not in `instances` set to background, at every scale."""

  def mask(array):
    keep = da.isin(array.data, instances)
    return array.copy(data=da.where(keep, array.data, np.zeros((), dtype=array.dtype)))

  if isinstance(labels, DataTree):
    return DataTree.from_dict({
      scale: labels[scale].ds.assign(image=mask(labels[scale]["image"])) for scale in labels.children
    })
  return mask(labels)


print(">> Reading input", flush=True)
sdata = sd.read_zarr(par["input"])
print(sdata, flush=True)

print(
  f">> Cropping to x in [{par['min_x']}, {par['max_x']}] and y in [{par['min_y']}, {par['max_y']}] of '{COORDINATE_SYSTEM}'",
  flush=True,
)
cropped = sdata.query.bounding_box(
  axes=["x", "y"],
  min_coordinate=[par["min_x"], par["min_y"]],
  max_coordinate=[par["max_x"], par["max_y"]],
  target_coordinate_system=COORDINATE_SYSTEM,
  filter_table=True,
)

# the query keeps the shapes that intersect the box, in the order of a spatial index
for name, shapes in cropped.shapes.items():
  order = np.argsort(sdata.shapes[name].index.get_indexer(shapes.index))
  cropped.shapes[name] = shapes.iloc[order]

for name, points in list(cropped.points.items()):
  if len(points) == 0:
    print(f">> Dropping '{name}', which is empty after the crop", flush=True)
    del cropped.points[name]

# the query keeps the labels and shapes that overlap with the box, also those of observations
# whose coordinates lie outside it; keep only the observations inside the box, in the table and
# in the element it annotates (the query drops the table when none of its instances remain)
print(">> Keeping the observations inside the box", flush=True)
table = cropped.tables[TABLE] if TABLE in cropped.tables else None
if table is not None:
  table = table[inside(table.obsm["spatial"])].copy()
if table is None or table.n_obs == 0:
  raise ValueError("Cropping leaves an empty table, choose a box that overlaps with the observations")
cropped.tables[TABLE] = table

attrs = table.uns[TableModel.ATTRS_KEY]
region, instances = attrs["region"], table.obs[attrs["instance_key"]].to_numpy()
if region in cropped.shapes:
  shapes = cropped.shapes[region]
  cropped.shapes[region] = shapes[shapes.index.isin(instances)]
else:
  cropped.labels[region] = keep_labels(cropped.labels[region], instances)

print(">> Updating dataset_id", flush=True)
cropped.attrs = {**sdata.attrs, "dataset_id": sdata.attrs["dataset_id"] + "_crop"}

problems = check(inventory(cropped))
if problems:
  raise ValueError("Cropping leaves an inconsistent dataset:\n" + "\n".join(f"  - {problem}" for problem in problems))

print(cropped, flush=True)

print(f">> Writing output to '{par['output']}'", flush=True)
write(cropped, par["output"])
