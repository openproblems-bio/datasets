import shutil
import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import spatialdata as sd
from spatialdata.models import TableModel

### VIASH START
par = {
  "input_raw": "resources_test/common/mouse_brain_xenium/raw.spatialdata.zarr",
  "input_table": "table.anndata.zarr",
  "output": "dataset.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from spatial_ground_truth import TABLE
from spatialdata_utils import read_table

TABLE_KEYS = ["region", "region_key", "instance_key"]

print(">> Reading the raw and the processed table", flush=True)
raw = read_table(par["input_raw"], TABLE)
table = ad.read_zarr(par["input_table"])
print(table, flush=True)

attrs = table.uns.get(TableModel.ATTRS_KEY)
if attrs is None:
  raise ValueError(f"The processed table has no uns['{TableModel.ATTRS_KEY}']")
# a list of regions comes back as an array
if isinstance(attrs.get("region"), np.ndarray):
  attrs["region"] = attrs["region"].tolist()
for key in TABLE_KEYS:
  if attrs.get(key) != raw.uns[TableModel.ATTRS_KEY].get(key):
    raise ValueError(
      f"The {key} of the processed table ({attrs.get(key)!r}) differs from the raw table's "
      f"({raw.uns[TableModel.ATTRS_KEY].get(key)!r})"
    )
if not table.obs_names.equals(raw.obs_names):
  missing, extra = raw.obs_names.difference(table.obs_names), table.obs_names.difference(raw.obs_names)
  if len(missing) == 0 and len(extra) == 0 and len(table.obs_names) == len(raw.obs_names):
    raise ValueError("The obs names of the processed table are those of the raw table in a different order")
  raise ValueError(
    f"The obs names of the processed table differ from the raw table's: {len(missing)} missing, {len(extra)} extra, "
    f"{table.n_obs} instead of {raw.n_obs} observations"
  )

print(">> Copying the raw store", flush=True)
output = Path(par["output"])
if output.exists():
  shutil.rmtree(output)
# nextflow stages the input as a symlink to the store, copy what it points to
shutil.copytree(Path(par["input_raw"]).resolve(), output)

print(f">> Replacing table '{TABLE}'", flush=True)
# only the tables are read, the other elements stay on disk as they are
sdata = sd.read_zarr(output, selection=("tables",))
sdata.delete_element_from_disk(TABLE)
with warnings.catch_warnings():
  # the annotated element is on disk, it just isn't read
  warnings.filterwarnings("ignore", message="The table is annotating", category=UserWarning)
  sdata.tables[TABLE] = table
sdata.write_element(TABLE)
# deleting and writing an element already refresh the consolidated metadata, but only when the raw store has it
sdata.write_consolidated_metadata()
