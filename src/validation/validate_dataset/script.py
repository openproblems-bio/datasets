import sys

import yaml
from openproblems.project.component_tests.run_and_check_output import check_format

## VIASH START
par = {
  "input_raw": "resources_test/common/cxg_mouse_pancreas_atlas/raw.anndata.zarr",
  "input_dataset": "resources_test/common/cxg_mouse_pancreas_atlas/dataset.anndata.zarr",
}
meta = {
  "config": "target/executable/validation/validate_dataset/.config.vsh.yaml",
  "resources_dir": "src/utils",
}
## VIASH END

# read the file formats from the built config, in which viash has resolved the merges
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arguments = [
  arg
  for group in config.get("argument_groups", [])
  for arg in group["arguments"]
]

# check every input that was passed
inputs = [arg for arg in arguments if par.get(arg["name"].lstrip("-")) is not None]
assert inputs, "Pass at least one of " + ", ".join(arg["name"] for arg in arguments)


def check_ground_truth(path):
  """Problems with the ground truth a spatial dataset declares, one message each."""
  # only spatial inputs need spatialdata, so the other inputs don't pay for importing it
  import spatialdata as sd

  sys.path.append(meta["resources_dir"])
  import spatial_ground_truth
  import spatialdata_utils

  sdata = sd.read_zarr(path)
  if spatial_ground_truth.TABLE not in sdata.tables:
    return [f"the store has no table '{spatial_ground_truth.TABLE}'"]
  return spatial_ground_truth.check(spatialdata_utils.inventory(sdata))


for arg in inputs:
  clean_name = arg["name"].lstrip("-")
  print(f">> Checking {clean_name} against '{arg['label']}'", flush=True)
  check_format({**arg, "clean_name": clean_name, "value": par[clean_name]})

  if arg.get("info", {}).get("format", {}).get("type") == "spatialdata_zarr":
    print(f">> Checking the ground truth of {clean_name}", flush=True)
    messages = check_ground_truth(par[clean_name])
    if messages:
      header = f"File '{par[clean_name]}' ({clean_name}) has inconsistent ground truth:"
      sys.exit("\n".join([header, *[f"  {message}" for message in messages]]))

print(">> All inputs match their format", flush=True)
