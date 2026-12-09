import sys

import numpy as np
import scipy.sparse as sp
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


sys.path.append(meta["resources_dir"])

# values of a matrix that are read at a time, so that a large layer is not copied as a whole
CHUNK_SIZE = 10_000_000


def not_counts(matrix):
  """Up to five of the distinct values of `matrix` that are not non-negative whole numbers, from the first chunk of
  its stored values that has any; none when it holds counts, whatever its dtype."""
  values = matrix.data if sp.issparse(matrix) else np.asarray(matrix).reshape(-1)
  if values.dtype == np.bool_:
    return []
  for start in range(0, len(values), CHUNK_SIZE):
    chunk = values[start:start + CHUNK_SIZE]
    if np.issubdtype(chunk.dtype, np.integer):
      wrong = chunk < 0
    else:
      wrong = ~np.isfinite(chunk) | (chunk < 0) | (chunk != np.floor(chunk))
    if wrong.any():
      return np.unique(chunk[wrong])[:5].tolist()
  return []


def counts_problems(layers):
  """Problems with the `counts` layer of each of `layers`, which maps where a set of layers is to the layers."""
  problems = []
  for where, slot in layers.items():
    if "counts" not in slot:
      continue
    wrong = not_counts(slot["counts"])
    if wrong:
      problems.append(
        f"{where}layers['counts'] holds values that are not counts (non-negative whole numbers), such as "
        + ", ".join(map(repr, wrong))
      )
  return problems


def raise_problems(problems, header):
  if problems:
    raise ValueError("\n".join([header, *[f"  - {problem}" for problem in problems]]))


def check_contents(path, format_type, header):
  """Fail with `header` and the problems with the contents of a store, one line each: counts that are not counts, and
  the problems with its dataset metadata (and, for a spatial dataset, its ground truth)."""
  if format_type == "spatialdata_zarr":
    # only spatial inputs need spatialdata, so the other inputs don't pay for importing it
    import spatialdata as sd
    import spatialdata_utils

    sdata = sd.read_zarr(path)
    table = sdata.tables.get("table")
    problems = counts_problems({"tables['table'].": table.layers} if table is not None else {})
    try:
      # the ground truth checks include those of the dataset metadata
      spatialdata_utils.check_store(sdata, header)
    except ValueError as error:
      raise ValueError("\n".join([str(error), *[f"  - {problem}" for problem in problems]])) from None
    raise_problems(problems, header)
    return

  import dataset_metadata

  if format_type == "mudata_zarr":
    import mudata as md
    obj = md.read_zarr(path)
    layers = {f".mod['{name}'].": mod.layers for name, mod in obj.mod.items()}
  else:
    import anndata as ad
    obj = ad.read_zarr(path)
    layers = {"": obj.layers}
  raise_problems(
    [*counts_problems(layers), *dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(obj)))],
    header,
  )


# run every check, so that one run lists all the problems of a dataset rather than the first
n_failed = 0
for arg in inputs:
  clean_name = arg["name"].lstrip("-")
  path = par[clean_name]
  format_type = arg.get("info", {}).get("format", {}).get("type")
  print(f">> Checking the format of {clean_name} against '{arg['label']}'", flush=True)
  try:
    check_format({**arg, "clean_name": clean_name, "value": path})
    format_error = None
  except AssertionError as error:
    format_error = error
    n_failed += 1
    print(error, file=sys.stderr, flush=True)

  print(f">> Checking the contents of {clean_name}", flush=True)
  try:
    checks = "ground truth checks" if format_type == "spatialdata_zarr" else "checks of its contents"
    check_contents(path, format_type, f"File '{path}' ({clean_name}) does not pass the {checks}:")
  except ValueError as error:
    n_failed += 1
    print(error, file=sys.stderr, flush=True)
  except Exception as error:
    # a store with the wrong format can break the checks of its contents
    if format_error is None:
      raise
    print(f"Could not check the contents of '{path}' ({clean_name}): {error!r}", file=sys.stderr, flush=True)

if n_failed:
  sys.exit(f"{n_failed} check(s) failed")

print(">> All inputs match their format", flush=True)
