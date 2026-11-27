import subprocess
import sys
from pathlib import Path

import numpy as np
import spatialdata as sd
from spatialdata.models import PointsModel
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/processors/crop_spatial/crop_spatial",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# boxes inside the extent of each store, with x and y ranges of different size and offset
BOXES = {
  "imaging": {"min_x": 100, "max_x": 300, "min_y": 150, "max_y": 250},
  "spots": {"min_x": 50, "max_x": 250, "min_y": 100, "max_y": 200},
  "cells": {"min_x": 100, "max_x": 600, "min_y": 200, "max_y": 450},
}


def write_store(sdata, name):
  path = temp_dir / f"{name}.spatialdata.zarr"
  spatialdata_utils.write(sdata, path)
  return path


def crop(input, output, box):
  args = [meta["executable"], "--input", str(input), "--output", str(output)]
  for key, value in box.items():
    args += [f"--{key}", str(value)]
  return subprocess.run(args, capture_output=True, text=True)


def inside(coords, box):
  x, y = coords[:, 0], coords[:, 1]
  return (x >= box["min_x"]) & (x <= box["max_x"]) & (y >= box["min_y"]) & (y <= box["max_y"])


def element_names(sdata):
  return {kind: sorted(getattr(sdata, kind)) for kind in ["images", "labels", "points", "shapes", "tables"]}


def instances(sdata, region):
  """The instance ids of the element `region`: the index of a shapes element, the nonzero labels of a labels element."""
  if region in sdata.shapes:
    return set(sdata.shapes[region].index)
  labels = np.asarray(sdata.labels[region]["scale0"]["image"])
  return set(np.unique(labels[labels > 0]).tolist())


def files(path):
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


for make in [spatialdata_test_data.imaging, spatialdata_test_data.spots, spatialdata_test_data.cells]:
  name, box = make.__name__, BOXES[make.__name__]
  input = write_store(make(), name)
  output = temp_dir / f"{name}_crop.spatialdata.zarr"

  print(f">> Cropping {name}", flush=True)
  out = crop(input, output, box)
  assert out.returncode == 0, out.stdout + out.stderr
  sdata_in, sdata_out = sd.read_zarr(input), sd.read_zarr(output)

  print(">> The crop is a consistent store with the same elements", flush=True)
  problems = spatial_ground_truth.check(spatialdata_utils.inventory(sdata_out))
  assert problems == [], problems
  assert element_names(sdata_out) == element_names(sdata_in), (element_names(sdata_out), element_names(sdata_in))

  print(">> The table keeps the observations inside the box", flush=True)
  table_in, table_out = sdata_in.tables["table"], sdata_out.tables["table"]
  assert 0 < table_out.n_obs < table_in.n_obs, (table_out.n_obs, table_in.n_obs)
  assert inside(table_out.obsm["spatial"], box).all()
  expected = table_in.obs_names[inside(table_in.obsm["spatial"], box)]
  assert list(table_out.obs_names) == list(expected)
  assert np.array_equal(table_out.obsm["spatial"], table_in[expected].obsm["spatial"])

  print(">> The annotated element keeps the instances of the table", flush=True)
  attrs = table_out.uns["spatialdata_attrs"]
  region = attrs["region"]
  kept = instances(sdata_out, region)
  assert len(kept) == table_out.n_obs, (len(kept), table_out.n_obs)
  assert kept == set(table_out.obs[attrs["instance_key"]].tolist())

  print(">> attrs are kept and the dataset id gets a suffix", flush=True)
  assert sdata_out.attrs["dataset_id"] == sdata_in.attrs["dataset_id"] + "_crop"
  assert {**sdata_out.attrs, "dataset_id": sdata_in.attrs["dataset_id"]} == sdata_in.attrs

  if name == "imaging":
    print(">> Transcripts are cropped on the right axes", flush=True)
    transcripts_in = sdata_in.points["transcripts"].compute()
    transcripts_out = sdata_out.points["transcripts"].compute()
    assert len(transcripts_out) > 0
    assert inside(transcripts_out[["x", "y"]].to_numpy(), box).all()
    assert len(transcripts_out) == inside(transcripts_in[["x", "y"]].to_numpy(), box).sum()
    assert len(transcripts_out) < len(transcripts_in)

    print(">> Rasters are cropped and stay in place in global", flush=True)
    rows, cols = slice(box["min_y"], box["max_y"]), slice(box["min_x"], box["max_x"])
    for kind, raster in [("images", "image"), ("labels", "nucleus_labels")]:
      element_in, element_out = getattr(sdata_in, kind)[raster], getattr(sdata_out, kind)[raster]
      pixels_in = np.asarray(element_in["scale0"]["image"])[..., rows, cols]
      pixels_out = np.asarray(element_out["scale0"]["image"])
      assert np.array_equal(pixels_out, pixels_in), (pixels_out.shape, pixels_in.shape)
      affine = get_transformation(element_out, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
      assert np.allclose(affine, [[1, 0, box["min_x"]], [0, 1, box["min_y"]], [0, 0, 1]]), affine

    print(">> The annotated labels lose the cells outside the box", flush=True)
    labels_in = np.asarray(sdata_in.labels["cell_labels"]["scale0"]["image"])[rows, cols]
    labels_out = np.asarray(sdata_out.labels["cell_labels"]["scale0"]["image"])
    assert np.array_equal(labels_out, np.where(np.isin(labels_in, list(kept)), labels_in, 0))

  print(">> Cropping twice gives identical stores", flush=True)
  again = temp_dir / f"{name}_crop_again.spatialdata.zarr"
  out = crop(input, again, box)
  assert out.returncode == 0, out.stdout + out.stderr
  files_out, files_again = files(output), files(again)
  assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
  different = [file for file in files_out if files_out[file] != files_again[file]]
  assert different == [], different

input = temp_dir / "imaging.spatialdata.zarr"

print(">> A box outside the data fails", flush=True)
out = crop(input, temp_dir / "outside.spatialdata.zarr", {"min_x": 1000, "max_x": 1100, "min_y": 1000, "max_y": 1200})
assert out.returncode != 0
assert "empty table" in out.stderr, out.stdout + out.stderr

print(">> An empty box fails", flush=True)
for box in [
  {"min_x": 300, "max_x": 100, "min_y": 150, "max_y": 250},
  {"min_x": 100, "max_x": 300, "min_y": 250, "max_y": 250},
]:
  out = crop(input, temp_dir / "empty_box.spatialdata.zarr", box)
  assert out.returncode != 0
  assert "must be smaller than" in out.stderr, out.stdout + out.stderr

print(">> A crop that removes what a provenance key describes fails", flush=True)
sdata = spatialdata_test_data.imaging()
transcripts = sdata.points["transcripts"].compute()
transcripts = transcripts[transcripts["x"] < 50].reset_index(drop=True)
sdata.points["transcripts"] = PointsModel.parse(transcripts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name")
out = crop(write_store(sdata, "transcripts_left"), temp_dir / "no_transcripts.spatialdata.zarr", BOXES["imaging"])
assert out.returncode != 0
assert "transcript_assignment_source" in out.stderr, out.stdout + out.stderr

print(">> All tests passed", flush=True)
