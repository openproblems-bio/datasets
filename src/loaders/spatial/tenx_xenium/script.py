import json
import shutil
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from spatialdata.models import PointsModel
from spatialdata.transformations import get_transformation
from spatialdata_io import xenium

## VIASH START
par = {
  "input": "https://cf.10xgenomics.com/samples/xenium/4.0.0/Xenium_V1_Human_Ovary_tiny/Xenium_V1_Human_Ovary_tiny_outs.zip",
  "dataset_id": "tenx_xenium_ovary_tiny",
  "dataset_name": "Xenium human ovary (tiny)",
  "dataset_url": "https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/resources/xenium-example-data",
  "dataset_reference": None,
  "dataset_summary": "A small Xenium dataset.",
  "dataset_description": "A small Xenium dataset.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "Xenium",
  "assay_ontology_term_id": "EFO:0022857",
  "tissue": "ovary",
  "tissue_ontology_term_id": "UBERON:0000992",
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE, check

# the images of a Xenium output, in order of preference; only one is kept
IMAGES = ["morphology_mip", "morphology_focus"]
GENE_EXPRESSION = "Gene Expression"
CELL_ID = "cell_id"


def download(url, directory):
  path = directory / url.rstrip("/").split("/")[-1]
  print(f">> Downloading '{url}' to '{path}'", flush=True)
  request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; generic-client)"})
  with urllib.request.urlopen(request) as response, open(path, "wb") as f:
    shutil.copyfileobj(response, f, length=16 * 1024 * 1024)
  return path


def extract(archive, directory):
  """Extract `archive` into `directory`, refusing members that would end up outside it."""
  print(f">> Extracting '{archive}' to '{directory}'", flush=True)
  root = directory.resolve()
  with zipfile.ZipFile(archive) as zf:
    for member in zf.namelist():
      target = (root / member).resolve()
      if target != root and root not in target.parents:
        raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")
    zf.extractall(root)
  return root


def find_output_dir(directory):
  """The directory of the Xenium output, which may be nested in an extracted archive."""
  matches = sorted(Path(directory).rglob("experiment.xenium"))
  if not matches:
    raise ValueError(f"No experiment.xenium found in '{directory}'")
  return matches[0].parent


def to_global_coords(element, coords):
  """`coords` (an n x 2 array of x, y in the intrinsic units of `element`) in `global`."""
  affine = get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
  return coords @ affine[:2, :2].T + affine[:2, 2]


def keep_one_image(sdata):
  name = next((name for name in IMAGES if name in sdata.images), None)
  if name is None:
    raise ValueError(f"The Xenium output has none of the images {', '.join(IMAGES)}")
  image = sdata.images[name]
  for other in list(sdata.images):
    del sdata.images[other]
  sdata.images["image"] = image
  channels = image["scale0"]["image"].coords["c"].values.tolist()
  print(f">> Keeping '{name}' as 'image', with channels {channels}", flush=True)


def cell_ids_as_strings(sdata, table):
  """Xenium Onboard Analysis 1.0.x has integer cell ids, later versions strings: make them strings everywhere."""
  table.obs[CELL_ID] = table.obs[CELL_ID].astype(str)
  table.obs_names = table.obs[CELL_ID].to_numpy()
  for name in ["cell_boundaries", "nucleus_boundaries"]:
    if name not in sdata.shapes:
      continue
    shapes = sdata.shapes[name]
    if CELL_ID in shapes.columns:
      shapes[CELL_ID] = shapes[CELL_ID].astype(str)
    if shapes.index.name == CELL_ID:
      shapes.index = shapes.index.astype(str)


def gene_expression_only(table):
  counts = table.var["feature_types"].value_counts()
  print(f">> Features by type: {counts.to_dict()}", flush=True)
  return table[:, table.var["feature_types"] == GENE_EXPRESSION].copy()


def check_centroid_units(table, boundaries):
  """The cell centroids lie in their cell's polygon, in the intrinsic units of the polygons."""
  shared = table.obs_names.intersection(boundaries.index)
  if len(shared) == 0:
    raise ValueError("The cell ids of the table and of cell_boundaries do not overlap")
  bounds = boundaries.geometry.loc[shared].bounds.to_numpy()
  coords = table[shared].obsm["spatial"]
  tolerance = 1.0
  inside = (
    (coords[:, 0] >= bounds[:, 0] - tolerance) & (coords[:, 0] <= bounds[:, 2] + tolerance)
    & (coords[:, 1] >= bounds[:, 1] - tolerance) & (coords[:, 1] <= bounds[:, 3] + tolerance)
  )
  print(f">> {inside.mean():.2%} of {len(shared)} cell centroids lie in the bounding box of their polygon", flush=True)
  if inside.mean() < 0.99:
    raise ValueError("The cell centroids of the table are not in the units of cell_boundaries")


def make_table(sdata, experiment):
  table = sdata.tables[TABLE]
  attrs = table.uns["spatialdata_attrs"]
  print(f">> The reader links the table to '{attrs['region']}' by '{attrs['instance_key']}'", flush=True)
  cell_ids_as_strings(sdata, table)

  # only genes: control probes, codewords and blanks are kept in the transcripts
  table = gene_expression_only(table)

  # the counts in layers, the gene ids as the index
  counts = table.X
  if not np.array_equal(counts.data, np.round(counts.data)):
    raise ValueError("The cell feature matrix has non-integer counts")
  table.layers["counts"] = counts.astype(np.int32)
  table.X = None
  feature_id = table.var["gene_ids"].astype(str).to_numpy()
  table.var = pd.DataFrame({"feature_id": feature_id, "feature_name": table.var_names.astype(str)}, index=feature_id)

  # centroids are in micrometers, like the polygons: give them the polygons' transformation to global
  boundaries = sdata.shapes["cell_boundaries"]
  check_centroid_units(table, boundaries)
  table.obsm["spatial"] = to_global_coords(boundaries, np.asarray(table.obsm["spatial"], dtype=float))

  spatialdata_utils.add_obs_constants(table, par)
  if experiment.get("analysis_sw_version"):
    table.uns["xenium_analysis_sw_version"] = experiment["analysis_sw_version"]

  # the reader links the table to the cell labels by their integer label when it knows them
  # (version 1.3.0 and later); without that mapping, the polygons are linked by cell id
  if attrs["region"] == "cell_labels" and attrs["instance_key"] == "cell_labels":
    region, instance_key = "cell_labels", "cell_labels"
  else:
    region, instance_key = "cell_boundaries", CELL_ID
  del table.uns["spatialdata_attrs"]
  print(f">> Linking the table to '{region}' by '{instance_key}'", flush=True)
  return spatialdata_utils.annotate(table, region, instance_key=instance_key)


def make_transcripts(points, table):
  """Spec types for the transcripts, and their cell ids as strings that join on the table's obs names."""
  transformations = get_transformation(points, get_all=True)
  if "transcript_id" in points.columns and points["transcript_id"].max().compute() > np.iinfo(np.int64).max:
    raise ValueError("transcript_id does not fit in a long")
  types = {
    "x": "float64", "y": "float64", "z": "float64", "qv": "float64",
    "overlaps_nucleus": "bool", "transcript_id": "int64", CELL_ID: "string",
  }
  df = points.astype({key: value for key, value in types.items() if key in points.columns})
  points = PointsModel.parse(
    df,
    coordinates={axis: axis for axis in ["x", "y", "z"] if axis in df.columns},
    feature_key="feature_name",
    instance_key=CELL_ID,
    transformations=transformations,
  )

  # a transcript is assigned to a cell of the table, or carries the reader's marker for "unassigned"
  values = points[CELL_ID].unique().compute()
  unknown = sorted(set(values.dropna()) - set(table.obs_names))
  print(f">> Transcripts of unassigned cells have cell_id {unknown}", flush=True)
  if len(unknown) > 1:
    raise ValueError(f"Transcripts are assigned to {len(unknown)} cells that are not in the table: {unknown[:5]}")
  return points


print(">> Reading the Xenium output", flush=True)
with tempfile.TemporaryDirectory(dir=meta["temp_dir"]) as temp_dir:
  temp_dir = Path(temp_dir)
  input = par["input"]
  if input.startswith(("http://", "https://")):
    input = download(input, temp_dir)
  input = Path(input)
  if zipfile.is_zipfile(input):
    extracted = extract(input, temp_dir / "extracted")
    # a downloaded archive is not needed once it is extracted
    if input.parent == temp_dir:
      input.unlink()
    input = extracted
  input = find_output_dir(input)

  with open(input / "experiment.xenium") as f:
    experiment = json.load(f)
  print(f">> Xenium analysis software version: {experiment.get('analysis_sw_version')}", flush=True)

  sdata = xenium(
    input,
    cells_boundaries=True,
    nucleus_boundaries=True,
    cells_as_circles=False,
    cells_labels=True,
    nucleus_labels=True,
    transcripts=True,
    morphology_mip=True,
    morphology_focus=True,
    aligned_images=False,
    gex_only=False,
  )
  print(sdata, flush=True)

  # one image, named as in the spec
  keep_one_image(sdata)

  print(">> Making the table", flush=True)
  sdata.tables[TABLE] = make_table(sdata, experiment)

  print(">> Making the transcripts", flush=True)
  sdata.points["transcripts"] = make_transcripts(sdata.points["transcripts"], sdata.tables[TABLE])

  # every element in global only
  spatialdata_utils.to_global(sdata)

  # global is in pixels of the image, the polygons and transcripts are scaled from micrometers to it
  micrometers_per_unit = experiment["pixel_size"]
  scale = get_transformation(sdata.shapes["cell_boundaries"], "global").to_affine_matrix(("x", "y"), ("x", "y"))
  if not np.allclose(np.diag(scale)[:2], 1 / micrometers_per_unit):
    raise ValueError(f"cell_boundaries are not scaled by 1 / pixel_size ({micrometers_per_unit}) to global: {scale}")

  sdata.attrs = spatialdata_utils.dataset_attrs(
    par,
    segmentation_source="vendor",
    transcript_assignment_source="vendor",
    micrometers_per_unit=micrometers_per_unit,
  )

  problems = check(spatialdata_utils.inventory(sdata))
  if problems:
    raise ValueError("The store is inconsistent:\n" + "\n".join(f"  - {problem}" for problem in problems))

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, par["output"])

print(">> Done", flush=True)
