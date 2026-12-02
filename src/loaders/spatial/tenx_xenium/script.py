import json
import sys
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd
from spatialdata.models import PointsModel
from spatialdata.transformations import get_transformation
from spatialdata_io import xenium

## VIASH START
par = {
  "input": "Xenium_V1_Human_Ovary_tiny_outs.zip",
  "dataset_id": "tenx_xenium_ovary_tiny",
  "dataset_name": "Xenium human ovary (tiny)",
  "dataset_url": "https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/resources/xenium-example-data",
  "dataset_reference": None,
  "dataset_summary": "A small Xenium dataset.",
  "dataset_description": "A small Xenium dataset.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "10x Xenium",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "ovary",
  "tissue_ontology_term_id": "UBERON:0000992",
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE

# the images of a Xenium output, in order of preference; only one is kept
IMAGES = ["morphology_mip", "morphology_focus"]
GENE_EXPRESSION = "Gene Expression"
CELL_ID = "cell_id"
SPECS = "experiment.xenium"

# the cell id of transcripts that are not assigned to a cell: "-1" before Xenium Onboard Analysis 1.3.0, whose cell ids
# are integers, "UNASSIGNED" from 1.3.0 on
UNASSIGNED = ["UNASSIGNED", "-1"]

# the files of a Xenium output that `spatialdata_io.xenium` 0.7.1 reads with the arguments below:
# the morphology images are files before Xenium Onboard Analysis 2.0.0, one file per channel in
# `morphology_focus/` from 2.0.0 on
READER_FILES = {
  SPECS, "cells.zarr.zip", "cells.parquet", "cell_feature_matrix.h5", "cell_boundaries.parquet",
  "nucleus_boundaries.parquet", "transcripts.parquet", "morphology_mip.ome.tif", "morphology_focus.ome.tif",
}
READER_DIRS = {"morphology_focus"}


def check_members(zf, directory):
  """Refuse an archive with members that would be extracted outside `directory`."""
  root = directory.resolve()
  for member in zf.namelist():
    target = (root / member).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")


def find_specs(names, where):
  """The one experiment.xenium among `names`, which marks the directory of the Xenium output."""
  specs = sorted(name for name in names if PurePosixPath(name).name == SPECS)
  if len(specs) != 1:
    raise ValueError(f"Expected one {SPECS} in '{where}', found {len(specs)}: {specs[:5]}")
  return specs[0]


def read_by_reader(member, prefix):
  """Whether the reader reads `member` of an archive whose Xenium output is in the directory `prefix`."""
  parts = PurePosixPath(member.filename).parts
  if member.is_dir() or parts[: len(prefix)] != prefix:
    return False
  parts = parts[len(prefix):]
  return (len(parts) == 1 and parts[0] in READER_FILES) or (len(parts) == 2 and parts[0] in READER_DIRS)


def extract(archive, directory):
  """Extract the files of `archive` that the reader reads into `directory`, return the Xenium output directory."""
  with zipfile.ZipFile(archive) as zf:
    check_members(zf, directory)
    prefix = PurePosixPath(find_specs(zf.namelist(), archive)).parent.parts
    members = [member for member in zf.infolist() if read_by_reader(member, prefix)]
    total = sum(member.file_size for member in zf.infolist())
    size = sum(member.file_size for member in members)
    print(
      f">> Extracting {len(members)} of {len(zf.infolist())} archive members "
      f"({size / 1e6:.1f} of {total / 1e6:.1f} MB) to '{directory}':",
      flush=True,
    )
    for member in members:
      print(f"     {member.filename}", flush=True)
      zf.extract(member, directory)
  return directory.joinpath(*prefix)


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
  """The cell centroids lie in the bounding box of their cell's polygon, in the intrinsic units of the polygons."""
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
  """Spec types for the transcripts, and their cell ids as strings that join on the table's obs names, missing for
  transcripts that are not assigned to a cell."""
  transformations = get_transformation(points, get_all=True)
  if "transcript_id" in points.columns and points["transcript_id"].max().compute() > np.iinfo(np.int64).max:
    raise ValueError("transcript_id does not fit in a long")
  types = {
    "x": "float64", "y": "float64", "z": "float64", "qv": "float64",
    "overlaps_nucleus": "bool", "transcript_id": "int64", CELL_ID: "string",
  }
  df = points.astype({key: value for key, value in types.items() if key in points.columns})

  # the vendor marks transcripts that are not assigned to a cell, which become missing
  counts = df[CELL_ID].value_counts(dropna=False).compute()
  markers = [value for value in UNASSIGNED if value in counts.index]
  unknown = sorted(value for value in counts.index.dropna() if value not in table.obs_names and value not in markers)
  if unknown:
    raise ValueError(
      f"Transcripts are assigned to {spatialdata_utils.count(len(unknown), 'cell')} not in the table: {unknown[:5]}"
    )
  print(
    f">> Transcripts not assigned to a cell have cell_id {markers} ({counts[markers].sum()} transcripts), "
    f"which becomes missing; {counts[counts.index.isna()].sum()} were missing already",
    flush=True,
  )
  df[CELL_ID] = df[CELL_ID].mask(df[CELL_ID].isin(markers))

  axes = [axis for axis in ["x", "y", "z"] if axis in df.columns]
  points = PointsModel.parse(
    df,
    coordinates={axis: axis for axis in axes},
    feature_key="feature_name",
    instance_key=CELL_ID,
    transformations=transformations,
    # for a dask frame this only skips the check that the index is sorted, it keeps the order of the rows
    sort=True,
  )

  # the parser adds the other columns in the order of a set, which differs between runs
  first = [*axes, "feature_name", CELL_ID]
  return points[[*first, *sorted(set(points.columns) - set(first))]]


# extract next to the output, on the same volume, and only what the reader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=output.parent, prefix=".xenium_") as temp_dir:
  source = Path(par["input"])
  if source.is_dir():
    xenium_dir = Path(find_specs([str(path) for path in source.rglob(SPECS)], source)).parent
  elif zipfile.is_zipfile(source):
    xenium_dir = extract(source, Path(temp_dir))
  else:
    raise ValueError(f"Expected a Xenium output zip or a directory with {SPECS}, got '{source}'")
  print(f">> Reading the Xenium output in '{xenium_dir}'", flush=True)

  with open(xenium_dir / SPECS) as f:
    experiment = json.load(f)
  print(f">> Xenium analysis software version: {experiment.get('analysis_sw_version')}", flush=True)

  sdata = xenium(
    xenium_dir,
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

  # the segmentation and assignment are not ground truth, so `validate_dataset` refuses a dataset with nothing else
  spatialdata_utils.check_store(sdata, "The store is inconsistent:", require_ground_truth=False)

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, output)

print(">> Done", flush=True)
