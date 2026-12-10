import json
import sys
import tarfile
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any, NamedTuple

import dask
import numpy as np
import pandas as pd
from packaging.version import Version
from spatialdata_io import xenium
# the version that `xenium` takes to decide which images to read
from spatialdata_io.readers.xenium import _parse_version_of_xenium_analyzer

## VIASH START
par = {
  "input": "Xenium_V1_Human_Ovary_tiny_outs.zip",
  "input_annotations": "annotations.csv.gz",
  "cell_id_column": "cell_id",
  "cell_type_column": "final_CT",
  "cell_type_missing": ["Low quality"],
  "obs_columns": None,
  "annotation_columns": ["final_lineage"],
  "annotation_columns_source": ["author"],
  "annotation_columns_method": ["manual"],
  "annotation_columns_source_description": ["The authors grouped the cell types into lineages."],
  "cell_type_source": "author",
  "cell_type_method": "both",
  "cell_type_source_description": "The authors clustered the cells and labelled the clusters using marker genes.",
  "counts_source": "vendor",
  "counts_source_description": "Counted by Xenium Onboard Analysis 4.0.0.",
  "image_source": None,
  "image_source_description": None,
  "transcripts_source": None,
  "transcripts_source_description": None,
  "nucleus_segmentation_source": None,
  "nucleus_segmentation_method": None,
  "nucleus_segmentation_source_description": None,
  "cell_segmentation_source": None,
  "cell_segmentation_method": None,
  "cell_segmentation_source_description": None,
  "transcript_assignment_source": None,
  "transcript_assignment_method": None,
  "transcript_assignment_source_description": None,
  "dataset_id": "tenx_xenium_ovary_tiny",
  "dataset_name": "Xenium human ovary (tiny)",
  "dataset_summary": "A small Xenium dataset.",
  "dataset_description": "A small Xenium dataset.",
  "dataset_url": "https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/resources/xenium-example-data",
  "dataset_reference": None,
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "open",
  "dataset_genome_reference": "not_applicable",
  "dataset_gene_annotation": "GENCODE v32",
  "dataset_gene_panel": "Xenium Prime 5K Human Pan Tissue & Pathways Panel",
  "dataset_cell_filtering": "unfiltered",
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
import dataset_metadata
import spatialdata_utils
from dataset_metadata import is_label
from spatial_ground_truth import ITEMS, TABLE, check, present_items

# the images of a Xenium output, in order of preference; only one is kept
IMAGES = ["morphology_mip", "morphology_focus"]
GENE_EXPRESSION = "Gene Expression"
CELL_ID = "cell_id"
CELL_TYPE = "cell_type"
SPATIAL_DOMAIN = "spatial_domain"
# the values of the annotations that are missing, in any case and with or without spaces around them, as in
# `NOT_LABELS`: R writes a missing value as NA
MISSING = ["", "na"]
# the clusterings that analyses compute, which are not annotations
CLUSTERINGS = ["leiden", "louvain"]
SPECS = "experiment.xenium"
# the command of Xenium Ranger that replaces the outlines with ones from elsewhere, which people may have made
IMPORT_SEGMENTATION = "import-segmentation"

# the items that Xenium Onboard Analysis or the instrument makes, which are the vendor's unless the arguments say
# otherwise; annotations among them are made by algorithms. The counts are too, but their source is always given:
# whether the output was processed again, by Xenium Ranger for example, only shows in its files
VENDOR_ITEMS = ["image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment"]
# the items that a Xenium output, with the cell types of the annotations file, never has
ABSENT_ITEMS = ["he_image", "positions", "batch", "spatial_domain"]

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


class Member(NamedTuple):
  """A member of a zip or of a tar, and the object its archive knows it by."""

  name: str
  size: int
  is_dir: bool
  is_file: bool
  info: Any


def open_archive(path):
  """The zip or (compressed) tar at `path`, or None when it is neither."""
  if tarfile.is_tarfile(path):
    return tarfile.open(path)
  return zipfile.ZipFile(path) if zipfile.is_zipfile(path) else None


def list_members(archive):
  if isinstance(archive, tarfile.TarFile):
    return [Member(info.name, info.size, info.isdir(), info.isfile(), info) for info in archive.getmembers()]
  return [
    Member(info.filename, info.file_size, info.is_dir(), not info.is_dir(), info) for info in archive.infolist()
  ]


def check_members(members, directory):
  """Refuse an archive with members that would be extracted outside `directory`."""
  root = directory.resolve()
  for member in members:
    target = (root / member.name).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member.name}' would be extracted outside the extraction directory")


def find_outs(names, where):
  """The one folder of the Xenium output, which has an experiment.xenium, given the `names` of the files in `where`."""
  folders = sorted({str(PurePosixPath(name).parent) for name in names if PurePosixPath(name).name == SPECS})
  if not folders:
    raise ValueError(f"'{where}' has no {SPECS}")
  if len(folders) > 1:
    raise ValueError(f"'{where}' has {len(folders)} folders with an {SPECS}, expected one: {', '.join(folders)}")
  return PurePosixPath(folders[0])


def read_by_reader(member, prefix):
  """Whether the reader reads `member` of an archive whose Xenium output is in the directory `prefix`."""
  parts = PurePosixPath(member.name).parts
  if member.is_dir or parts[: len(prefix)] != prefix:
    return False
  parts = parts[len(prefix):]
  # something named as one of the directories, but that isn't one, is a link
  return (len(parts) == 1 and parts[0] in READER_FILES | READER_DIRS) or (len(parts) == 2 and parts[0] in READER_DIRS)


def extract(archive, where, directory):
  """Extract the files of `archive` that the reader reads into `directory`, return the Xenium output directory."""
  members = list_members(archive)
  check_members(members, directory)
  prefix = find_outs([member.name for member in members if not member.is_dir], where).parts
  selected = [member for member in members if read_by_reader(member, prefix)]
  for member in selected:
    if not member.is_file:
      raise ValueError(f"Archive member '{member.name}' is not a regular file")
  total, size = [sum(member.size for member in some) for some in [members, selected]]
  print(
    f">> Extracting {len(selected)} of {len(members)} archive members "
    f"({size / 1e6:.1f} of {total / 1e6:.1f} MB) to '{directory}':",
    flush=True,
  )
  kwargs = {"filter": "data"} if isinstance(archive, tarfile.TarFile) else {}
  for member in selected:
    print(f"     {member.name}", flush=True)
    archive.extract(member.info, directory, **kwargs)
  return directory.joinpath(*prefix)


# whether the cells get the labels of an annotations file; without one, the dataset is the output of the vendor
ANNOTATED = par["input_annotations"] is not None
# the columns of the annotations file that are kept besides the cell types: the annotation columns are columns of
# the table, so they are kept too
OBS_COLUMNS = list(dict.fromkeys([*(par["obs_columns"] or []), *(par.get("annotation_columns") or [])]))
# the columns of the annotations file that hold labels: the cell types first
LABEL_COLUMNS = [*([par["cell_type_column"]] if par["cell_type_column"] is not None else []), *OBS_COLUMNS]
# the arguments that only an annotations file gives a meaning
ANNOTATION_ARGUMENTS = [
  "cell_type_missing", "obs_columns", "annotation_columns", "annotation_columns_source", "annotation_columns_method",
  "annotation_columns_source_description",
]


def provenance(item):
  return dataset_metadata.provenance_keys(item, ITEMS[item])


def with_vendor_sources(items, description):
  """The arguments, with the sources of the `items` that the vendor made: those of `VENDOR_ITEMS` whose source is not
  given as another than `vendor`. They are made by algorithms and described by `description`; an argument replaces
  any of these."""
  defaults = {}
  for item in [item for item in VENDOR_ITEMS if item in items]:
    if par.get(f"{item}_source") in [None, "vendor"]:
      source, *method, description_key = provenance(item)
      defaults |= {source: "vendor", description_key: description} | dict.fromkeys(method, "algorithmic")
  return defaults | {key: value for key, value in par.items() if value is not None}


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(with_vendor_sources(VENDOR_ITEMS, vendor_description({})), ITEMS)
  computed = [column for column in LABEL_COLUMNS if column in CLUSTERINGS]
  if computed:
    problems.append(
      f"--cell_type_column, --obs_columns or --annotation_columns names {', '.join(computed)}: computed clusterings "
      "are not kept"
    )
  if SPATIAL_DOMAIN in OBS_COLUMNS:
    problems.append(f"--obs_columns or --annotation_columns names {SPATIAL_DOMAIN}, which this loader does not store")
  if (par["input_annotations"] is None) != (par["cell_type_column"] is None):
    problems.append("--input_annotations and --cell_type_column go together: give both, or neither")
  if not ANNOTATED:
    problems += [
      f"--{key} is set, but without --input_annotations the dataset has no annotations"
      for key in [*provenance(CELL_TYPE), *ANNOTATION_ARGUMENTS] if par.get(key) not in [None, []]
    ]
  # whether the cell types are ground truth depends on how they were made, which only the user knows; once one of
  # these is given, `check_arguments` names the others
  elif all(par.get(key) is None for key in provenance(CELL_TYPE)):
    keys = [f"--{key}" for key in provenance(CELL_TYPE)]
    problems.append(
      f"{', '.join(keys[:-1])} and {keys[-1]} are required: the cell types of --cell_type_column are loaded"
    )
  for item in ABSENT_ITEMS:
    problems += [
      f"--{key} is set, but a Xenium output has no {ITEMS[item].what}"
      for key in provenance(item) if par.get(key) is not None
    ]
  return problems


def read_annotations(path):
  """The annotations by cell id, as text; empty values and NA are missing."""
  with open(path, "rb") as f:
    compression = "gzip" if f.read(2) == b"\x1f\x8b" else None
  annotations = pd.read_csv(path, dtype=str, keep_default_na=False, compression=compression)
  annotations = annotations.mask(annotations.apply(lambda column: column.str.strip().str.lower().isin(MISSING)))
  cell_id = par["cell_id_column"]
  absent = [column for column in [cell_id, *LABEL_COLUMNS] if column not in annotations]
  if absent:
    raise ValueError(f"The annotations file has no column {absent}; it has {list(annotations.columns)}")
  n_missing = annotations[cell_id].isna().sum()
  if n_missing > 0:
    raise ValueError(f"The annotations file has {spatialdata_utils.count(n_missing, 'row')} without a '{cell_id}'")
  duplicated = annotations.loc[annotations[cell_id].duplicated(), cell_id].unique()
  if len(duplicated) > 0:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(duplicated), 'cell')} that "
      f"occurs more than once: {sorted(duplicated)[:5]}"
    )
  return annotations.set_index(cell_id, drop=False)


def add_annotations(table, annotations):
  """Copy the annotations to `obs`, missing for the cells that have none."""
  unknown = sorted(set(annotations.index) - set(table.obs_names))
  if unknown:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(unknown), 'annotated cell')} not in the data: {unknown[:5]}"
    )
  replaced = [column for column in OBS_COLUMNS if column == CELL_TYPE or column in table.obs]
  if replaced:
    raise ValueError(f"--obs_columns or --annotation_columns {replaced} would replace columns the loader writes")

  joined = annotations.reindex(table.obs_names).astype(object)
  cell_types = joined[par["cell_type_column"]]
  cell_types = cell_types.mask(cell_types.isin(par["cell_type_missing"] or []))
  table.obs[CELL_TYPE] = pd.Categorical(cell_types)
  print(f">> Cell types: {table.obs[CELL_TYPE].value_counts(dropna=False).to_dict()}", flush=True)
  for column in OBS_COLUMNS:
    table.obs[column] = pd.Categorical(joined[column])

  # the same rule as the ground truth checks
  n_labelled = cell_types.dropna().map(is_label).sum()
  print(
    f">> {len(annotations)} of {table.n_obs} cells have a row in the annotations file, "
    f"{n_labelled} of {table.n_obs} cells have a cell type",
    flush=True,
  )


def check_outlines(experiment):
  """Refuse outlines that were imported: the loader says that they are from the vendor."""
  command = (experiment.get("xenium_ranger") or {}).get("command_line") or ""
  if IMPORT_SEGMENTATION in command.split():
    raise ValueError(
      f"The cell or nucleus outlines were imported with 'xeniumranger {IMPORT_SEGMENTATION}', so they may not be from "
      "the vendor; this loader only takes outlines that the software of the vendor made"
    )


def vendor_description(experiment):
  """A sentence on where the items of the vendor come from, that is true for any Xenium output."""
  def software(name, version):
    return f"{name} {version.removeprefix('xenium-')}" if version else name

  sentence = f"Taken from the output of {software('Xenium Onboard Analysis', experiment.get('analysis_sw_version'))}"
  ranger = experiment.get("xenium_ranger")
  if ranger:
    sentence += f", later processed with {software('Xenium Ranger', ranger.get('version'))}"
  return f"{sentence}."


def reads_mip(experiment):
  """Whether the reader reads `morphology_mip`, which `keep_one_image` prefers: only before version 2.0.0."""
  version = _parse_version_of_xenium_analyzer(experiment)
  return version is None or version < Version("2.0.0")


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


def make_table(sdata, experiment, annotations):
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
  table.obsm["spatial"] = spatialdata_utils.coords_to_global(boundaries, np.asarray(table.obsm["spatial"], dtype=float))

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
  table = spatialdata_utils.annotate(table, region, instance_key=instance_key)

  # last, so that no column is replaced
  if annotations is not None:
    add_annotations(table, annotations)
  return table


def make_transcripts(points, table):
  """Spec types for the transcripts, and their cell ids as strings that join on the table's obs names, missing for
  transcripts that are not assigned to a cell."""
  types = {
    "x": "float64", "y": "float64", "z": "float64", "qv": "float64",
    "overlaps_nucleus": "bool", "transcript_id": "int64", CELL_ID: "string",
  }
  df = points.astype({key: value for key, value in types.items() if key in points.columns})

  # one pass over the transcripts
  max_id = points["transcript_id"].max() if "transcript_id" in points.columns else None
  max_id, counts = dask.compute(max_id, df[CELL_ID].value_counts(dropna=False))
  if max_id is not None and max_id > np.iinfo(np.int64).max:
    raise ValueError("transcript_id does not fit in a long")

  # the vendor marks transcripts that are not assigned to a cell, which become missing
  markers = [value for value in UNASSIGNED if value in counts.index]
  unknown = counts.index.dropna().difference(table.obs_names).difference(markers)
  if len(unknown) > 0:
    raise ValueError(
      f"Transcripts are assigned to {spatialdata_utils.count(len(unknown), 'cell')} not in the table: "
      f"{list(unknown[:5])}"
    )
  print(
    f">> Transcripts not assigned to a cell have cell_id {markers} ({counts[markers].sum()} transcripts), "
    f"which becomes missing; {counts[counts.index.isna()].sum()} were missing already",
    flush=True,
  )
  df[CELL_ID] = df[CELL_ID].mask(df[CELL_ID].isin(markers))

  first = [axis for axis in ["x", "y", "z"] if axis in df.columns] + ["feature_name", CELL_ID]
  return spatialdata_utils.replace_points(points, df[[*first, *sorted(set(df.columns) - set(first))]])


spatialdata_utils.raise_problems(argument_problems(), "The arguments are invalid:")

# first, so that a mistake in the annotations file fails before the slow steps
annotations = None
if ANNOTATED:
  print(f">> Reading the annotations in '{par['input_annotations']}'", flush=True)
  annotations = read_annotations(par["input_annotations"])
else:
  print(">> No annotations: the dataset is the output of the vendor", flush=True)

# extract next to the output, on the same volume, and only what the reader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with spatialdata_utils.temporary_directory(output.parent, ".xenium_") as temp_dir:
  source = Path(par["input"])
  if source.is_dir():
    xenium_dir = Path(find_outs([str(path) for path in source.rglob(SPECS)], source))
  else:
    archive = open_archive(source)
    if archive is None:
      raise ValueError(f"Expected a Xenium output zip, .tar.gz or directory with {SPECS}, got '{source}'")
    with archive:
      xenium_dir = extract(archive, source, temp_dir)
  print(f">> Reading the Xenium output in '{xenium_dir}'", flush=True)

  with open(xenium_dir / SPECS) as f:
    experiment = json.load(f)
  print(f">> Xenium analysis software version: {experiment.get('analysis_sw_version')}", flush=True)

  check_outlines(experiment)

  # only the image that is kept
  mip = reads_mip(experiment)
  sdata = xenium(
    xenium_dir,
    cells_boundaries=True,
    nucleus_boundaries=True,
    cells_as_circles=False,
    cells_labels=True,
    nucleus_labels=True,
    transcripts=True,
    morphology_mip=mip,
    morphology_focus=not mip,
    aligned_images=False,
    gex_only=False,
  )
  print(sdata, flush=True)

  # one image, named as in the spec
  keep_one_image(sdata)

  print(">> Making the table", flush=True)
  sdata.tables[TABLE] = make_table(sdata, experiment, annotations)

  print(">> Making the transcripts", flush=True)
  sdata.points["transcripts"] = make_transcripts(sdata.points["transcripts"], sdata.tables[TABLE])

  # every element in global only
  spatialdata_utils.to_global(sdata)

  # global is in pixels of the image, the polygons and transcripts are scaled from micrometers to it
  micrometers_per_unit = experiment["pixel_size"]
  boundaries = sdata.shapes["cell_boundaries"]
  # where a step of one along x and along y ends up in global, from where the origin ends up
  origin, steps = [spatialdata_utils.coords_to_global(boundaries, coords) for coords in [np.zeros((1, 2)), np.eye(2)]]
  scale = steps - origin
  if not np.allclose(np.diag(scale), 1 / micrometers_per_unit):
    raise ValueError(f"cell_boundaries are not scaled by 1 / pixel_size ({micrometers_per_unit}) to global: {scale}")

  present = present_items(spatialdata_utils.inventory(sdata))
  spatialdata_utils.set_dataset_attrs(
    sdata, with_vendor_sources(present, vendor_description(experiment)), micrometers_per_unit=micrometers_per_unit
  )

  # transcripts of cells that are not in the table were refused by make_transcripts
  spatialdata_utils.raise_problems(check(spatialdata_utils.inventory(sdata)), "The store is inconsistent:")

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, output)

  # the labels are read lazily from cells.zarr.zip, which stays open until they are dropped and collected (which
  # `temporary_directory` does): on a network filesystem, the extracted files cannot be removed while it is open
  del sdata, boundaries

print(">> Done", flush=True)
