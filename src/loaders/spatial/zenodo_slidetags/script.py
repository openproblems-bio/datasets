import csv
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import spatialdata as sd

## VIASH START
par = {
  "input": "slidetag_human_cortex.tar.gz",
  "radius": 5.0,
  "dataset_id": "zenodo_slidetags/slidetags/human_cortex",
  "dataset_name": "Slide-tags - Human Cortex",
  "dataset_summary": "Slide-tags enables single-nucleus barcoding for multimodal spatial genomics.",
  "dataset_description": "A region of the human prefrontal cortex profiled by Slide-tags.",
  "dataset_url": "https://zenodo.org/records/12785822",
  "dataset_reference": ["10.1038/s41586-023-06837-4"],
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "NOASSERTION",
  "dataset_license_url": None,
  "dataset_data_access": "open",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": None,
  "dataset_cell_filtering": "not_reported",
  "annotation_columns": None,
  "annotation_columns_source": None,
  "annotation_columns_method": None,
  "annotation_columns_source_description": None,
  "counts_source": "author",
  "counts_source_description": "Counted by the authors.",
  "cell_type_source": "author",
  "cell_type_method": "unknown",
  "cell_type_source_description": "Annotated by the authors.",
  "positions_source": "author",
  "positions_source_description": "Positioned by the authors from the spatial barcodes of each nucleus.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "spatial transcriptomics by high-throughput sequencing",
  "assay_ontology_term_id": "EFO:0030005",
  "tissue": "prefrontal cortex",
  "tissue_ontology_term_id": "UBERON:0000451",
  "spot_filter_min_genes": 200,
  "spot_filter_min_counts": None,
  "gene_filter_min_spots": 50,
  "gene_filter_min_counts": None,
  "remove_mitochondrial": True,
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import source_keys
import spatialdata_utils
from spatial_ground_truth import ITEMS, TABLE

MATRIX = "matrix.mtx.gz"
BARCODES = "barcodes.tsv.gz"
FEATURES = "features.tsv.gz"
POSITIONS = "spatial.csv"
CELL_ID = "cell_id"
CELL_TYPE = "cell_type"
GENE_EXPRESSION = "Gene Expression"

# what the loader does with every file of the source, by file name: the files it reads, all in one directory, and
# the files it leaves out, whose names start with one of `DROPPED_PREFIXES` or are in `DROPPED_FILES`
KEPT_FILES = {
  MATRIX: "the counts, in layers['counts'] of the table",
  BARCODES: "the barcodes of the nuclei, the obs names of the table",
  FEATURES: "the genes, the var of the table",
  POSITIONS: "the position and the cell type of each nucleus",
}
DROPPED_PREFIXES = {"._": "macOS AppleDouble metadata of the file of the same name without '._', no data"}
DROPPED_FILES = {".DS_Store": "macOS Finder metadata, no data"}

# spatial.csv is in the format of the Single Cell Portal: a second header row gives the type of each column, and the
# first column, the barcode, has the name NAME and the type TYPE
POSITION_TYPES = {"NAME": "TYPE", "X": "numeric", "Y": "numeric", CELL_TYPE: "group"}
KEPT_POSITION_COLUMNS = {
  "NAME": "the obs names and obs['cell_id'] of the table, the index of cell_circles",
  "X": "obsm['spatial'][:, 0] of the table, the x of the centres of cell_circles",
  "Y": "obsm['spatial'][:, 1] of the table, the y of the centres of cell_circles",
  CELL_TYPE: "obs['cell_type'] of the table, as it is",
}
# the columns of the tsv files, numbered from 1 as they have no header
KEPT_FEATURE_COLUMNS = {"1": "the var names and var['feature_id'] of the table", "2": "var['feature_name']"}
DROPPED_FEATURE_COLUMNS = {"3": f"the feature type, which the loader checks is '{GENE_EXPRESSION}' for every feature"}
KEPT_BARCODE_COLUMNS = {"1": "the obs names of the table"}

# the items that a Slide-tags dataset has, whose sources the arguments give: the input format does not say who made
# them (the counts are required by the interface already)
LOADED_ITEMS = ["positions", CELL_TYPE]
# the items that a Slide-tags dataset never has: it is sequenced, without an image, an outline or a transcript
# location, and a tarball is one sample with no other annotation than the cell types
ABSENT_ITEMS = [
  "image", "he_image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "batch",
  "spatial_domain",
]


def provenance(item):
  return dataset_metadata.provenance_keys(item, ITEMS[item])


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(par, ITEMS)
  # once one of these is given, `check_arguments` names the others
  for item in LOADED_ITEMS:
    keys = [f"--{key}" for key in provenance(item)]
    if all(par.get(key.removeprefix("--")) is None for key in keys):
      problems.append(
        f"{', '.join(keys[:-1])} and {keys[-1]} are required: a Slide-tags dataset has {ITEMS[item].what}"
      )
  for item in ABSENT_ITEMS:
    problems += [
      f"--{key} is set, but a Slide-tags dataset has no {ITEMS[item].what}"
      for key in [*provenance(item), f"{item}_method"] if par.get(key) is not None
    ]
  if par.get("annotation_columns"):
    problems.append(
      f"--annotation_columns is set, but a Slide-tags dataset has no annotation besides {CELL_TYPE}: "
      f"{', '.join(par['annotation_columns'])}"
    )
  if par["radius"] <= 0:
    problems.append(f"--radius must be positive, got {par['radius']}")
  return problems


def dropped_file(name):
  """Why the loader leaves out the file `name` of the source, or None when it has no reason to."""
  base = PurePosixPath(name).name
  if base in DROPPED_FILES:
    return DROPPED_FILES[base]
  return next((reason for prefix, reason in DROPPED_PREFIXES.items() if base.startswith(prefix)), None)


def find_source_files(names, where):
  """The files among `names` (every file of the source, by its path in it) that the loader reads, by file name, after
  accounting for every file of the source: a file that the loader neither reads nor leaves out for a reason fails."""
  found = {}
  for name in KEPT_FILES:
    matches = sorted(path for path in names if PurePosixPath(path).name == name)
    if len(matches) != 1:
      raise ValueError(f"Expected one {name} in '{where}', found {len(matches)}: {matches[:5]}")
    found[name] = matches[0]
  if len({PurePosixPath(path).parent for path in found.values()}) != 1:
    raise ValueError(f"The source files in '{where}' are in different directories: {sorted(found.values())}")
  kept = {path: KEPT_FILES[name] for name, path in found.items()}
  dropped = {path: dropped_file(path) for path in names if path not in kept and dropped_file(path) is not None}
  source_keys.check({"files": sorted(names)}, {"files": kept}, {"files": dropped})
  print(f">> The source has {spatialdata_utils.count(len(names), 'file')}:", flush=True)
  for path in sorted(names):
    print(f"     {path}: {'read' if path in kept else 'left out'}, {kept.get(path) or dropped[path]}", flush=True)
  return found


def extract(archive, directory):
  """Extract the files of `archive` that the loader reads into `directory`, return their paths by name."""
  with tarfile.open(archive) as tf:
    members = tf.getmembers()
    spatialdata_utils.check_members([member.name for member in members], directory)
    names = [member.name for member in members if not member.isdir()]
    files = find_source_files(names, archive)
    by_name = {member.name: member for member in members}
    for path in files.values():
      if not by_name[path].isfile():
        raise ValueError(f"Archive member '{path}' is not a regular file")
    print(f">> Extracting {len(files)} of {len(members)} archive members to '{directory}'", flush=True)
    for path in files.values():
      tf.extract(by_name[path], directory, filter="data")
  return {name: directory / path for name, path in files.items()}


def tsv_columns(n_columns):
  return [str(i) for i in range(1, n_columns + 1)]


def read_positions(path):
  """The position and cell type of each nucleus, by barcode; a missing cell type is an empty value."""
  with open(path, newline="") as f:
    reader = csv.reader(f)
    header, types = next(reader, []), next(reader, [])
  if len(header) != len(types) or header[:1] != ["NAME"] or types[:1] != ["TYPE"]:
    raise ValueError(
      f"Expected two header rows in '{path}', the names starting with NAME and the types starting with TYPE, "
      f"found {header} and {types}"
    )
  source_keys.check({POSITIONS: header}, {POSITIONS: KEPT_POSITION_COLUMNS}, {})
  absent = [name for name in POSITION_TYPES if name not in header]
  if absent:
    raise ValueError(f"'{path}' has no column {absent}; it has {header}")
  wrong = {name: kind for name, kind in zip(header, types) if POSITION_TYPES[name] != kind}
  if wrong:
    raise ValueError(f"Expected the types {POSITION_TYPES} in '{path}', found {dict(zip(header, types))}")

  text = pd.read_csv(path, skiprows=[1], dtype=str, keep_default_na=False)
  positions = pd.DataFrame(
    {
      "X": pd.to_numeric(text["X"], errors="coerce"),
      "Y": pd.to_numeric(text["Y"], errors="coerce"),
      CELL_TYPE: text[CELL_TYPE].mask(text[CELL_TYPE].str.strip() == ""),
    },
  ).set_axis(text["NAME"].to_numpy())
  duplicated = positions.index[positions.index.duplicated()]
  if len(duplicated) > 0:
    raise ValueError(f"Duplicated barcodes in '{path}': {sorted(duplicated)[:5]}")
  not_finite = ~np.isfinite(positions[["X", "Y"]].to_numpy()).all(axis=1)
  if not_finite.any():
    raise ValueError(
      f"{spatialdata_utils.count(not_finite.sum(), 'position')} in '{path}' without finite coordinates: "
      f"{list(positions.index[not_finite][:5])}"
    )
  return positions


def read_tsv(path, kept, dropped):
  """A tsv file without a header, whose columns are accounted for by number."""
  table = pd.read_csv(path, header=None, sep="\t", dtype=str, keep_default_na=False)
  table.columns = tsv_columns(table.shape[1])
  source_keys.check({path.name: list(table.columns)}, {path.name: kept}, {path.name: dropped})
  return table


def check_counts(counts, path):
  """Refuse a matrix whose values are not counts: non-negative whole numbers that fit in the layer."""
  values = counts.data
  if not np.issubdtype(values.dtype, np.integer) and not np.issubdtype(values.dtype, np.floating):
    raise ValueError(f"The matrix '{path}' has values of type {values.dtype}, expected counts")
  bad = ~np.isfinite(values) | (values < 0) | (values != np.round(values)) | (values > np.iinfo(np.int32).max)
  if bad.any():
    raise ValueError(
      f"The matrix '{path}' has {spatialdata_utils.count(int(bad.sum()), 'value')} that are not counts "
      f"(non-negative whole numbers): {sorted(set(values[bad].tolist()))[:5]}"
    )


def read_matrix(files):
  """The counts as a nuclei x genes AnnData, with the gene ids as var names and the gene symbols as in the source."""
  *_, layout, field, symmetry = scipy.io.mminfo(files[MATRIX])
  if layout != "coordinate" or field not in ["integer", "real"] or symmetry != "general":
    raise ValueError(
      f"Expected a general coordinate matrix of integer or real values in '{files[MATRIX]}', "
      f"found a {symmetry} {layout} matrix of {field} values"
    )
  counts = sp.csr_matrix(scipy.io.mmread(files[MATRIX], spmatrix=False))
  check_counts(counts, files[MATRIX])
  barcodes = read_tsv(files[BARCODES], KEPT_BARCODE_COLUMNS, {})["1"]
  features = read_tsv(files[FEATURES], KEPT_FEATURE_COLUMNS, DROPPED_FEATURE_COLUMNS)
  if "3" in features:
    types = features["3"].value_counts()
    print(f">> Features by type: {types.to_dict()}", flush=True)
    if set(types.index) != {GENE_EXPRESSION}:
      raise ValueError(f"Expected only '{GENE_EXPRESSION}' features in '{files[FEATURES]}', found {types.to_dict()}")
  if counts.shape != (len(features), len(barcodes)):
    raise ValueError(
      f"The matrix is {counts.shape[0]} x {counts.shape[1]}, but there are {len(features)} features "
      f"and {len(barcodes)} barcodes"
    )
  for what, values in [("barcodes", barcodes), ("gene ids", features["1"])]:
    if values.duplicated().any():
      raise ValueError(f"Duplicated {what} in the matrix: {sorted(values[values.duplicated()])[:5]}")
  feature_id = features["1"].to_numpy()
  return ad.AnnData(
    X=counts.T.tocsr(),
    obs=pd.DataFrame(index=barcodes.to_numpy()),
    var=pd.DataFrame({"feature_id": feature_id, "feature_name": features["2"].to_numpy()}, index=feature_id),
  )


def make_table(table, positions):
  # the nuclei with both counts and a position, in the order of the matrix
  with_position = table.obs_names.isin(positions.index)
  print(
    f">> {table.n_obs} barcodes in the matrix, {len(positions)} positions, {with_position.sum()} nuclei with both",
    flush=True,
  )
  if not with_position.any():
    raise ValueError(f"No barcode of the matrix has a position in {POSITIONS}")
  table = spatialdata_utils.filter_table(table[with_position], par, "nucleus")

  # the counts in layers, whole numbers that fit (checked by `check_counts`)
  table.layers["counts"] = sp.csr_matrix(table.X).astype(np.int32)
  table.X = None

  # the cell types as they are, and the positions, which are in micrometers, the units of global
  nuclei = positions.loc[table.obs_names]
  table.obs[CELL_TYPE] = pd.Categorical(nuclei[CELL_TYPE])
  table.obsm["spatial"] = nuclei[["X", "Y"]].to_numpy(dtype=float)
  print(f">> Cell types: {table.obs[CELL_TYPE].value_counts(dropna=False).to_dict()}", flush=True)
  spatial = table.obsm["spatial"]
  print(
    f">> x from {spatial[:, 0].min()} to {spatial[:, 0].max()}, y from {spatial[:, 1].min()} to {spatial[:, 1].max()}",
    flush=True,
  )

  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, "cell_circles", instance_key=CELL_ID)


spatialdata_utils.raise_problems(argument_problems(), "The arguments are invalid:")

# extract next to the output, on the same volume, and only what the loader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=output.parent, prefix=".slidetags_") as temp_dir:
  source = Path(par["input"])
  print(f">> Reading the Slide-tags source '{source}'", flush=True)
  if source.is_dir():
    names = [path.relative_to(source).as_posix() for path in source.rglob("*") if not path.is_dir()]
    files = {name: source / path for name, path in find_source_files(names, source).items()}
  elif tarfile.is_tarfile(source):
    files = extract(source, Path(temp_dir) / "extracted")
  else:
    raise ValueError(f"Expected a Slide-tags tarball or directory, got '{source}'")

  print(">> Reading the positions and the matrix", flush=True)
  positions = read_positions(files[POSITIONS])
  table = read_matrix(files)

print(">> Making the table", flush=True)
table = make_table(table, positions)

# a circle around every nucleus of the table, in its order
print(f">> Making the circles, of radius {par['radius']} µm", flush=True)
circles = spatialdata_utils.circles(table.obsm["spatial"], table.obs_names, par["radius"])

sdata = sd.SpatialData(shapes={"cell_circles": circles}, tables={TABLE: table})
spatialdata_utils.set_dataset_attrs(sdata, par, micrometers_per_unit=1.0)

spatialdata_utils.check_store(sdata, "The store is inconsistent:")

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, output)

print(">> Done", flush=True)
