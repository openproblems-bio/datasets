import csv
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import spatialdata as sd

## VIASH START
par = {
  "input": "slidetag_human_cortex.tar.gz",
  "radius": 5.0,
  "dataset_id": "zenodo_slidetags/slidetags/human_cortex",
  "dataset_name": "Slide-tags - Human Cortex",
  "dataset_url": "https://www.nature.com/articles/s41586-023-06837-4",
  "dataset_reference": ["russell2023slide"],
  "dataset_summary": "Slide-tags enables single-nucleus barcoding for multimodal spatial genomics.",
  "dataset_description": "A 100 mm2 region of the human prefrontal cortex from a neurotypical donor aged 78 years was profiled by Slide-tags.",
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
import spatialdata_utils
from spatial_ground_truth import TABLE

MATRIX = "matrix.mtx.gz"
BARCODES = "barcodes.tsv.gz"
FEATURES = "features.tsv.gz"
POSITIONS = "spatial.csv"
SOURCE_FILES = [MATRIX, BARCODES, FEATURES, POSITIONS]
# spatial.csv is in the format of the Single Cell Portal: a second header row gives the type of each column
POSITION_COLUMNS = [["NAME", "X", "Y", "cell_type"], ["TYPE", "numeric", "numeric", "group"]]
CELL_ID = "cell_id"


def check_members(tf, directory):
  """Refuse an archive with members that would be extracted outside `directory`."""
  root = directory.resolve()
  for member in tf.getnames():
    target = (root / member).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")


def find_source_files(names, where):
  """The files among `names` that the loader reads, by file name, in one directory. The macOS AppleDouble files
  next to them (`._spatial.csv`, ...) have other names."""
  found = {}
  for name in SOURCE_FILES:
    matches = sorted(path for path in names if PurePosixPath(path).name == name)
    if len(matches) != 1:
      raise ValueError(f"Expected one {name} in '{where}', found {len(matches)}: {matches[:5]}")
    found[name] = matches[0]
  if len({PurePosixPath(path).parent for path in found.values()}) != 1:
    raise ValueError(f"The source files in '{where}' are in different directories: {sorted(found.values())}")
  return found


def extract(archive, directory):
  """Extract the files of `archive` that the loader reads into `directory`, return their paths by name."""
  with tarfile.open(archive) as tf:
    check_members(tf, directory)
    names = [member.name for member in tf.getmembers() if member.isfile()]
    members = find_source_files(names, archive)
    print(f">> Extracting {len(members)} of {len(tf.getmembers())} archive members to '{directory}':", flush=True)
    for member in members.values():
      print(f"     {member}", flush=True)
      tf.extract(member, directory, filter="data")
  return {name: directory / member for name, member in members.items()}


def read_positions(path):
  """The position and cell type of each nucleus, by barcode."""
  with open(path, newline="") as f:
    reader = csv.reader(f)
    header = [next(reader, None), next(reader, None)]
  if header != POSITION_COLUMNS:
    raise ValueError(f"Expected the header rows {POSITION_COLUMNS} in '{path}', found {header}")
  positions = pd.read_csv(
    path,
    skiprows=[1],
    dtype={"NAME": str, "X": float, "Y": float, "cell_type": str},
  )
  duplicated = positions["NAME"][positions["NAME"].duplicated()]
  if len(duplicated) > 0:
    raise ValueError(f"Duplicated barcodes in '{path}': {sorted(duplicated)[:5]}")
  if positions[["X", "Y"]].isna().any().any():
    raise ValueError(f"Positions without coordinates in '{path}'")
  return positions.set_index("NAME")


def read_matrix(files):
  """The counts as a nuclei x genes AnnData, with the gene ids as var names and the gene symbols as in the source."""
  counts = scipy.io.mmread(files[MATRIX], spmatrix=False)
  if not np.issubdtype(counts.dtype, np.integer):
    raise ValueError(f"The matrix has non-integer counts ({counts.dtype})")
  barcodes = pd.read_csv(files[BARCODES], header=None, sep="\t", dtype=str)[0]
  features = pd.read_csv(files[FEATURES], header=None, sep="\t", dtype=str)
  if counts.shape != (len(features), len(barcodes)):
    raise ValueError(
      f"The matrix is {counts.shape[0]} x {counts.shape[1]}, but there are {len(features)} features "
      f"and {len(barcodes)} barcodes"
    )
  for what, values in [("barcodes", barcodes), ("gene ids", features[0])]:
    if values.duplicated().any():
      raise ValueError(f"Duplicated {what} in the matrix: {sorted(values[values.duplicated()])[:5]}")
  feature_id = features[0].to_numpy()
  return ad.AnnData(
    X=sp.csr_matrix(counts.T),
    obs=pd.DataFrame(index=barcodes.to_numpy()),
    var=pd.DataFrame({"feature_id": feature_id, "feature_name": features[1].to_numpy()}, index=feature_id),
  )


def filter_table(table):
  """Apply the nucleus and gene filters one after the other, as `scanpy.pp.filter_cells` and `filter_genes` do."""
  shape = table.shape
  for function, key, kwarg in [
    (sc.pp.filter_cells, "spot_filter_min_counts", "min_counts"),
    (sc.pp.filter_cells, "spot_filter_min_genes", "min_genes"),
    (sc.pp.filter_genes, "gene_filter_min_counts", "min_counts"),
    (sc.pp.filter_genes, "gene_filter_min_spots", "min_cells"),
  ]:
    if par[key]:
      keep, _ = function(table, **{kwarg: par[key]}, inplace=False)
      table = table[keep] if function is sc.pp.filter_cells else table[:, keep]
      if table.n_obs == 0:
        raise ValueError(f"The filters remove every nucleus ({key} = {par[key]})")
  print(f">> Removed {shape[0] - table.n_obs} nuclei and {shape[1] - table.n_vars} genes", flush=True)
  if par["remove_mitochondrial"]:
    mitochondrial = table.var["feature_name"].str.startswith(("MT-", "mt-")).to_numpy()
    print(f">> Removing {mitochondrial.sum()} mitochondrial genes", flush=True)
    table = table[:, ~mitochondrial]
  return table.copy()


def make_table(table, positions):
  # the nuclei with both counts and a position, in the order of the matrix
  with_position = table.obs_names.isin(positions.index)
  print(
    f">> {table.n_obs} barcodes in the matrix, {len(positions)} positions, {with_position.sum()} nuclei with both",
    flush=True,
  )
  if not with_position.any():
    raise ValueError("No barcode of the matrix has a position in spatial.csv")
  table = filter_table(table[with_position])

  # the counts in layers
  table.layers["counts"] = table.X.astype(np.int32)
  table.X = None

  # the author cell types and the positions, which are in micrometers, the units of global
  nuclei = positions.loc[table.obs_names]
  table.obs["cell_type"] = pd.Categorical(nuclei["cell_type"])
  table.obsm["spatial"] = nuclei[["X", "Y"]].to_numpy(dtype=float)
  print(f">> Cell types: {table.obs['cell_type'].value_counts().to_dict()}", flush=True)
  print(
    f">> x from {table.obsm['spatial'][:, 0].min()} to {table.obsm['spatial'][:, 0].max()}, "
    f"y from {table.obsm['spatial'][:, 1].min()} to {table.obsm['spatial'][:, 1].max()}",
    flush=True,
  )

  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, "cell_circles", instance_key=CELL_ID)


if par["radius"] <= 0:
  raise ValueError(f"radius must be positive, got {par['radius']}")

# extract next to the output, on the same volume, and only what the loader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=output.parent, prefix=".slidetags_") as temp_dir:
  source = Path(par["input"])
  if source.is_dir():
    names = [str(path) for path in source.rglob("*") if path.is_file()]
    files = {name: Path(path) for name, path in find_source_files(names, source).items()}
  elif tarfile.is_tarfile(source):
    files = extract(source, Path(temp_dir) / "extracted")
  else:
    raise ValueError(f"Expected a Slide-tags tarball or directory, got '{source}'")

  print(">> Reading the positions and the matrix", flush=True)
  positions = read_positions(files[POSITIONS])
  table = read_matrix(files)

print(">> Making the table", flush=True)
table = make_table(table, positions)

# a circle around every position, cut to the nuclei of the table, in its order
print(f">> Making the circles, of radius {par['radius']} µm", flush=True)
coords = positions[["X", "Y"]].to_numpy(dtype=float)
circles = spatialdata_utils.circles(coords, positions.index.to_numpy(), par["radius"])
circles = circles.loc[table.obs[CELL_ID].to_numpy()]

sdata = sd.SpatialData(shapes={"cell_circles": circles}, tables={TABLE: table})
sdata.attrs = spatialdata_utils.dataset_attrs(par, cell_type_source="author", micrometers_per_unit=1.0)

spatialdata_utils.check_store(sdata, "The store is inconsistent:")

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, output)

print(">> Done", flush=True)
