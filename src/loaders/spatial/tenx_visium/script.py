import json
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from spatialdata.models import ShapesModel
from spatialdata_io import visium

## VIASH START
par = {
  "input_expression": "Visium_Mouse_Olfactory_Bulb_filtered_feature_bc_matrix.h5",
  "input_spatial": "Visium_Mouse_Olfactory_Bulb_spatial.tar.gz",
  "stain": "he",
  "dataset_id": "tenx_visium_olfactory_bulb",
  "dataset_name": "Visium mouse olfactory bulb",
  "dataset_url": "https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard-1",
  "dataset_reference": None,
  "dataset_summary": "A small Visium dataset.",
  "dataset_description": "A small Visium dataset.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "Visium Spatial Gene Expression",
  "assay_ontology_term_id": "EFO:0010961",
  "tissue": "olfactory bulb",
  "tissue_ontology_term_id": "UBERON:0002264",
  "spot_filter_min_genes": 200,
  "spot_filter_min_counts": None,
  "gene_filter_min_spots": 30,
  "gene_filter_min_counts": None,
  "remove_mitochondrial": False,
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE

# the name the reader gives the elements and its coordinate system of full-resolution pixels
LIBRARY = "visium"
COUNTS_FILE = "filtered_feature_bc_matrix.h5"
SCALEFACTORS = "scalefactors_json.json"
HIRES_IMAGE = "tissue_hires_image.png"
# the tissue positions are in tissue_positions_list.csv before Space Ranger 2.0 and in tissue_positions.csv from 2.0 on
POSITIONS = ["tissue_positions_list.csv", "tissue_positions.csv"]
IMAGE_NAMES = {"he": "he_image", "if": "image"}
SPOT_ID = "spot_id"

# the centres of neighbouring spots on a Visium slide are 100 µm apart; on its hexagonal grid, the neighbours of a spot
# are two array columns away in the same row, or one row and one column away
SPOT_DISTANCE = 100
NEIGHBOURS = [(0, 2), (1, 1), (1, -1)]

# Space Ranger gives the diameter of a spot in full-resolution pixels as that of a 65 µm spot, which only holds for
# slides that are not processed with CytAssist
SPOT_DIAMETER = 65


def check_members(tf, directory):
  """Refuse an archive with members that would be extracted outside `directory`."""
  root = directory.resolve()
  for member in tf.getnames():
    target = (root / member).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member}' would be extracted outside the extraction directory")


def find_spatial_files(names, where):
  """The files among `names` that the reader reads, by file name; they are in one directory."""
  found = {}
  for name in [SCALEFACTORS, HIRES_IMAGE, *POSITIONS]:
    matches = sorted(path for path in names if PurePosixPath(path).name == name)
    if len(matches) > 1:
      raise ValueError(f"Expected at most one {name} in '{where}', found {len(matches)}: {matches[:5]}")
    found.update({name: matches[0]} if matches else {})
  positions = [name for name in POSITIONS if name in found]
  missing = [name for name in [SCALEFACTORS, HIRES_IMAGE] if name not in found]
  if missing or len(positions) != 1:
    raise ValueError(
      f"Expected {SCALEFACTORS}, {HIRES_IMAGE} and one of {', '.join(POSITIONS)} in '{where}', found {sorted(found)}"
    )
  if len({PurePosixPath(path).parent for path in found.values()}) != 1:
    raise ValueError(f"The spatial files in '{where}' are in different directories: {sorted(found.values())}")
  return list(found.values())


def extract(archive, directory):
  """Extract the files of `archive` that the reader reads into `directory`, return their paths."""
  with tarfile.open(archive) as tf:
    check_members(tf, directory)
    names = [member.name for member in tf.getmembers() if member.isfile()]
    members = find_spatial_files(names, archive)
    print(f">> Extracting {len(members)} of {len(tf.getmembers())} archive members to '{directory}':", flush=True)
    for member in members:
      print(f"     {member}", flush=True)
      tf.extract(member, directory, filter="data")
  return [directory / member for member in members]


def reader_directory(expression, spatial_files, directory):
  """A directory laid out as the reader expects, with links to the counts and the spatial files."""
  (directory / "spatial").mkdir(parents=True)
  (directory / COUNTS_FILE).symlink_to(expression.resolve())
  for path in spatial_files:
    (directory / "spatial" / path.name).symlink_to(path.resolve())
  return directory


def gene_symbols(path, gene_ids):
  """The gene symbols of `gene_ids` as in the feature-barcode matrix, which the reader makes unique."""
  with h5py.File(path, "r") as f:
    features = f["matrix/features"]
    symbols = dict(zip(features["id"].asstr()[:], features["name"].asstr()[:]))
  return [symbols[gene_id] for gene_id in gene_ids]


def micrometers_per_pixel(table):
  """The size of a full-resolution pixel, from the distances between the centres of neighbouring spots, or None
  when no two spots are neighbours."""
  grid = {(row, col): i for i, (row, col) in enumerate(zip(table.obs["array_row"], table.obs["array_col"]))}
  coords = np.asarray(table.obsm["spatial"], dtype=float)
  distances = [
    np.linalg.norm(coords[i] - coords[grid[(row + d_row, col + d_col)]])
    for (row, col), i in grid.items()
    for d_row, d_col in NEIGHBOURS
    if (row + d_row, col + d_col) in grid
  ]
  print(f">> {len(distances)} pairs of neighbouring spots", flush=True)
  return SPOT_DISTANCE / np.mean(distances) if distances else None


def filter_table(table):
  """Apply the spot and gene filters one after the other, as `scanpy.pp.filter_cells` and `filter_genes` do."""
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
  print(f">> Removed {shape[0] - table.n_obs} spots and {shape[1] - table.n_vars} genes", flush=True)
  if par["remove_mitochondrial"]:
    mitochondrial = table.var["feature_name"].str.startswith(("MT-", "mt-")).to_numpy()
    print(f">> Removing {mitochondrial.sum()} mitochondrial genes", flush=True)
    table = table[:, ~mitochondrial]
  return table.copy()


def make_table(table, expression):
  attrs = table.uns["spatialdata_attrs"]
  print(f">> The reader links the table to '{attrs['region']}' by '{attrs['instance_key']}'", flush=True)
  metadata = table.uns["spatial"][LIBRARY]["metadata"]
  print(f">> Space Ranger metadata: {metadata}", flush=True)

  # the gene ids as the index, the gene symbols as in the source
  feature_id = table.var["gene_ids"].astype(str).to_numpy()
  feature_name = gene_symbols(expression, feature_id)
  table.var = pd.DataFrame({"feature_id": feature_id, "feature_name": feature_name}, index=feature_id)
  table.uns = {"spaceranger_version": metadata["software_version"]} if "software_version" in metadata else {}

  table = filter_table(table)

  # the counts in layers
  counts = table.X
  if not np.array_equal(counts.data, np.round(counts.data)):
    raise ValueError("The feature-barcode matrix has non-integer counts")
  table.layers["counts"] = counts.astype(np.int32)
  table.X = None

  # the spot centres are in full-resolution pixels, the units of global
  table.obsm["spatial"] = np.asarray(table.obsm["spatial"], dtype=float)

  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, "spots", instance_key=SPOT_ID)


def make_spots(spots, table):
  """The spots of the table, in its order, with their transformations."""
  return ShapesModel.parse(spots.loc[table.obs[SPOT_ID].to_numpy()])


# extract next to the output, on the same volume, and only what the reader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=output.parent, prefix=".visium_") as temp_dir:
  temp_dir = Path(temp_dir)
  source = Path(par["input_spatial"])
  if source.is_dir():
    names = [str(path) for path in source.rglob("*") if path.is_file()]
    spatial_files = [Path(name) for name in find_spatial_files(names, source)]
  elif tarfile.is_tarfile(source):
    spatial_files = extract(source, temp_dir / "extracted")
  else:
    raise ValueError(f"Expected a Space Ranger spatial tarball or directory, got '{source}'")
  visium_dir = reader_directory(Path(par["input_expression"]), spatial_files, temp_dir / LIBRARY)
  print(f">> Reading the Space Ranger output in '{visium_dir}'", flush=True)

  with open(visium_dir / "spatial" / SCALEFACTORS) as f:
    scalefactors = json.load(f)
  print(f">> Scale factors: {scalefactors}", flush=True)

  sdata = visium(visium_dir, dataset_id=LIBRARY, var_names_make_unique=False)
  print(sdata, flush=True)

  # the high-resolution image, named after its stain
  image_name = IMAGE_NAMES[par["stain"]]
  image = sdata.images[f"{LIBRARY}_hires_image"]
  for name in list(sdata.images):
    del sdata.images[name]
  sdata.images[image_name] = image
  channels = image.coords["c"].values.tolist()
  print(f">> Keeping the high-resolution image as '{image_name}', with channels {channels}", flush=True)

  # global is in full-resolution pixels, whose size the spot grid gives; the spot diameter of the scale factors is
  # only shown for comparison
  micrometers_per_unit = micrometers_per_pixel(sdata.tables[TABLE])
  diameter = scalefactors.get("spot_diameter_fullres")
  print(
    f">> {micrometers_per_unit} micrometers per unit of global from the spot grid, "
    f"{SPOT_DIAMETER / diameter if diameter else None} from the spot diameter",
    flush=True,
  )

  print(">> Making the table", flush=True)
  sdata.tables[TABLE] = make_table(sdata.tables[TABLE], Path(par["input_expression"]))

  print(">> Making the spots", flush=True)
  spots = sdata.shapes[LIBRARY]
  del sdata.shapes[LIBRARY]
  sdata.shapes["spots"] = make_spots(spots, sdata.tables[TABLE])

  # every element in global only, the full-resolution pixels the spots are in
  spatialdata_utils.to_global(sdata, source=LIBRARY)

  sdata.attrs = spatialdata_utils.dataset_attrs(par, micrometers_per_unit=micrometers_per_unit)

  spatialdata_utils.check_store(sdata, "The store is inconsistent:")

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, output)

print(">> Done", flush=True)
