import json
import sys
import tarfile
from pathlib import Path, PurePosixPath

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from spatialdata.models import ShapesModel
from spatialdata_io import visium

## VIASH START
par = {
  "input_expression": "Visium_Mouse_Olfactory_Bulb_filtered_feature_bc_matrix.h5",
  "input_spatial": "Visium_Mouse_Olfactory_Bulb_spatial.tar.gz",
  "stain": "he",
  "he_image_source": "vendor",
  "he_image_source_description": "Stained with H&E and imaged by 10x Genomics.",
  "image_source": None,
  "image_source_description": None,
  "positions_source": None,
  "positions_source_description": None,
  "counts_source": "vendor",
  "counts_source_description": "Counted by Space Ranger 1.3.0, run by 10x Genomics.",
  "dataset_id": "tenx_visium/visium/mouse_olfactory_bulb",
  "dataset_name": "Visium mouse olfactory bulb",
  "dataset_summary": "A small Visium dataset.",
  "dataset_description": "A small Visium dataset.",
  "dataset_url": "https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard-1",
  "dataset_reference": None,
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "mm10",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": None,
  "dataset_cell_filtering": "unfiltered",
  "annotation_columns": None,
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "Visium Spatial Gene Expression V1",
  "assay_ontology_term_id": "EFO:0022857",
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
import dataset_metadata
import source_keys
import spatialdata_utils
from spatial_ground_truth import ITEMS, TABLE, check, present_items

# the name the reader gives the elements and its coordinate system of full-resolution pixels
LIBRARY = "visium"
COUNTS_FILE = "filtered_feature_bc_matrix.h5"
SCALEFACTORS = "scalefactors_json.json"
HIRES_IMAGE = "tissue_hires_image.png"
# the tissue positions are in tissue_positions_list.csv before Space Ranger 2.0 and in tissue_positions.csv from 2.0 on
POSITIONS = ["tissue_positions_list.csv", "tissue_positions.csv"]
# what the loader does with every file of the spatial outputs, by file name: the files the reader reads, all in one
# directory, and the files it leaves out, whose names are in `DROPPED_FILES` or start with one of `DROPPED_PREFIXES`.
# The names are those of the outputs of Space Ranger 1.0.0 to 2.1.0, checked on the 20 datasets of
# scripts/create_resources/tenx_visium.py; a file that is in neither stops the loader
KEPT_FILES = {
  SCALEFACTORS: "the scale of the images and the spot diameter, for the transformations and the radius of spots",
  HIRES_IMAGE: "the tissue image, stored as he_image or image (--stain)",
  **dict.fromkeys(POSITIONS, "the position of each spot on the slide and in the tissue image, the spots and obs"),
}
DROPPED_FILES = {
  "tissue_lowres_image.png": "the same tissue image as tissue_hires_image.png, at a lower resolution",
  "detected_tissue_image.jpg": (
    "a quality-control picture of where Space Ranger detected tissue; which spots are under tissue is in the "
    "tissue positions"
  ),
  "aligned_fiducials.jpg": (
    "a quality-control picture of the fiducial frame that Space Ranger aligned to the tissue image; the result is in "
    "the spot positions"
  ),
  "aligned_tissue_image.jpg": (
    "a quality-control picture of the CytAssist image registered onto the tissue image; the result is in the spot "
    "positions"
  ),
  "cytassist_image.tiff": (
    "the low-resolution image that the CytAssist instrument took of the section on the capture area, a second image "
    "of the same section, which the spec has no element for; the spot positions are mapped onto the tissue image"
  ),
  "spatial_enrichment.csv": (
    "Moran's I of each gene, which Space Ranger computed from the counts and the spot positions: an analysis result"
  ),
  "barcode_fluorescence_intensity.csv": (
    "the mean and standard deviation of the fluorescence intensity of each channel of the immunofluorescence image "
    "per spot, which Space Ranger measured: a vendor measurement per spot that the spec has no column for yet"
  ),
}
DROPPED_PREFIXES = {"._": "macOS AppleDouble metadata of the file of the same name without '._', no data"}
# the item, and the element, of the tissue image by stain
IMAGE_ITEMS = {"he": "he_image", "if": "image"}
SPOT_ID = "spot_id"
GENE_EXPRESSION = "Gene Expression"
# the metadata of the feature-barcode matrix that the reader keeps in uns['spatial'], and where the loader stores it
SPACERANGER_METADATA = {"software_version": "spaceranger_version", "chemistry_description": "chemistry_description"}

# What the loader does with each key of the table that the reader makes of the feature-barcode matrix and the tissue
# positions; a key that is in neither stops the loader.
SOURCE_SLOTS = ("obs", "var", "uns", "obsm", "varm", "obsp", "varp", "layers")
KEPT = {
  "obs": {
    "in_tissue": "obs['in_tissue'], as Space Ranger wrote it (1 for every spot of the filtered matrix)",
    "array_row": "obs['array_row'], the row of the spot on the slide",
    "array_col": "obs['array_col'], the column of the spot on the slide",
    SPOT_ID: "obs['spot_id'], the instance key of the table and the index of spots",
    "region": "obs['region'], the region key of the table, which becomes 'spots'",
  },
  "var": {"gene_ids": "the var names and var['feature_id'] of the table"},
  "uns": {
    "spatial": (
      "the Space Ranger metadata in it: software_version as uns['spaceranger_version'] and chemistry_description as "
      "uns['chemistry_description']"
    ),
    "spatialdata_attrs": "replaced by the link of the table to spots by spot_id",
  },
  "obsm": {"spatial": "obsm['spatial'], the spot centres in full-resolution pixels, the units of global"},
}
DROPPED = {
  "var": {
    "feature_types": f"the feature type, which the loader checks is '{GENE_EXPRESSION}' for every feature",
    "genome": "the genome reference of each feature, which the loader prints; --dataset_genome_reference records it",
  },
}

# the items that Space Ranger makes from the slide of the vendor, which are the vendor's unless the arguments say
# otherwise: the spot positions. Who stained and imaged the tissue and who ran Space Ranger to count the reads does not
# show in its output, so the sources of the image and of the counts are always given
VENDOR_ITEMS = ["positions"]
# the items that a Visium output never has; the image of the other stain is added to these
ABSENT_ITEMS = [
  "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "batch", "cell_type",
  "spatial_domain",
]

# the centres of neighbouring spots on a Visium slide are 100 µm apart; on its hexagonal grid, the neighbours of a spot
# are two array columns away in the same row, or one row and one column away
SPOT_DISTANCE = 100
NEIGHBOURS = [(0, 2), (1, 1), (1, -1)]

# Space Ranger gives the diameter of a spot in full-resolution pixels as that of a 65 µm spot, which only holds for
# slides that are not processed with CytAssist
SPOT_DIAMETER = 65

IMAGE_ITEM = IMAGE_ITEMS[par["stain"]]


def provenance(item):
  return dataset_metadata.provenance_keys(item, ITEMS[item])


def with_vendor_sources(items, description):
  """The arguments, with the sources of the `items` that the vendor made: those of `VENDOR_ITEMS` whose source is not
  given as another than `vendor`, described by `description`; an argument replaces any of these."""
  defaults = {}
  for item in [item for item in VENDOR_ITEMS if item in items]:
    if par.get(f"{item}_source") in [None, "vendor"]:
      source, *method, description_key = provenance(item)
      defaults |= {source: "vendor", description_key: description} | dict.fromkeys(method, "algorithmic")
  return defaults | {key: value for key, value in par.items() if value is not None}


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(with_vendor_sources(VENDOR_ITEMS, vendor_description(None)), ITEMS)
  # who stained and imaged the tissue only the user knows; once one of these is given, `check_arguments` names the
  # others
  keys = provenance(IMAGE_ITEM)
  if all(par.get(key) is None for key in keys):
    problems.append(
      f"--{keys[0]} and --{keys[1]} are required: a Visium output has a tissue image, stored as {IMAGE_ITEM} "
      f"(--stain {par['stain']})"
    )
  other_image = next(item for item in IMAGE_ITEMS.values() if item != IMAGE_ITEM)
  problems += [
    f"--{key} is set, but the image of --stain {par['stain']} is stored as {IMAGE_ITEM}, not {other_image}"
    for key in provenance(other_image) if par.get(key) is not None
  ]
  for item in ABSENT_ITEMS:
    problems += [
      f"--{key} is set, but a Visium output has no {ITEMS[item].what}"
      for key in dict.fromkeys([*provenance(item), f"{item}_method"]) if par.get(key) is not None
    ]
  if par.get("annotation_columns"):
    problems.append("--annotation_columns is set, but this loader keeps no annotated columns")
  return problems


def vendor_description(version):
  """A sentence on where the items of the vendor come from, that is true for any Space Ranger output."""
  software = f"Space Ranger {version.removeprefix('spaceranger-')}" if version else "Space Ranger"
  return f"Taken from the output of {software}, which places the spots of the slide on the tissue image."


def dropped_file(name):
  """Why the loader leaves out the file `name` of the spatial outputs, or None when it has no reason to."""
  base = PurePosixPath(name).name
  if base in DROPPED_FILES:
    return DROPPED_FILES[base]
  return next((reason for prefix, reason in DROPPED_PREFIXES.items() if base.startswith(prefix)), None)


def find_spatial_files(names, where):
  """The files among `names` (every file of the spatial outputs, by its path in them) that the reader reads, by file
  name; they are in one directory. Every file is accounted for: one that the loader neither reads nor leaves out for a
  reason fails."""
  found = {}
  for name in [SCALEFACTORS, HIRES_IMAGE, *POSITIONS]:
    matches = sorted(path for path in names if PurePosixPath(path).name == name)
    if len(matches) > 1:
      raise ValueError(f"Expected at most one {name} in '{where}', found {len(matches)}: {matches[:5]}")
    if matches:
      found[name] = matches[0]
  positions = [name for name in POSITIONS if name in found]
  missing = [name for name in [SCALEFACTORS, HIRES_IMAGE] if name not in found]
  if missing or len(positions) != 1:
    raise ValueError(
      f"Expected {SCALEFACTORS}, {HIRES_IMAGE} and one of {', '.join(POSITIONS)} in '{where}', found {sorted(found)}"
    )
  if len({PurePosixPath(path).parent for path in found.values()}) != 1:
    raise ValueError(f"The spatial files in '{where}' are in different directories: {sorted(found.values())}")
  kept = {path: KEPT_FILES[name] for name, path in found.items()}
  dropped = {path: dropped_file(path) for path in names if path not in kept and dropped_file(path) is not None}
  source_keys.check({"files": sorted(names)}, {"files": kept}, {"files": dropped})
  print(f">> The spatial outputs have {spatialdata_utils.count(len(names), 'file')}:", flush=True)
  for path in sorted(names):
    print(f"     {path}: {'read' if path in kept else 'left out'}, {kept.get(path) or dropped[path]}", flush=True)
  return list(found.values())


def extract(archive, directory):
  """Extract the files of `archive` that the reader reads into `directory`, return their paths."""
  with tarfile.open(archive) as tf:
    spatialdata_utils.check_members(tf.getnames(), directory)
    members = {member.name: member for member in tf.getmembers()}
    selected = find_spatial_files([name for name, member in members.items() if not member.isdir()], archive)
    for name in selected:
      if not members[name].isfile():
        raise ValueError(f"Archive member '{name}' is not a regular file")
    print(f">> Extracting {len(selected)} of {len(members)} archive members to '{directory}':", flush=True)
    for name in selected:
      print(f"     {name}", flush=True)
      tf.extract(members[name], directory, filter="data")
  return [directory / name for name in selected]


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
  return float(SPOT_DISTANCE / np.mean(distances)) if distances else None


def check_counts(counts):
  """Counts are non-negative whole numbers."""
  values = sp.csr_matrix(counts).data
  if not np.array_equal(values, np.round(values)):
    raise ValueError("The feature-barcode matrix has counts that are not whole numbers")
  if (values < 0).any():
    raise ValueError("The feature-barcode matrix has negative counts")


def check_feature_types(var):
  """Only genes: a feature of another type, such as an antibody of a gene and protein dataset, would be stored as a
  gene."""
  types = var["feature_types"].astype(str).value_counts()
  others = types.drop(GENE_EXPRESSION, errors="ignore")
  if len(others) > 0:
    listed = ", ".join(f"{n} '{kind}'" for kind, n in others.items())
    raise ValueError(f"The feature-barcode matrix has features that are not '{GENE_EXPRESSION}': {listed}")


def make_table(table, expression, metadata):
  attrs = table.uns["spatialdata_attrs"]
  print(f">> The reader links the table to '{attrs['region']}' by '{attrs['instance_key']}'", flush=True)
  source_keys.check(source_keys.keys(table, SOURCE_SLOTS), KEPT, DROPPED)

  check_feature_types(table.var)
  if "genome" in table.var:
    print(f">> Genomes of the features: {sorted(table.var['genome'].astype(str).unique())}", flush=True)
  print(f">> Chemistry: {metadata.get('chemistry_description')}", flush=True)

  # the gene ids as the index, the gene symbols as in the source
  feature_id = table.var["gene_ids"].astype(str).to_numpy()
  feature_name = gene_symbols(expression, feature_id)
  table.var = pd.DataFrame({"feature_id": feature_id, "feature_name": feature_name}, index=feature_id)
  table.uns = {name: metadata[key] for key, name in SPACERANGER_METADATA.items() if metadata.get(key)}

  # before filtering, so that every count of the source is checked
  check_counts(table.X)
  table = spatialdata_utils.filter_table(table, par, "spot")

  # the counts in layers
  table.layers["counts"] = sp.csr_matrix(table.X).astype(np.int32)
  table.X = None

  # the spot centres are in full-resolution pixels, the units of global
  table.obsm["spatial"] = np.asarray(table.obsm["spatial"], dtype=float)

  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, "spots", instance_key=SPOT_ID)


def make_spots(spots, table):
  """The spots of the table, in its order, with their transformations."""
  return ShapesModel.parse(spots.loc[table.obs[SPOT_ID].to_numpy()])


spatialdata_utils.raise_problems(argument_problems(), "The arguments are invalid:")

# extract next to the output, on the same volume, and only what the reader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with spatialdata_utils.temporary_directory(output.parent, ".visium_") as temp_dir:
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

  # every feature, so that features that are not genes are refused rather than left out silently
  sdata = visium(visium_dir, dataset_id=LIBRARY, var_names_make_unique=False, gex_only=False)
  print(sdata, flush=True)

  metadata = sdata.tables[TABLE].uns["spatial"][LIBRARY]["metadata"]
  print(f">> Space Ranger metadata: {metadata}", flush=True)
  version = metadata.get("software_version")

  # the high-resolution image, named after its stain
  image = sdata.images[f"{LIBRARY}_hires_image"]
  for name in list(sdata.images):
    del sdata.images[name]
  sdata.images[IMAGE_ITEM] = image
  channels = image.coords["c"].values.tolist()
  print(f">> Keeping the high-resolution image as '{IMAGE_ITEM}', with channels {channels}", flush=True)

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
  sdata.tables[TABLE] = make_table(sdata.tables[TABLE], Path(par["input_expression"]), metadata)

  print(">> Making the spots", flush=True)
  spots = sdata.shapes[LIBRARY]
  del sdata.shapes[LIBRARY]
  sdata.shapes["spots"] = make_spots(spots, sdata.tables[TABLE])

  # every element in global only, the full-resolution pixels the spots are in
  spatialdata_utils.to_global(sdata, source=LIBRARY)

  present = present_items(spatialdata_utils.inventory(sdata))
  spatialdata_utils.set_dataset_attrs(
    sdata, with_vendor_sources(present, vendor_description(version)), micrometers_per_unit=micrometers_per_unit
  )

  spatialdata_utils.raise_problems(check(spatialdata_utils.inventory(sdata)), "The store is inconsistent:")

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, output)

  # the image is read lazily from the extracted files: drop it before they are removed
  del sdata, image

print(">> Done", flush=True)
