import re
import shutil
import sys
import tempfile
import time
import http.client
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import anndata as ad
import dask.array as da
import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import shapely
from scipy.signal import correlate
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, PointsModel, ShapesModel
from spatialdata.transformations import Identity, Scale, Sequence, Translation

## VIASH START
par = {
  "mouse": "mouse1_coronal",
  "experiment_id": "220422_wb3_co1_1B_6z18R_merfish5",
  "abca_version": "20231215",
  "base_url": "https://download.brainimagelibrary.org/29/3c/293cc39ceea87f6d",
  "abc_url": "https://allen-brain-cell-atlas.s3-us-west-2.amazonaws.com",
  "dataset_id": "allen_brain_cell_atlas/merfish/mouse1_coronal",
  "dataset_name": "Allen Brain Cell Atlas MERFISH mouse 1 coronal",
  "dataset_summary": "One coronal experiment of the Zhuang lab whole mouse brain MERFISH atlas.",
  "dataset_description": "One coronal experiment of the Zhuang lab whole mouse brain MERFISH atlas.",
  "dataset_url": "https://example.org",
  "dataset_reference": None,
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "NOASSERTION",
  "dataset_license_url": None,
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_applicable",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": None,
  "dataset_cell_filtering": "not_reported",
  "annotation_columns": ["cell_type_class", "cell_type_supertype", "cell_type_cluster"],
  "annotation_columns_source": ["author", "author", "author"],
  "annotation_columns_method": ["unknown", "unknown", "unknown"],
  "annotation_columns_source_description": ["Placeholder.", "Placeholder.", "Placeholder."],
  "counts_source": "author",
  "counts_source_description": "Placeholder.",
  "batch_source": None,
  "batch_source_description": None,
  "cell_type_source": "author",
  "cell_type_method": "unknown",
  "cell_type_source_description": "Placeholder.",
  "image_source": "author",
  "image_source_description": "Placeholder.",
  "he_image_source": None,
  "he_image_source_description": None,
  "transcripts_source": "author",
  "transcripts_source_description": "Placeholder.",
  "nucleus_segmentation_source": None,
  "nucleus_segmentation_method": None,
  "nucleus_segmentation_source_description": None,
  "cell_segmentation_source": "author",
  "cell_segmentation_method": "unknown",
  "cell_segmentation_source_description": "Placeholder.",
  "transcript_assignment_source": None,
  "transcript_assignment_method": None,
  "transcript_assignment_source_description": None,
  "positions_source": None,
  "positions_source_description": None,
  "spatial_domain_source": None,
  "spatial_domain_method": None,
  "spatial_domain_source_description": None,
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "MERFISH",
  "assay_ontology_term_id": "EFO:0008992",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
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

# the size of a camera pixel and the share of a frame over which overlapping frames are blended, as in the upstream
# loader of task_ist_preprocessing
MICROMETERS_PER_PIXEL = 0.109
PERCENT_SCALING = 0.3

# the folders of the raw images on the Brain Image Library
DATA_DIRS = {
  "mouse1_coronal": "coronal_1",
  "mouse2_coronal": "coronal_2",
  "mouse3_sagittal": "sagittal_1",
  "mouse4_sagittal": "sagittal_2",
}

# the Allen Brain Cell Atlas numbers the coronal animals the other way around than the Brain Image Library: its
# Zhuang-ABCA-1 is a female with 147 sections, which the Brain Image Library README calls mouse2_coronal (female,
# 150 slices), and Zhuang-ABCA-2 a male with 66 sections, mouse1_coronal (male, 67 slices)
MOUSE_TO_ABCA_ID = {
  "mouse1_coronal": "Zhuang-ABCA-2",
  "mouse2_coronal": "Zhuang-ABCA-1",
  "mouse3_sagittal": "Zhuang-ABCA-3",
  "mouse4_sagittal": "Zhuang-ABCA-4",
}

# experiments whose DAPI image files have another prefix than their data organization file says
PREFIX_CORRECTIONS = {
  ("mouse1_coronal", "220422_wb3_co1_6B_6z18R_merfish6"): "Epi-750s6-635s6-545s1-473s6-408s6",
  ("mouse1_coronal", "220411_wb3_co1_5B_6z19R_merfish5"): "Epi-750s6-635s6-545s1-473s6-408s6",
  ("mouse1_coronal", "220329_wb3_co1_24_3z19R_merfish5_dryhyb"): "Epi-750s3-635s3-545s1-473s3-408s3",
  ("mouse2_coronal", "220506_wb3_co2_10_5z18R_merfish2"): "Epi-750s5-650s5-560s1-488s5-405s5",
}

# rows of the experiment metadata that are dropped or renamed, as in the upstream loader
DROPPED_EXPERIMENTS = ["220514_sa_8_merfish4_adaptor"]
RENAMED_EXPERIMENTS = {"220627_wb3_sa1_5_5z18R_merfish5": "220627_wb3_sa1_6_5z18R_merfish6"}

# the levels of the ABC taxonomy, by the obs column they are stored in
CELL_TYPE_LEVELS = {
  "cell_type": "subclass",
  "cell_type_class": "class",
  "cell_type_supertype": "supertype",
  "cell_type_cluster": "cluster",
}

# the eight ways a square frame can be flipped and rotated, as functions of the tile as placed
ORIENTATIONS = {
  "as placed": lambda t: t,
  "flipped along y": lambda t: t[::-1, :],
  "flipped along x": lambda t: t[:, ::-1],
  "rotated by 180 degrees": lambda t: t[::-1, ::-1],
  "transposed": lambda t: t.T,
  "transposed and flipped along y": lambda t: t.T[::-1, :],
  "transposed and flipped along x": lambda t: t.T[:, ::-1],
  "transposed and rotated by 180 degrees": lambda t: t.T[::-1, ::-1],
}

USER_AGENT = "Mozilla/5.0 (compatible; generic-client)"
RETRIES = 5
BACKOFF = 5
BLOCK = 8 * 2**20
WORKERS = 4
CHUNK = 1024
N_CHECKED_FOVS = 8

# the DAPI frames line up with the polygons when the frames as placed, shifted by at most the tolerance (µm), correlate
# with the cells above the minimum and at least `ALIGNMENT_MARGIN` times better than any other orientation
ALIGNMENT_TOLERANCE = 2.0
ALIGNMENT_MIN_CORRELATION = 0.1
ALIGNMENT_MARGIN = 1.2

# the largest share of polygons outside the image, and of transcripts outside the tile of their field of view, widened
# by the tolerance (µm)
EXTENT_LIMIT = 0.01
FOV_TOLERANCE = 3.0
CELL_ID = "cell_id"
CELL_TYPE = "cell_type"

# ── provenance ──────────────────────────────────────────────────────────────────────────────────────────────────────

# the items that every dataset of this loader has, whose sources are always given: who took the frames, decoded the
# transcripts, drew the polygons and made the cell types differs per release, and only an audit can say. The counts are
# required by the interface already
GIVEN_ITEMS = ["image", "transcripts", "cell_segmentation", CELL_TYPE]
# the loader assigns the transcripts to the polygons they lie in
LOADER_ITEMS = {
  "transcript_assignment": (
    "The loader assigned each transcript to the cell polygon of the lowest z-plane that it lies in (the first of them "
    "where polygons overlap); transcripts outside every polygon have no cell."
  ),
}
# the items that the Brain Image Library and the Allen Brain Cell Atlas never have
ABSENT_ITEMS = ["he_image", "nucleus_segmentation", "positions", "batch", "spatial_domain"]
# the levels of the taxonomy besides the cell type, which are annotation columns
LEVEL_COLUMNS = [column for column in CELL_TYPE_LEVELS if column != CELL_TYPE]

# ── the keys of the tables of the source ────────────────────────────────────────────────────────────────────────────

# where the loader stores each key of the tables of the source that it reads, per table, and why it leaves out the
# others; a key in neither stops the loader (see `source_keys`). The slots are the tables: the cell table, gene table
# and other slots of the counts (`counts_*`), the cell metadata of the atlas, its gene table, the cell boundaries and
# the decoded spots
TRANSFER = "of the label transfer that assigned the cell types of the atlas"
KEPT = {
  "counts_obs": {
    "sample_id": "obs['sample_id']",
    "fov": "obs['fov']",
    "fov_x": "obs['fov_x'], and the placement of the frames",
    "fov_y": "obs['fov_y'], and the placement of the frames",
    "volume": "obs['volume']",
  },
  "cell_metadata": {
    "cell_label": "the obs names of the table, which it is joined on",
    "brain_section_label": "obs['brain_section_label']",
    "donor_label": "obs['donor_id']",
    "donor_sex": "obs['sex'] and obs['sex_ontology_term_id'], as the labels and terms of CELLxGENE",
    "subclass_confidence_score": "obs['subclass_confidence_score']",
    "cluster_confidence_score": "obs['cluster_confidence_score']",
    "high_quality_transfer": "obs['high_quality_transfer']",
    **{level: f"obs['{column}']" for column, level in CELL_TYPE_LEVELS.items()},
  },
  "genes": {
    "gene_identifier": "var['feature_id'] and the var names",
    "gene_symbol": "joined on var['feature_name']",
  },
  "boundaries": {"cell_id": "the index of cell_boundaries", "boundaryX_z0": "cell_boundaries", "boundaryY_z0": "cell_boundaries"},
  "spots": {
    "global_x": "transcripts['x']",
    "global_y": "transcripts['y']",
    "global_z": "transcripts['z']",
    "target_gene": "transcripts['feature_name']",
    "fov": "the check of the transcripts against the tiles of their field of view",
  },
}
DROPPED = {
  "cell_metadata": {
    "feature_matrix_label": "the name of the expression matrix of the animal, the same for each of its cells",
    "donor_genotype": "the genotype of the animal (wild type, wt/wt), for which the raw spatial format has no column",
    "cluster_alias": "another identifier of the cluster, which is kept as cell_type_cluster",
    "x": "a position of the cell in the reconstructed coordinates of the atlas; the table has those of the polygons",
    "y": "a position of the cell in the reconstructed coordinates of the atlas; the table has those of the polygons",
    "z": "the position of the section in the reconstructed coordinates of the atlas",
    "neurotransmitter": "the neurotransmitter of the cluster, which cell_type_cluster determines",
    **{f"{level}_color": "a colour for plots, which says nothing about the cells" for level in [
      "neurotransmitter", *CELL_TYPE_LEVELS.values(),
    ]},
  },
  "genes": {
    "name": "the full name of the gene",
    "mapped_ncbi_identifier": "the NCBI Gene id of the gene; its Ensembl id is kept",
  },
  "spots": {"barcode_id": "the barcode of the gene in the codebook, which target_gene names"},
}
# the polygons of the other z-planes are left out
Z_PLANE = re.compile(r"boundary[XY]_z(\d+)")


def boundary_dropped(columns):
  """Why the loader leaves out the columns of the cell boundaries of z-planes other than the lowest."""
  return {
    column: "the polygon of a higher z-plane; the loader keeps those of the lowest plane"
    for column in columns if (match := Z_PLANE.fullmatch(column)) and match.group(1) != "0"
  }


def account(slot, found, dropped=None):
  """Fail unless the loader knows every key `found` in the table `slot` of the source."""
  source_keys.check(
    {slot: [str(key) for key in found]}, {slot: KEPT.get(slot, {})}, {slot: {**DROPPED.get(slot, {}), **(dropped or {})}}
  )


def provenance(item):
  return dataset_metadata.provenance_keys(item, ITEMS[item])


def with_loader_sources(par):
  """The arguments, with the sources of the items that the loader makes; a description given replaces the default."""
  defaults = {}
  for item, description in LOADER_ITEMS.items():
    source, *method, description_key = provenance(item)
    defaults |= {source: "loader", description_key: description} | dict.fromkeys(method, "algorithmic")
  return defaults | {key: value for key, value in par.items() if value is not None}


def argument_problems(par):
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(with_loader_sources(par), ITEMS)
  for item in GIVEN_ITEMS:
    missing = [f"--{key}" for key in provenance(item) if par.get(key) is None]
    if missing:
      problems.append(f"{', '.join(missing)} {'is' if len(missing) == 1 else 'are'} required: every dataset of this "
                      f"loader has the {ITEMS[item].what}")
  for item in LOADER_ITEMS:
    source, *method, _ = provenance(item)
    for key, expected in [(source, "loader"), *((key, "algorithmic") for key in method)]:
      if par.get(key) not in [None, expected]:
        problems.append(f"--{key} is '{par[key]}', but the loader makes the {ITEMS[item].what}: expected {expected}")
  for item in ABSENT_ITEMS:
    problems += [
      f"--{key} is set, but a dataset of this loader has no {ITEMS[item].what}"
      for key in [*provenance(item), f"{item}_method"] if par.get(key) is not None
    ]
  columns = par.get("annotation_columns") or []
  if sorted(columns) != sorted(LEVEL_COLUMNS):
    problems.append(
      f"--annotation_columns is {columns}, expected the levels of the taxonomy that the loader keeps besides the cell "
      f"type: {', '.join(LEVEL_COLUMNS)}"
    )
  return problems


def log(message):
  print(f"[{time.strftime('%H:%M:%S')}] >> {message}", flush=True)


# ── sources ─────────────────────────────────────────────────────────────────────────────────────────────────────────


class SourceError(ValueError):
  """A file of the source that is missing or does not have the expected size; retrying does not help."""


class NotFound(SourceError):
  """A file the server does not have."""


def is_remote(url):
  return url.startswith(("http://", "https://"))


def local_path(url):
  return Path(url.removeprefix("file://"))


def join(base, *parts):
  return "/".join([base.rstrip("/"), *parts])


def request(url, start=None, end=None, method="GET"):
  """Open `url`, from byte `start` up to and including byte `end` when given."""
  headers = {"User-Agent": USER_AGENT}
  if start is not None:
    headers["Range"] = f"bytes={start}-{'' if end is None else end}"
  return urllib.request.urlopen(urllib.request.Request(url, headers=headers, method=method), timeout=120)


def retry(what, fn):
  """`fn()`, retried with a growing pause on network errors; a missing file fails at once."""
  for attempt in range(1, RETRIES + 1):
    try:
      return fn()
    except urllib.error.HTTPError as error:
      if error.code == 404:
        raise NotFound(f"'{what}' does not exist on the server") from error
      problem = f"HTTP {error.code}"
    except (urllib.error.URLError, http.client.HTTPException, ConnectionError, TimeoutError, OSError) as error:
      problem = f"{type(error).__name__}: {error}"
    if attempt == RETRIES:
      raise SourceError(f"Reading '{what}' failed {RETRIES} times, last with {problem}")
    log(f"Reading '{what}' failed ({problem}), attempt {attempt} of {RETRIES}")
    time.sleep(BACKOFF * attempt)


def exists(url):
  """Whether the file at `url` exists; only a 404 means it does not, other failures are raised."""
  if not is_remote(url):
    return local_path(url).is_file()
  try:
    retry(url, lambda: request(url, method="HEAD").close())
    return True
  except NotFound:
    return False


def response_total(response, name):
  """The size of the whole file a response is (part of), from its Content-Range or Content-Length."""
  content_range = response.headers.get("Content-Range")
  if content_range:
    return int(content_range.rsplit("/", 1)[1])
  if response.headers.get("Content-Length") is None:
    raise SourceError(f"'{name}' has no Content-Length or Content-Range, so its size cannot be checked")
  return int(response.headers["Content-Length"])


def fetch(url, directory):
  """The path of the file at `url`: a local file as is, a remote one downloaded into `directory`, resuming after an
  interrupted transfer and checked against the size the server gives."""
  if not is_remote(url):
    path = local_path(url)
    if not path.is_file():
      raise SourceError(f"'{url}' does not exist")
    return path
  name = url.rsplit("/", 1)[1]
  path = Path(directory) / name
  part = path.with_name(name + ".part")

  def attempt():
    done = part.stat().st_size if part.exists() else 0
    try:
      response = request(url, start=done or None)
    except urllib.error.HTTPError as error:
      # a partial download that is already complete: nothing is left to send
      if error.code != 416 or not error.headers.get("Content-Range"):
        raise
      total = int(error.headers["Content-Range"].rsplit("/", 1)[1])
      if total != done:
        raise SourceError(f"'{name}' has {total} bytes on the server, the partial download {done}") from error
      return total
    with response:
      total = response_total(response, name)
      mode = "ab" if response.status == 206 else "wb"
      with open(part, mode) as f:
        shutil.copyfileobj(response, f, BLOCK)
    size = part.stat().st_size
    if size != total:
      raise ConnectionError(f"received {size} of {total} bytes")
    return total

  total = retry(url, attempt)
  part.rename(path)
  log(f"Downloaded '{url}' ({total / 1e6:.1f} MB)")
  return path


def read_range(url, start, length, total):
  """`length` bytes of the file at `url` from `start`, after checking that the file has `total` bytes."""
  name = url.rsplit("/", 1)[1]

  def check(size):
    if size != total:
      raise SourceError(f"'{name}' has {size} bytes, expected {total}")

  if not is_remote(url):
    path = local_path(url)
    check(path.stat().st_size)
    with open(path, "rb") as f:
      f.seek(start)
      return f.read(length)

  def attempt():
    with request(url, start=start, end=start + length - 1) as response:
      check(response_total(response, name))
      skipped = start if response.status == 206 else 0
      # a server that ignores the range sends the file from its start
      while skipped < start and (data := response.read(min(BLOCK, start - skipped))):
        skipped += len(data)
      data = response.read(length)
    if len(data) != length:
      raise ConnectionError(f"received {len(data)} of {length} bytes of '{name}'")
    return data

  return retry(url, attempt)


def read_text(url):
  if not is_remote(url):
    return local_path(url).read_text()
  return retry(url, lambda: request(url).read().decode())


# ── metadata ────────────────────────────────────────────────────────────────────────────────────────────────────────


def find_sample(experiments, mouse, experiment_id):
  """The sample id of an experiment in the experiment metadata, after the upstream loader's corrections."""
  experiments = experiments[~experiments["experiment_id"].isin(DROPPED_EXPERIMENTS)].copy()
  experiments["experiment_id"] = experiments["experiment_id"].replace(RENAMED_EXPERIMENTS)
  rows = experiments[(experiments["animal_id"] == mouse) & (experiments["experiment_id"] == experiment_id)]
  if len(rows) == 0:
    raise ValueError(f"Experiment '{experiment_id}' of '{mouse}' is not in the experiment metadata")
  return str(rows["sample_id"].iloc[0])


def dapi_channel(organization, mouse, experiment_id):
  """The file prefix and the frames of the DAPI channel, one frame per z-plane, from a data organization table."""
  row = organization[organization["channelName"] == "DAPI"].iloc[0]
  frames = [int(n) for n in re.findall(r"\d+", str(row["frame"]))]
  prefix = PREFIX_CORRECTIONS.get((mouse, experiment_id), row["imageType"])
  return prefix, frames


def parse_inf(text):
  """The frame height, width, number of frames and byte order of a dax file, from its .inf file."""
  dims = re.search(r"frame dimensions = (\d+) x (\d+)", text)
  frames = re.search(r"number of frames = (\d+)", text)
  if dims is None or frames is None:
    raise SourceError("The .inf file has no frame dimensions or number of frames")
  endian = re.search(r" (big|little) endian", text)
  order = ">" if endian and endian.group(1) == "big" else "<"
  return int(dims.group(2)), int(dims.group(1)), int(frames.group(1)), order


def fov_positions(obs):
  """The position of each field of view (`fov_x`, `fov_y`, in micrometers) of the cells in `obs`."""
  fovs = obs[["fov", "fov_x", "fov_y"]].drop_duplicates()
  if fovs["fov"].duplicated().any():
    raise ValueError(f"Fields of view with several positions: {sorted(fovs.loc[fovs['fov'].duplicated(), 'fov'])[:5]}")
  return fovs.astype({"fov": int}).sort_values("fov").set_index("fov")


# ── the mosaic ──────────────────────────────────────────────────────────────────────────────────────────────────────

# The upstream loader puts row r of a frame at x = fov_x - r * µm/px and column c at y = fov_y + c * µm/px. global is
# the pixel grid of the stitched image, with x and y in the directions of the authors' micrometers: a frame becomes a
# tile by flipping its rows and transposing it, and a position in micrometers maps to global by subtracting the
# smallest position covered and dividing by the pixel size.


def frame_to_tile(frame):
  """A frame (rows, columns as read from the dax file) as a tile of the stitched image (y, x)."""
  return frame[..., ::-1, :].swapaxes(-1, -2)


def make_mosaic(fovs, size, mpp=MICROMETERS_PER_PIXEL):
  """The pixel offsets (`ox`, `oy`) of the tile of each field of view, the image shape and the origin of global in
  micrometers, for frames of `size` x `size` pixels at the positions in `fovs`."""
  x_min, y_min = fovs["fov_x"].min(), fovs["fov_y"].min()
  offsets = pd.DataFrame({
    "ox": np.rint((fovs["fov_x"] - x_min) / mpp).astype(int),
    "oy": np.rint((fovs["fov_y"] - y_min) / mpp).astype(int),
  }, index=fovs.index)
  shape = (int(offsets["oy"].max()) + size, int(offsets["ox"].max()) + size)
  origin = (x_min - size * mpp, y_min)
  return {"offsets": offsets, "shape": shape, "origin": origin, "size": size, "mpp": mpp}


def to_global(xy, mosaic):
  """Positions in micrometers (an n x 2 array of x, y) in global."""
  return (np.asarray(xy, dtype=float) - np.asarray(mosaic["origin"])) / mosaic["mpp"]


def from_global(xy, mosaic):
  return np.asarray(xy, dtype=float) * mosaic["mpp"] + np.asarray(mosaic["origin"])


def transformation(mosaic):
  """The transformation from micrometers to global."""
  return Sequence([
    Translation([-mosaic["origin"][0], -mosaic["origin"][1]], axes=("x", "y")),
    Scale([1 / mosaic["mpp"]] * 2, axes=("x", "y")),
  ])


def blend_weights(size, percent_scaling=PERCENT_SCALING):
  """The weight of each pixel of a tile where tiles overlap: one in the centre, falling to almost zero at the edges
  along a cosine (the linear blending of the Fiji stitching plugin, as in the upstream loader)."""
  loc = np.arange(size)
  value = np.maximum(1, np.minimum(loc + 1, size - loc)).astype(float)
  blend = round(percent_scaling * 0.5 * size)
  value = np.where(value < blend, value / blend, 1.0)
  distance = np.outer(value, value)
  weight = np.where(distance == 1, 1.0, (np.cos((1 - distance) * np.pi) + 1) / 2)
  return np.maximum(weight, 0.00001).astype(np.float32)


def stitch_block(y0, y1, x0, x1, tiles, mosaic, weights):
  """The stitched image in the rows y0:y1 and columns x0:x1: the weighted mean of the tiles that cover each pixel."""
  size = mosaic["size"]
  offsets = mosaic["offsets"]
  total = np.zeros((y1 - y0, x1 - x0))
  weight = np.zeros((y1 - y0, x1 - x0))
  overlap = (offsets["oy"] < y1) & (offsets["oy"] + size > y0) & (offsets["ox"] < x1) & (offsets["ox"] + size > x0)
  for fov, ox, oy in offsets.loc[overlap, ["ox", "oy"]].itertuples():
    if fov not in tiles:
      continue
    tile = np.load(tiles[fov], mmap_mode="r")
    ty0, ty1 = max(y0, oy), min(y1, oy + size)
    tx0, tx1 = max(x0, ox), min(x1, ox + size)
    w = weights[ty0 - oy:ty1 - oy, tx0 - ox:tx1 - ox]
    total[ty0 - y0:ty1 - y0, tx0 - x0:tx1 - x0] += w * tile[ty0 - oy:ty1 - oy, tx0 - ox:tx1 - ox]
    weight[ty0 - y0:ty1 - y0, tx0 - x0:tx1 - x0] += w
  out = np.divide(total, weight, out=np.zeros_like(total), where=weight > 0)
  return np.rint(out).astype(np.uint16)


def stitched_image(tiles, mosaic):
  """The stitched image as a lazy (1, y, x) array, computed one chunk at a time from the tiles on disk."""
  weights = blend_weights(mosaic["size"])

  def block(block_info=None):
    (y0, y1), (x0, x1) = block_info[None]["array-location"]
    return stitch_block(y0, y1, x0, x1, tiles, mosaic, weights)

  image = da.map_blocks(block, chunks=da.core.normalize_chunks(CHUNK, mosaic["shape"]), dtype=np.uint16)
  return image[None]


# ── the frames ──────────────────────────────────────────────────────────────────────────────────────────────────────


def find_naming(image_url, prefix, fov):
  """The digits and suffix of the dax file names of an experiment, found by trying the variants the archive uses."""
  for digits, suffix in [(3, ""), (3, "_0"), (4, ""), (4, "_0")]:
    if exists(join(image_url, f"{prefix}_{fov:0{digits}d}{suffix}.dax")):
      return digits, suffix
  raise SourceError(f"No dax file of field of view {fov} with prefix '{prefix}' in '{image_url}'")


def read_dapi(image_url, stem, frames):
  """The maximum projection of the DAPI frames of one field of view, as a tile, and the number of bytes read."""
  height, width, n_frames, endian = parse_inf(read_text(join(image_url, f"{stem}.inf")))
  if height != width:
    raise SourceError(f"'{stem}.dax' has frames of {height} x {width} pixels, expected square frames")
  if max(frames) >= n_frames:
    raise SourceError(f"'{stem}.dax' has {n_frames} frames, the DAPI channel needs frame {max(frames)}")
  frame_bytes = height * width * 2
  projection = np.zeros((height, width), dtype=np.uint16)
  for frame in frames:
    data = read_range(join(image_url, f"{stem}.dax"), frame * frame_bytes, frame_bytes, n_frames * frame_bytes)
    np.maximum(projection, np.frombuffer(data, dtype=f"{endian}u2").reshape(height, width), out=projection)
  return frame_to_tile(projection), len(frames) * frame_bytes


def download_tiles(fovs, image_url, prefix, naming, frames, directory):
  """Read the DAPI frames of `fovs` into one tile per field of view in `directory`, a few at a time."""
  digits, suffix = naming

  def one(fov):
    tile, n_bytes = read_dapi(image_url, f"{prefix}_{fov:0{digits}d}{suffix}", frames)
    path = Path(directory) / f"tile_{fov}.npy"
    np.save(path, np.ascontiguousarray(tile))
    return fov, path, n_bytes, tile.shape[0]

  with ThreadPoolExecutor(WORKERS) as pool:
    return list(pool.map(one, fovs))


# ── cells and transcripts ───────────────────────────────────────────────────────────────────────────────────────────


def parse_polygon(xs, ys):
  """A polygon from two strings of comma-separated coordinates, or None when there is no polygon."""
  if not isinstance(xs, str) or not isinstance(ys, str):
    return None
  x = np.array(xs.split(","), dtype=float)
  y = np.array(ys.split(","), dtype=float)
  if len(x) != len(y) or len(x) < 3:
    return None
  return shapely.Polygon(np.column_stack([x, y]))


def read_boundaries(path, cells):
  """The polygons of the lowest z-plane of `cells`, in micrometers, indexed by cell id."""
  header = pd.read_csv(path, nrows=0).columns
  # the first column is the cell id, without a name
  others = [str(column) for column in header[1:]]
  account("boundaries", [CELL_ID, *others], boundary_dropped(others))
  table = pd.read_csv(path, usecols=[header[0], "boundaryX_z0", "boundaryY_z0"], index_col=0, dtype=str)
  table.index = table.index.astype(str)
  table = table[table.index.isin(cells)]
  geometry = [parse_polygon(xs, ys) for xs, ys in zip(table["boundaryX_z0"], table["boundaryY_z0"])]
  polygons = gpd.GeoSeries(geometry, index=table.index)
  return polygons[polygons.notna()]


def assign(xy, polygons, chunk=5_000_000):
  """The position in `polygons` of the polygon each point (an n x 2 array) lies in, -1 for points in none; a point in
  several polygons goes to the first of them."""
  tree = shapely.STRtree(np.asarray(polygons))
  result = np.full(len(xy), -1, dtype=np.int64)
  for start in range(0, len(xy), chunk):
    points = shapely.points(xy[start:start + chunk])
    point, polygon = tree.query(points, predicate="within")
    order = np.lexsort((polygon, point))
    point, polygon = point[order], polygon[order]
    first = np.r_[True, point[1:] != point[:-1]]
    result[start + point[first]] = polygon[first]
  return result


def covered(xy, mosaic, step=16):
  """Whether each position in global (an n x 2 array) lies in the tile of a field of view: looked up in a grid of
  `step` pixels, and tested against the tiles for the blocks of the grid on the edge of a tile."""
  height, width = mosaic["shape"]
  size = mosaic["size"]
  offsets = mosaic["offsets"][["ox", "oy"]].to_numpy()
  full = np.zeros((height // step + 1, width // step + 1), dtype=bool)
  touched = np.zeros_like(full)
  for ox, oy in offsets:
    full[-(-oy // step):(oy + size) // step, -(-ox // step):(ox + size) // step] = True
    touched[oy // step:(oy + size - 1) // step + 1, ox // step:(ox + size - 1) // step + 1] = True
  col = np.floor(xy[:, 0] / step).astype(np.int64)
  row = np.floor(xy[:, 1] / step).astype(np.int64)
  inside = (col >= 0) & (row >= 0) & (col < full.shape[1]) & (row < full.shape[0])
  result = np.zeros(len(xy), dtype=bool)
  result[inside] = full[row[inside], col[inside]]
  edge = np.flatnonzero(inside & ~result)
  edge = edge[touched[row[edge], col[edge]]]
  for ox, oy in offsets:
    x, y = xy[edge, 0], xy[edge, 1]
    result[edge] |= (x >= ox) & (x < ox + size) & (y >= oy) & (y < oy + size)
  return result


def read_spots(path):
  """The decoded spots of an experiment, positions in micrometers, with their field of view when the file has it."""
  columns = ["fov", "global_x", "global_y", "global_z", "target_gene"]
  header = set(pd.read_csv(path, nrows=0).columns)
  account("spots", sorted(header))
  spots = pd.read_csv(path, usecols=[column for column in columns if column in header], engine="pyarrow")
  result = pd.DataFrame({
    "x": spots["global_x"].astype("float64"),
    "y": spots["global_y"].astype("float64"),
    "z": spots["global_z"].astype("float64"),
    "feature_name": spots["target_gene"].astype(str).astype("category"),
  })
  if "fov" in spots.columns:
    result["fov"] = spots["fov"].astype("int64")
  return result


# the columns of the cell metadata of the atlas that are kept as they are: the section, as text, and how confident the
# label transfer was in the cell types, as numbers and as whether it passed the quality threshold of the atlas
SECTION = "brain_section_label"
SCORES = ["subclass_confidence_score", "cluster_confidence_score"]
HIGH_QUALITY = "high_quality_transfer"
BOOLEANS = {"true": True, "false": False}
DONOR, SEX = "donor_label", "donor_sex"
# the sex of the animal as the label and the PATO term of CELLxGENE, by the value of the atlas after trimming and
# lower-casing; release 20231215 has `F` (Zhuang-ABCA-1) and `M` (Zhuang-ABCA-2 to 4)
SEXES = {
  "f": ("female", "PATO:0000383"), "female": ("female", "PATO:0000383"),
  "m": ("male", "PATO:0000384"), "male": ("male", "PATO:0000384"),
}


def sex_columns(values):
  """`obs['sex']` and `obs['sex_ontology_term_id']` from the `donor_sex` of the atlas, missing where it is."""
  print(f">> The atlas gives the sexes {sorted(values.dropna().unique())}", flush=True)
  keys = values.str.strip().str.lower()
  unknown = sorted(values[keys.notna() & ~keys.isin(list(SEXES))].unique())
  if unknown:
    raise ValueError(f"Column '{SEX}' of the cell metadata has the value {unknown[0]!r}, which is neither female nor male")
  labels = keys.map(lambda key: SEXES[key][0] if isinstance(key, str) else None)
  terms = keys.map(lambda key: SEXES[key][1] if isinstance(key, str) else None)
  return pd.Categorical(labels), pd.Categorical(terms)


def read_annotations(path, cells):
  """The four levels of the ABC taxonomy of `cells`, their section and the confidence of their cell types, missing
  for cells the atlas did not annotate."""
  header = pd.read_csv(path, nrows=0).columns
  account("cell_metadata", header)
  columns = ["cell_label", SECTION, DONOR, SEX, *SCORES, HIGH_QUALITY, *CELL_TYPE_LEVELS.values()]
  annotations = pd.read_csv(path, usecols=columns, dtype=str, engine="pyarrow").set_index("cell_label")
  annotations = annotations[annotations.index.isin(cells)]
  result = pd.DataFrame(index=pd.Index(cells, dtype=str))
  for column, level in {**CELL_TYPE_LEVELS, SECTION: SECTION, "donor_id": DONOR}.items():
    values = annotations[level].reindex(result.index)
    result[column] = pd.Categorical(values, categories=sorted(values.dropna().unique()))
  for column in SCORES:
    result[column] = pd.to_numeric(annotations[column].reindex(result.index), errors="raise").astype("float64")
  flags = annotations[HIGH_QUALITY].reindex(result.index)
  unknown = sorted(set(flags.dropna().str.lower()) - set(BOOLEANS))
  if unknown:
    raise ValueError(f"Column '{HIGH_QUALITY}' of the cell metadata has values other than True and False: {unknown[:5]}")
  result[HIGH_QUALITY] = flags.str.lower().map(BOOLEANS).astype("boolean")
  result["sex"], result["sex_ontology_term_id"] = sex_columns(annotations[SEX].reindex(result.index))
  return result


def read_genes(path):
  genes = pd.read_csv(path)
  account("genes", genes.columns)
  return genes


def feature_ids(symbols, genes):
  """The Ensembl id of each gene symbol from the ABC gene metadata, the symbol itself for genes it does not list."""
  ids = genes.drop_duplicates("gene_symbol").set_index("gene_symbol")["gene_identifier"]
  mapped = pd.Series(symbols, index=symbols).map(ids)
  return mapped.fillna(pd.Series(symbols, index=symbols)).to_numpy(dtype=str), int(mapped.isna().sum())


# ── the check of the image against the polygons ─────────────────────────────────────────────────────────────────────


def binned(image, step):
  """`image` in blocks of `step` x `step` pixels, clipped at its 99th percentile so that a few bright spots do not
  outweigh the nuclei."""
  height, width = image.shape[0] // step * step, image.shape[1] // step * step
  blocks = image[:height, :width].reshape(height // step, step, width // step, step).mean(axis=(1, 3))
  return np.minimum(blocks, np.percentile(blocks, 99))


def correlation_maps(tile, mask):
  """The Pearson correlation of each orientation of `tile` with every window of `mask` of its size."""
  n = tile.size
  ones = np.ones(tile.shape)
  mask_sum = correlate(mask, ones, mode="valid", method="fft")
  mask_sq = correlate(mask**2, ones, mode="valid", method="fft")
  mask_sd = np.sqrt(np.maximum(mask_sq / n - (mask_sum / n) ** 2, 0))
  maps = []
  for orient in ORIENTATIONS.values():
    t = orient(tile).astype(float)
    t = t - t.mean()
    sd = t.std()
    product = correlate(mask, t, mode="valid", method="fft")
    with np.errstate(invalid="ignore", divide="ignore"):
      maps.append(np.where((mask_sd > 1e-9) & (sd > 0), product / (n * sd * mask_sd), 0.0))
  return np.stack(maps)


def cell_mask(fov, mosaic, polygons, step, margin):
  """Whether the centre of each `step` x `step` block around the tile of `fov` (`margin` blocks wider on each side)
  lies in a cell."""
  ox, oy = mosaic["offsets"].loc[fov, ["ox", "oy"]]
  n = mosaic["size"] // step + 2 * margin
  centres = (np.arange(n) - margin) * step + step / 2
  xx, yy = np.meshgrid(ox + centres, oy + centres)
  xy = from_global(np.column_stack([xx.ravel(), yy.ravel()]), mosaic)
  return (assign(xy, polygons) >= 0).reshape(n, n).astype(float)


def check_alignment(tiles, mosaic, polygons):
  """Fail unless the DAPI tiles line up with the cell polygons as placed: of every orientation of the tiles and every
  shift of up to a quarter of a frame, the tiles as placed, shifted by at most `ALIGNMENT_TOLERANCE` µm, correlate
  best with the cells, at least `ALIGNMENT_MARGIN` times better than any other orientation and above
  `ALIGNMENT_MIN_CORRELATION`."""
  size, mpp = mosaic["size"], mosaic["mpp"]
  step = max(1, size // 128)
  margin = size // step // 4
  maps = np.mean([
    correlation_maps(binned(np.load(path), step), cell_mask(fov, mosaic, polygons, step, margin))
    for fov, path in tiles.items()
  ], axis=0)
  names = list(ORIENTATIONS)
  scores = maps.reshape(len(names), -1).max(axis=1)
  log(
    f"DAPI against the cell polygons in {len(tiles)} fields of view, best correlation per orientation: "
    + ", ".join(f"{name} {score:.3f}" for name, score in zip(names, scores))
  )

  # the best correlation as placed within the tolerance, and the best match of all
  reach = int(ALIGNMENT_TOLERANCE / (step * mpp))
  window = maps[0, margin - reach:margin + reach + 1, margin - reach:margin + reach + 1]
  placed = float(window.max())
  best = np.unravel_index(np.argmax(maps), maps.shape)
  shift = ((best[2] - margin) * step * mpp, (best[1] - margin) * step * mpp)
  other = int(np.argmax(scores[1:])) + 1
  detail = (
    f"they match best {names[best[0]]} and shifted by x {shift[0]:.1f}, y {shift[1]:.1f} µm "
    f"(correlation {maps[best]:.3f}; {placed:.3f} as placed, within {ALIGNMENT_TOLERANCE} µm)"
  )
  log(detail[0].upper() + detail[1:])
  problem = alignment_problem(placed, scores[other], shifted=placed < maps[best], other_name=names[other])
  if problem:
    raise ValueError(f"The DAPI frames do not line up with the cell polygons: {problem}; {detail}")


def alignment_problem(placed, other, shifted, other_name="another orientation"):
  """Why the correlation as placed (`placed`, within the tolerance) does not pass against the best correlation of the
  other orientations (`other`) and whether a shift beyond the tolerance fits better (`shifted`), or None."""
  if placed < ALIGNMENT_MIN_CORRELATION:
    return f"the correlation as placed ({placed:.3f}) is below the minimum of {ALIGNMENT_MIN_CORRELATION}"
  if placed < ALIGNMENT_MARGIN * other:
    return f"as placed ({placed:.3f}) is not {ALIGNMENT_MARGIN} times better than {other_name} ({other:.3f})"
  if shifted:
    return f"the frames fit better shifted by more than {ALIGNMENT_TOLERANCE} µm"
  return None


def check_extent(polygons, mosaic):
  """Fail when more than `EXTENT_LIMIT` of the polygons lie outside the image, in global."""
  height, width = mosaic["shape"]
  bounds = polygons.bounds.to_numpy()
  low, high = to_global(bounds[:, :2], mosaic), to_global(bounds[:, 2:], mosaic)
  share = np.mean(~(in_image(low, width, height) & in_image(high, width, height))) if len(bounds) else 0.0
  log(f"{share:.2%} of the polygons lie outside the image of {width} x {height} pixels")
  if share > EXTENT_LIMIT:
    raise ValueError(f"{share:.1%} of the polygons lie outside the image, more than {EXTENT_LIMIT:.0%}")


def check_transcripts(xy, fov, inside, polygons, mosaic):
  """Fail when more than `EXTENT_LIMIT` of the transcripts (`xy`, in global) of the fields of view of the mosaic lie
  outside the tile of their field of view (`fov`), widened by `FOV_TOLERANCE` µm, as when they are shifted against the
  image; transcripts of other fields of view are not counted. Without `fov`, or when fewer than half of the
  transcripts in the mosaic (`inside`) have a field of view of the mosaic, as when the numbering differs from that of
  the counts, the transcripts in the bounding box of the polygons that lie outside the mosaic are counted instead."""
  if fov is None:
    log("The transcripts have no field of view: checking those in the bounding box of the cells against the mosaic")
    check_transcripts_in_box(xy, inside, polygons, mosaic)
    return
  offsets = mosaic["offsets"]
  known = np.isin(fov, offsets.index)
  n_inside, n_known = int(inside.sum()), int((known & inside).sum())
  if n_known < n_inside / 2:
    log(
      f"Only {n_known} of the {n_inside} transcripts in the mosaic have a field of view of the mosaic: checking those "
      "in the bounding box of the cells against the mosaic"
    )
    check_transcripts_in_box(xy, inside, polygons, mosaic)
    return
  log(f"{int((~known).sum())} transcripts of fields of view without cells of the sample are not checked")
  checked = xy[known]
  low = offsets.reindex(fov[known])[["ox", "oy"]].to_numpy() - FOV_TOLERANCE / mosaic["mpp"]
  high = low + mosaic["size"] + 2 * FOV_TOLERANCE / mosaic["mpp"]
  own = ((checked >= low) & (checked < high)).all(axis=1)
  share = (~own).sum() / max(len(own), 1)
  log(f"{share:.2%} of the {len(own)} transcripts lie outside the tile of their field of view")
  if share > EXTENT_LIMIT:
    raise ValueError(
      f"{share:.1%} of the transcripts lie outside the tile of their field of view (widened by {FOV_TOLERANCE} µm), "
      f"more than {EXTENT_LIMIT:.0%}"
    )


def check_transcripts_in_box(xy, inside, polygons, mosaic):
  """Fail when more than `EXTENT_LIMIT` of the transcripts (`xy`, in global) in the bounding box of the polygons lie
  outside the fields of view of the sample (`inside` is False)."""
  (x0, y0), (x1, y1) = to_global(np.reshape(polygons.total_bounds, (2, 2)), mosaic)
  box = (xy[:, 0] >= x0) & (xy[:, 0] <= x1) & (xy[:, 1] >= y0) & (xy[:, 1] <= y1)
  share = (box & ~inside).sum() / max(box.sum(), 1)
  log(
    f"{share:.2%} of the {int(box.sum())} transcripts in the bounding box of the cell polygons lie outside the fields "
    "of view of the sample"
  )
  if share > EXTENT_LIMIT:
    raise ValueError(
      f"{share:.1%} of the transcripts in the bounding box of the cell polygons lie outside the fields of view of the "
      f"sample, more than {EXTENT_LIMIT:.0%}"
    )


def in_image(xy, width, height):
  """Whether each position in global (an n x 2 array) lies in an image of `width` x `height` pixels."""
  return (xy[:, 0] >= 0) & (xy[:, 1] >= 0) & (xy[:, 0] <= width) & (xy[:, 1] <= height)


# ── the store ───────────────────────────────────────────────────────────────────────────────────────────────────────


def categorical_obs(obs):
  """`obs` with its text columns as categorical columns of strings, missing values kept missing."""
  obs = obs.copy()
  for column in obs.columns:
    values = obs[column]
    text = pd.api.types.is_object_dtype(values) or pd.api.types.is_string_dtype(values)
    if isinstance(values.dtype, pd.CategoricalDtype) or not text:
      continue
    obs[column] = values.map(lambda value: value if pd.isna(value) else str(value)).astype("category")
  return obs


def check_counts(matrix):
  """Fail unless `matrix` holds counts: non-negative whole numbers, such as the raw counts and not the log2 values
  that the atlas also publishes."""
  values = matrix.data if sp.issparse(matrix) else np.asarray(matrix)
  if not np.isfinite(values).all() or not np.array_equal(values, np.round(values)):
    raise ValueError("The raw counts are not whole numbers, so they may be normalised or log-transformed")
  if (values < 0).any():
    raise ValueError("The raw counts have negative values")
  if values.size and values.max() > np.iinfo(np.int32).max:
    raise ValueError("The raw counts do not fit in 32-bit integers")


def account_counts(adata):
  """Fail unless the loader knows every key of the counts: its cell table (`counts_obs`), gene table (`counts_var`)
  and other slots, of which X holds the counts."""
  for slot, keys in source_keys.keys(adata).items():
    account(f"counts_{slot}", keys)


def make_table(counts, annotations, polygons, genes, mosaic, par):
  """The table: integer counts of the cells with a polygon, the four taxonomy levels, the centroids in global."""
  check_counts(counts.X)
  ids, n_unmapped = feature_ids(counts.var_names.astype(str).to_numpy(), genes)
  log(f"{counts.n_vars} genes, {n_unmapped} without an Ensembl id in the ABC gene metadata")
  if pd.Index(ids).duplicated().any():
    raise ValueError(f"Genes with the same feature id: {sorted(pd.Index(ids)[pd.Index(ids).duplicated()])[:5]}")
  obs = categorical_obs(counts.obs[list(KEPT["counts_obs"])])
  table = ad.AnnData(
    obs=pd.concat([obs, annotations.loc[counts.obs_names]], axis=1),
    var=pd.DataFrame({"feature_id": ids, "feature_name": counts.var_names.astype(str)}, index=ids),
    layers={"counts": sp.csr_matrix(counts.X).astype(np.int32)},
  )
  centroids = shapely.get_coordinates(polygons.loc[table.obs_names].centroid)
  table.obsm["spatial"] = to_global(centroids, mosaic)
  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, "cell_boundaries", instance_key=CELL_ID)


def make_transcripts(spots, mosaic):
  points = PointsModel.parse(
    spots,
    coordinates={"x": "x", "y": "y", "z": "z"},
    feature_key="feature_name",
    instance_key=CELL_ID,
    transformations={"global": transformation(mosaic)},
  )
  return points[["x", "y", "z", "feature_name", CELL_ID]]


def read_cells(base, mouse, experiment_id, work):
  """The raw counts of the cells of an experiment that have a polygon, their polygons, the positions of the fields of
  view and the DAPI channel."""
  experiments = pd.read_csv(fetch(join(base, "additional_files", "experiment_metadata.csv"), work))
  sample_id = find_sample(experiments, mouse, experiment_id)
  organization = pd.read_csv(
    fetch(join(base, "additional_files", "dataorganization", mouse, f"dataorganization_{experiment_id}.csv"), work)
  )
  prefix, frames = dapi_channel(organization, mouse, experiment_id)
  log(f"Sample '{sample_id}'; DAPI in frames {frames} of the files '{prefix}_*.dax'")

  # only the rows of the sample are read from the counts of the whole animal
  log("Reading the raw counts of the sample")
  path = fetch(join(base, "processed_data", "counts_updated", f"raw_counts_{mouse}.h5ad"), work)
  backed = ad.read_h5ad(path, backed="r")
  account_counts(backed)
  counts = backed[(backed.obs["sample_id"].astype(str) == sample_id).to_numpy()].to_memory()
  backed.file.close()
  counts.obs_names = counts.obs_names.astype(str)
  if counts.n_obs == 0:
    raise ValueError(f"The raw counts have no cells of sample '{sample_id}'")
  fovs = fov_positions(counts.obs)
  log(f"{counts.n_obs} cells in {len(fovs)} fields of view")

  log("Reading the cell boundaries")
  polygons = read_boundaries(
    fetch(join(base, "processed_data", "cell_boundaries_updated", mouse, f"{experiment_id}.csv"), work),
    set(counts.obs_names),
  )
  counts = counts[counts.obs_names.isin(polygons.index)].copy()
  log(f"{counts.n_obs} cells in the author segmentation have counts")
  return counts, polygons.loc[counts.obs_names], fovs, prefix, frames


def place_tiles(image_url, prefix, frames, fovs, polygons, order, directory):
  """The DAPI tiles of the fields of view first in `order` in `directory`, and the mosaic of all fields of view,
  checked against the polygons."""
  naming = find_naming(image_url, prefix, int(fovs.index[0]))
  first = download_tiles(order[:N_CHECKED_FOVS], image_url, prefix, naming, frames, directory)
  mosaic = make_mosaic(fovs, first[0][3])
  check_alignment({fov: path for fov, path, *_ in first}, mosaic, polygons)
  check_extent(polygons, mosaic)
  return naming, first, mosaic


def read_other_tiles(image_url, prefix, naming, frames, order, directory, first, mosaic):
  """The DAPI tile of each field of view in `directory`, reading those not in `first`."""
  results = first + download_tiles(order[N_CHECKED_FOVS:], image_url, prefix, naming, frames, directory)
  sizes = sorted({size for *_, size in results})
  if sizes != [mosaic["size"]]:
    raise SourceError(f"The DAPI frames have different sizes: {sizes}")
  log(
    f"{len(results)} fields of view, {len(results) * len(frames)} frames, "
    f"{sum(n for _, _, n, _ in results) / 1e6:.1f} MB; image of {mosaic['shape'][1]} x {mosaic['shape'][0]} pixels"
  )
  return {fov: path for fov, path, *_ in results}


def read_transcripts(path, mosaic, polygons):
  """The transcripts in the fields of view of the sample, each with the cell it lies in."""
  spots = read_spots(path)
  xy = spots[["x", "y"]].to_numpy()
  xy_global = to_global(xy, mosaic)
  inside = covered(xy_global, mosaic)
  check_transcripts(xy_global, spots["fov"].to_numpy() if "fov" in spots else None, inside, polygons, mosaic)
  log(f"{len(spots)} transcripts, {int((~inside).sum())} outside the fields of view of the sample are dropped")
  spots, xy = spots[inside].drop(columns="fov", errors="ignore").reset_index(drop=True), xy[inside]
  cell = assign(xy, polygons)
  spots[CELL_ID] = pd.array(np.where(cell >= 0, polygons.index.to_numpy()[np.maximum(cell, 0)], None), dtype="string")
  log(f"{int((cell >= 0).sum())} of {len(spots)} transcripts ({(cell >= 0).mean():.1%}) lie in a cell")
  return spots


def main(par, meta):
  spatialdata_utils.raise_problems(argument_problems(par), "The arguments are invalid:")
  mouse, experiment_id = par["mouse"], par["experiment_id"]
  base, abc = par["base_url"].rstrip("/"), par["abc_url"].rstrip("/")
  abca_id = MOUSE_TO_ABCA_ID[mouse]
  output = Path(par["output"]).resolve()
  output.parent.mkdir(parents=True, exist_ok=True)

  # downloads go next to the output, on the same volume, and are removed afterwards
  with tempfile.TemporaryDirectory(dir=output.parent, prefix=".abc_merfish_") as work:
    log(f"Reading the experiment metadata of '{experiment_id}' ({mouse})")
    counts, polygons, fovs, prefix, frames = read_cells(base, mouse, experiment_id, work)

    log("Reading the ABC cell and gene metadata")
    abc_dir = join(abc, "metadata", abca_id, par["abca_version"])
    annotations = read_annotations(
      fetch(join(abc_dir, "views", "cell_metadata_with_cluster_annotation.csv"), work), counts.obs_names
    )
    n_annotated = int(annotations["cell_type"].notna().sum())
    log(f"{n_annotated} of {counts.n_obs} cells have an annotation in {abca_id}")
    if n_annotated == 0:
      raise ValueError(
        f"None of the {counts.n_obs} cells has an annotation in {abca_id}, "
        "the mouse may be mapped to the wrong ABC dataset"
      )
    genes = read_genes(fetch(join(abc_dir, "gene.csv"), work))

    # the fields of view with the most cells first, for the check of the placement
    log("Reading the DAPI frames of the fields of view with the most cells")
    order = counts.obs["fov"].astype(int).value_counts().reindex(fovs.index).fillna(0)
    order = order.sort_values(ascending=False, kind="stable").index.tolist()
    tile_dir = Path(work) / "tiles"
    tile_dir.mkdir()
    image_url = join(base, DATA_DIRS[mouse], experiment_id, "data")
    naming, first, mosaic = place_tiles(image_url, prefix, frames, fovs, polygons, order, tile_dir)

    # the transcripts are checked against the mosaic before the bulk of the frames is read
    log("Reading the transcripts")
    spots = read_transcripts(
      fetch(join(base, "processed_data", "decoded_spots", mouse, f"spots_{experiment_id}.csv"), work), mosaic, polygons
    )

    log("Reading the other DAPI frames")
    tiles = read_other_tiles(image_url, prefix, naming, frames, order, tile_dir, first, mosaic)

    not_genes = ~spots["feature_name"].isin(counts.var_names)
    log(
      f"{int(not_genes.sum())} transcripts of {spots.loc[not_genes, 'feature_name'].nunique()} features that are not "
      "genes of the table, such as blanks"
    )

    # the image is global, the polygons and transcripts are in micrometers
    sdata = SpatialData(
      images={"image": Image2DModel.parse(
        stitched_image(tiles, mosaic),
        dims=("c", "y", "x"),
        c_coords=["DAPI"],
        scale_factors=[2, 2, 2, 2],
        transformations={"global": Identity()},
      )},
      shapes={"cell_boundaries": ShapesModel.parse(
        gpd.GeoDataFrame(geometry=polygons), transformations={"global": transformation(mosaic)}
      )},
      points={"transcripts": make_transcripts(spots, mosaic)},
      tables={TABLE: make_table(counts, annotations, polygons, genes, mosaic, par)},
    )
    spatialdata_utils.set_dataset_attrs(sdata, with_loader_sources(par), micrometers_per_unit=MICROMETERS_PER_PIXEL)
    spatialdata_utils.check_store(sdata, "The store is inconsistent:")
    print(sdata, flush=True)
    log(f"Writing to '{par['output']}'")
    spatialdata_utils.write(sdata, output)

  log("Done")


if __name__ == "__main__":
  main(par, meta)
