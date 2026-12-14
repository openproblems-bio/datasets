import functools
import math
import re
import socket
import subprocess
import sys
import threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import shapely
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/allen_brain_cell_atlas_merfish/allen_brain_cell_atlas_merfish",
  "config": "target/executable/loaders/spatial/allen_brain_cell_atlas_merfish/.config.vsh.yaml",
  "resources_dir": "src/loaders/spatial/allen_brain_cell_atlas_merfish",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import abc_merfish
import dataset_metadata
import script
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

MOUSE = "mouse1_coronal"
EXPERIMENT = "220422_wb3_co1_1B_6z18R_merfish5"
ABCA = "Zhuang-ABCA-2"
VERSION = "20231215"
PREFIX = "Epi-750s3-635s3-473s3-408s3"
MPP = abc_merfish.MICROMETERS_PER_PIXEL

LEVELS = ["cell_type_class", "cell_type_supertype", "cell_type_cluster"]
PAR = {
  "dataset_id": "allen_brain_cell_atlas/merfish/test",
  "dataset_name": "ABC MERFISH test",
  "dataset_url": "https://example.org",
  "dataset_reference": ["10.1000/foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_applicable",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": "A made-up panel",
  "dataset_cell_filtering": "not_reported",
  "annotation_columns": LEVELS,
  "annotation_columns_source": ["author"] * 3,
  "annotation_columns_method": ["algorithmic"] * 3,
  "annotation_columns_source_description": ["Made up for this test; with a semicolon."] * 3,
  "counts_source": "author",
  "counts_source_description": "Made up for this test.",
  "cell_type_source": "author",
  "cell_type_method": "algorithmic",
  "cell_type_source_description": "Made up for this test.",
  "image_source": "author",
  "image_source_description": "Made up for this test.",
  "transcripts_source": "author",
  "transcripts_source_description": "Made up for this test.",
  "cell_segmentation_source": "author",
  "cell_segmentation_method": "algorithmic",
  "cell_segmentation_source_description": "Made up for this test.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "MERFISH",
  "assay_ontology_term_id": "EFO:0008992",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}

# the mirror: 3 x 2 fields of view of 128 pixels overlapping by 16, with DAPI in frames 2, 5 and 8 of 12
SIZE, OVERLAP, N_FRAMES, DAPI_FRAMES = 128, 16, 12, [2, 5, 8]
STEP = (SIZE - OVERLAP) * MPP
X0, Y0 = 1000.0, 2000.0
FOVS = pd.DataFrame(
  [(i + 3 * j, X0 + i * STEP, Y0 + j * STEP) for j in range(2) for i in range(3)], columns=["fov", "fov_x", "fov_y"]
).set_index("fov")
GENES = [f"Gene{i}" for i in range(59)] + ["Unlisted"]
CELL_RADIUS, NUCLEUS_RADIUS, MARK = 10, 6, 60000
UNANNOTATED, MARKED, NO_POLYGON = 0, 5, "no_polygon"
CLASSES = ["01 IT-ET Glut", "30 Astro-Epen", "33 Vascular"]

N_CASES = 0


def case(fn):
  """Run a unit test."""
  global N_CASES
  print(f">> {fn.__doc__}", flush=True)
  fn()
  N_CASES += 1


class RangeHandler(SimpleHTTPRequestHandler):
  """A file server that answers range requests, as the Brain Image Library does, unless `ranges` is off; it can leave
  out the Content-Length, cut the next response after `drop_after` bytes, and records the ranges asked for."""

  ranges = True
  omit_length = False
  drop_after = None
  asked = []

  def log_message(self, *args):
    pass

  def send_head(self):
    RangeHandler.asked.append(self.headers.get("Range"))
    match = re.match(r"bytes=(\d+)-(\d*)", self.headers.get("Range") or "")
    path = Path(self.translate_path(self.path))
    if path.is_file() and self.omit_length:
      self.send_response(200)
      self.end_headers()
      return open(path, "rb")
    if not (self.ranges and match and path.is_file()):
      return super().send_head()
    total = path.stat().st_size
    start, end = int(match.group(1)), int(match.group(2) or total - 1)
    if start >= total:
      self.send_response(416)
      self.send_header("Content-Range", f"bytes */{total}")
      self.send_header("Content-Length", "0")
      self.end_headers()
      return None
    f = open(path, "rb")
    f.seek(start)
    self.send_response(206)
    self.send_header("Content-Range", f"bytes {start}-{end}/{total}")
    self.send_header("Content-Length", str(end - start + 1))
    self.end_headers()
    return f

  def copyfile(self, source, outputfile):
    if RangeHandler.drop_after is None:
      return super().copyfile(source, outputfile)
    outputfile.write(source.read(RangeHandler.drop_after))
    RangeHandler.drop_after = None


class QuietServer(ThreadingHTTPServer):
  def handle_error(self, request, client_address):
    pass


def serve(directory):
  """A file server for `directory` in a thread, and its base URL."""
  server = QuietServer(("127.0.0.1", 0), functools.partial(RangeHandler, directory=str(directory)))
  threading.Thread(target=server.serve_forever, daemon=True).start()
  return server, f"http://127.0.0.1:{server.server_address[1]}"


# ── unit tests ──────────────────────────────────────────────────────────────────────────────────────────────────────


def compute_weight(location, dimensions, percent_scaling):
  """The weight of the Fiji stitching plugin as in the upstream loader, one pixel at a time."""
  min_distance = 1
  for dim in range(len(location)):
    value = max(1, min(location[dim] + 1, (dimensions[dim] - 1) - location[dim] + 1))
    img_area_blend = round(percent_scaling * 0.5 * dimensions[dim])
    value = value / img_area_blend if value < img_area_blend else 1
    min_distance *= value
  if min_distance == 1:
    return 1
  if min_distance <= 0:
    return 0.0000001
  return (math.cos((1 - min_distance) * math.pi) + 1) / 2


@case
def test_blend_weights():
  """The blending weights are those of the upstream loader"""
  size = 64
  weights = abc_merfish.blend_weights(size)
  expected = np.array([
    [max(0.00001, compute_weight([i, j], [size, size], 0.3)) for j in range(size)] for i in range(size)
  ])
  assert np.allclose(weights, expected, atol=1e-6)
  assert weights[size // 2, size // 2] == 1 and weights[0, 0] < 0.01


@case
def test_frame_placement():
  """A frame pixel lands at the global position of the micrometers the upstream loader gives it"""
  mosaic = abc_merfish.make_mosaic(FOVS, SIZE)
  assert mosaic["shape"] == (round(STEP / MPP) + SIZE, 2 * round(STEP / MPP) + SIZE)
  frame = np.zeros((SIZE, SIZE), dtype=np.uint16)
  for fov, r, c in [(0, 0, 0), (4, 17, 90), (2, 127, 3)]:
    frame[:] = 0
    frame[r, c] = 1
    tile = abc_merfish.frame_to_tile(frame)
    y, x = np.argwhere(tile == 1)[0] + mosaic["offsets"].loc[fov, ["oy", "ox"]].to_numpy()
    # upstream: row r is at fov_x - r µm/px, column c at fov_y + c µm/px
    um = [[FOVS.loc[fov, "fov_x"] - (r + 0.5) * MPP, FOVS.loc[fov, "fov_y"] + (c + 0.5) * MPP]]
    gx, gy = abc_merfish.to_global(um, mosaic)[0]
    assert (math.floor(gx), math.floor(gy)) == (x, y), (fov, r, c, gx, gy, x, y)
  affine = abc_merfish.transformation(mosaic).to_affine_matrix(("x", "y"), ("x", "y"))
  um = np.array([[1003.1, 2004.2], [990.0, 2010.0]])
  assert np.allclose(um @ affine[:2, :2].T + affine[:2, 2], abc_merfish.to_global(um, mosaic))
  assert np.allclose(abc_merfish.from_global(abc_merfish.to_global(um, mosaic), mosaic), um)


@case
def test_parse_polygon():
  """Boundaries parse into polygons, missing or degenerate ones into None"""
  polygon = abc_merfish.parse_polygon("1.0, 3.0,3.0,1.0", "1.0,1.0,4.0,4.0")
  assert polygon.area == 6.0
  assert abc_merfish.parse_polygon(float("nan"), float("nan")) is None
  assert abc_merfish.parse_polygon("1.0,2.0", "1.0,2.0") is None


@case
def test_assign():
  """Points go to the polygon they lie in, the first one where polygons overlap, -1 outside every polygon"""
  polygons = [shapely.box(0, 0, 10, 10), shapely.box(5, 0, 15, 10), shapely.box(20, 20, 30, 30)]
  xy = np.array([[2, 2], [7, 5], [12, 5], [25, 25], [17, 17], [50, 50], [6, 6]], dtype=float)
  assert abc_merfish.assign(xy, polygons, chunk=3).tolist() == [0, 0, 1, 2, -1, -1, 0]
  assert abc_merfish.assign(xy, polygons[::-1], chunk=100).tolist() == [2, 1, 1, 0, -1, -1, 1]


@case
def test_parse_inf():
  """The .inf file gives the frame size, the number of frames and the byte order"""
  text = (
    "binning = 1 x 1\ndata type = 16 bit integers (binary, big endian)\n"
    "frame dimensions = 256 x 128\nnumber of frames = 7\n"
  )
  assert abc_merfish.parse_inf(text) == (128, 256, 7, ">")
  assert abc_merfish.parse_inf(text.replace("big", "little"))[3] == "<"


@case
def test_find_sample():
  """The sample of an experiment, with the upstream corrections of the experiment metadata"""
  experiments = pd.DataFrame({
    "experiment_id": ["a", "220627_wb3_sa1_5_5z18R_merfish5", "220514_sa_8_merfish4_adaptor"],
    "animal_id": ["mouse1_coronal", "mouse3_sagittal", "mouse3_sagittal"],
    "sample_id": ["s1", "s2", "s3"],
  })
  assert abc_merfish.find_sample(experiments, "mouse1_coronal", "a") == "s1"
  assert abc_merfish.find_sample(experiments, "mouse3_sagittal", "220627_wb3_sa1_6_5z18R_merfish6") == "s2"
  for mouse, experiment in [("mouse3_sagittal", "220514_sa_8_merfish4_adaptor"), ("mouse2_coronal", "a")]:
    try:
      abc_merfish.find_sample(experiments, mouse, experiment)
      raise AssertionError("expected a failure")
    except ValueError as error:
      assert "is not in the experiment metadata" in str(error)


@case
def test_covered():
  """Positions in the tile of a field of view are covered, others not"""
  fovs = pd.DataFrame({"fov_x": [0.0, 100 * MPP], "fov_y": [0.0, 300 * MPP]}, index=[0, 1])
  mosaic = abc_merfish.make_mosaic(fovs, 64)
  xy = np.array([[10, 10], [120, 320], [120, 10], [-5, 3], [10, 1000]], dtype=float)
  assert abc_merfish.covered(xy, mosaic, step=4).tolist() == [True, True, False, False, False]


@case
def test_feature_ids():
  """Gene symbols map to Ensembl ids, symbols without one stay as they are"""
  genes = pd.DataFrame({"gene_identifier": ["ENSMUSG1", "ENSMUSG2"], "gene_symbol": ["A", "B"]})
  ids, n_unmapped = abc_merfish.feature_ids(np.array(["B", "C", "A"]), genes)
  assert ids.tolist() == ["ENSMUSG2", "C", "ENSMUSG1"] and n_unmapped == 1


@case
def test_correlation_maps():
  """The orientation and shift of a tile against a mask are found"""
  rng = np.random.default_rng(0)
  mask = (rng.random((48, 48)) > 0.6).astype(float)
  tile = mask[8:40, 8:40] * 100 + rng.random((32, 32))
  maps = abc_merfish.correlation_maps(tile, mask)
  assert np.unravel_index(np.argmax(maps), maps.shape) == (0, 8, 8)
  maps = abc_merfish.correlation_maps(tile.T, mask)
  assert np.unravel_index(np.argmax(maps), maps.shape) == (list(abc_merfish.ORIENTATIONS).index("transposed"), 8, 8)


def disk(centre, radius, n=24):
  angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
  return np.column_stack([centre[0] + radius * np.cos(angles), centre[1] + radius * np.sin(angles)])


def mosaic_with_cells(directory, centres, nuclei=True, seed=3):
  """A one-tile mosaic of 128 pixels with disk cells at `centres` (global pixels), its polygons in micrometers and
  its DAPI tile on disk: nuclei under the cells, or noise."""
  fovs = pd.DataFrame({"fov_x": [100.0], "fov_y": [200.0]}, index=pd.Index([0], name="fov"))
  mosaic = abc_merfish.make_mosaic(fovs, 128)
  yy, xx = np.mgrid[:128, :128] + 0.5
  tile = np.full((128, 128), 100, dtype=np.uint16)
  for x, y in centres:
    tile[(xx - x) ** 2 + (yy - y) ** 2 <= NUCLEUS_RADIUS**2] = 2000
  if not nuclei:
    tile = np.random.default_rng(seed).integers(0, 2000, size=(128, 128)).astype(np.uint16)
  path = Path(directory) / f"tile_{len(centres)}_{nuclei}.npy"
  np.save(path, tile)
  polygons = gpd.GeoSeries(
    [shapely.Polygon(abc_merfish.from_global(disk(c, CELL_RADIUS), mosaic)) for c in centres],
    index=[str(i) for i in range(len(centres))],
  )
  return {0: path}, mosaic, polygons


def fails_with(fn, message):
  try:
    fn()
  except ValueError as error:
    assert message in str(error), str(error)
    return
  raise AssertionError(f"expected a failure with '{message}'")


@case
def test_check_alignment():
  """The alignment check passes cells under their nuclei, fails on noise and on frames symmetric under a flip"""
  rng = np.random.default_rng(4)
  centres = rng.uniform(15, 113, size=(14, 2))
  abc_merfish.check_alignment(*mosaic_with_cells(temp_dir, centres))
  fails_with(
    lambda: abc_merfish.check_alignment(*mosaic_with_cells(temp_dir, centres, nuclei=False)),
    f"below the minimum of {abc_merfish.ALIGNMENT_MIN_CORRELATION}",
  )
  symmetric = [(30, 30), (90, 90), (64, 64), (25, 70), (70, 25), (40, 100), (100, 40)]
  fails_with(
    lambda: abc_merfish.check_alignment(*mosaic_with_cells(temp_dir, symmetric)),
    f"not {abc_merfish.ALIGNMENT_MARGIN} times",
  )


@case
def test_check_extent():
  """Polygons outside the image fail above the limit"""
  fovs = pd.DataFrame({"fov_x": [0.0], "fov_y": [0.0]}, index=[0])
  mosaic = abc_merfish.make_mosaic(fovs, 128)
  inside = [shapely.Polygon(abc_merfish.from_global(disk((64, 64), 5), mosaic))] * 99
  outside = shapely.Polygon(abc_merfish.from_global(disk((126, 64), 5), mosaic))
  abc_merfish.check_extent(gpd.GeoSeries([*inside, outside]), mosaic)
  polygons = gpd.GeoSeries([*inside[:98], outside, outside])
  fails_with(lambda: abc_merfish.check_extent(polygons, mosaic), "2.0% of the polygons")


@case
def test_check_transcripts():
  """Transcripts shifted against their field of view fail, those of fields of view outside the mosaic do not count"""
  # a 2 x 2 grid of 256-pixel tiles that fills its bounding box, the transcripts spread over each tile
  size = 256
  fovs = pd.DataFrame(
    {"fov_x": [0.0, size * MPP, 0.0, size * MPP], "fov_y": [0.0, 0.0, size * MPP, size * MPP]}, index=[0, 1, 2, 3]
  )
  mosaic = abc_merfish.make_mosaic(fovs, size)
  rng = np.random.default_rng(6)
  fov = np.repeat(fovs.index.to_numpy(), 100)
  spots = rng.uniform(0, size, size=(len(fov), 2)) + mosaic["offsets"].loc[fov, ["ox", "oy"]].to_numpy()
  centres = np.array([(x, y) for x in range(40, 2 * size, 80) for y in range(40, 2 * size, 80)], dtype=float)
  polygons = gpd.GeoSeries([shapely.Polygon(abc_merfish.from_global(disk(c, 20), mosaic)) for c in centres])

  def gate(xy, fov):
    abc_merfish.check_transcripts(xy, fov, abc_merfish.covered(xy, mosaic), polygons, mosaic)

  gate(spots, fov)
  gate(spots + [0.9 * abc_merfish.FOV_TOLERANCE / MPP, 0], fov)
  for offset in [(size / 2, 0), (0, -size / 3), (size / 4, size / 4)]:
    fails_with(lambda: gate(spots + offset, fov), "of the transcripts lie outside the tile of their field of view")

  # spots of a field of view without cells, which is not in the mosaic, are not counted
  away = rng.uniform(5000, 6000, size=(50, 2))
  gate(np.vstack([spots, away]), np.r_[fov, np.full(50, 7)])

  # without a fov column, the transcripts in the bounding box of the cells that lie outside the mosaic fail
  small = 64
  three = abc_merfish.make_mosaic(
    pd.DataFrame({"fov_x": [0.0, small * MPP, 0.0], "fov_y": [0.0, 0.0, small * MPP]}, index=[0, 1, 2]), small
  )
  inner = np.array([(x, y) for x in [10, 30, 50, 75, 95, 115] for y in [10, 30, 50, 75, 95, 115] if x < 64 or y < 64])
  cells = gpd.GeoSeries([shapely.Polygon(abc_merfish.from_global(disk(c, 8), three)) for c in inner])
  xy = np.repeat(inner, 20, axis=0) + rng.uniform(-6, 6, size=(len(inner) * 20, 2))
  abc_merfish.check_transcripts(xy, None, abc_merfish.covered(xy, three), cells, three)
  fails_with(
    lambda: abc_merfish.check_transcripts(xy + [small, 0], None, abc_merfish.covered(xy + [small, 0], three), cells, three),
    "of the transcripts in the bounding box of the cell polygons lie outside the fields of view",
  )

  # field of view numbers that do not match those of the counts take the same path
  tile = (xy[:, 0] >= small).astype(int) + 2 * (xy[:, 1] >= small).astype(int)
  shifted = tile + 1000
  abc_merfish.check_transcripts(xy, shifted, abc_merfish.covered(xy, three), cells, three)
  fails_with(
    lambda: abc_merfish.check_transcripts(xy + [small, 0], shifted, abc_merfish.covered(xy + [small, 0], three), cells, three),
    "of the transcripts in the bounding box of the cell polygons lie outside the fields of view",
  )


@case
def test_read_spots():
  """Spots are read with their field of view, or without when the file has none"""
  path = temp_dir / "spots.csv"
  table = pd.DataFrame({"fov": [3], "global_x": [1.0], "global_y": [2.0], "global_z": [0.0], "target_gene": ["A"]})
  table.to_csv(path, index=False)
  assert abc_merfish.read_spots(path)["fov"].tolist() == [3]
  table.drop(columns="fov").to_csv(path, index=False)
  assert "fov" not in abc_merfish.read_spots(path).columns


@case
def test_alignment_gate():
  """The alignment gate takes a floor, a relative margin over the other orientations and the tolerance"""
  assert abc_merfish.alignment_problem(0.15, 0.12, shifted=False) is None
  assert "below the minimum of 0.1" in abc_merfish.alignment_problem(0.08, 0.02, shifted=False)
  assert f"not {abc_merfish.ALIGNMENT_MARGIN} times" in abc_merfish.alignment_problem(0.15, 0.13, shifted=False)
  assert "shifted by more than 2.0 µm" in abc_merfish.alignment_problem(0.5, 0.1, shifted=True)


@case
def test_covered_is_exact():
  """Positions just past the edge of a tile are not covered, also within the same block of the grid"""
  fovs = pd.DataFrame({"fov_x": [0.0, 70 * MPP], "fov_y": [0.0, 0.0]}, index=[0, 1])
  mosaic = abc_merfish.make_mosaic(fovs, 64)
  xy = np.array([[63.9, 10], [66, 5], [72, 5], [133.9, 5], [134.5, 5], [10, 63.9], [10, 64.5]], dtype=float)
  assert abc_merfish.covered(xy, mosaic, step=16).tolist() == [True, False, True, True, False, True, False]


@case
def test_categorical_obs():
  """Text columns of obs become categorical, with missing values kept missing"""
  obs = pd.DataFrame({"slice": ["a", None, 3], "volume": [1.0, np.nan, 2.0]}, index=["1", "2", "3"])
  result = abc_merfish.categorical_obs(obs)
  assert isinstance(result["slice"].dtype, pd.CategoricalDtype)
  assert result["slice"].isna().tolist() == [False, True, False]
  assert sorted(result["slice"].cat.categories) == ["3", "a"]
  assert result["volume"].dtype == float


# the columns of `cell_metadata_with_cluster_annotation.csv` of the atlas release 20231215, in order
VIEW_COLUMNS = [
  "cell_label", "brain_section_label", "feature_matrix_label", "donor_label", "donor_genotype", "donor_sex",
  "cluster_alias", "x", "y", "z", "subclass_confidence_score", "cluster_confidence_score", "high_quality_transfer",
  "neurotransmitter", "class", "subclass", "supertype", "cluster", "neurotransmitter_color", "class_color",
  "subclass_color", "supertype_color", "cluster_color",
]


def abc_view(cells, classes, abca, sex="M"):
  """The cell metadata of the atlas for `cells` of the classes `classes`, with every column of the release."""
  n = len(cells)
  view = pd.DataFrame({
    "cell_label": cells,
    "brain_section_label": [f"{abca}.{1 + i % 2:03d}" for i in range(n)],
    "feature_matrix_label": abca,
    "donor_label": abca,
    "donor_genotype": "wt/wt",
    "donor_sex": sex,
    "cluster_alias": range(n),
    "x": 0.5, "y": 0.5, "z": 6.4,
    "subclass_confidence_score": np.linspace(0.5, 1, n),
    "cluster_confidence_score": np.linspace(0.2, 0.9, n),
    "high_quality_transfer": [i % 4 != 1 for i in range(n)],
    "neurotransmitter": "Glut",
    "class": classes,
    "subclass": [f"{c} subclass" for c in classes],
    "supertype": [f"{c} supertype" for c in classes],
    "cluster": [f"{c} cluster" for c in classes],
  })
  for level in ["neurotransmitter", "class", "subclass", "supertype", "cluster"]:
    view[f"{level}_color"] = "#666666"
  return view[VIEW_COLUMNS]


@case
def test_check_counts():
  """Counts must be non-negative whole numbers: log-transformed values and negative values fail"""
  abc_merfish.check_counts(sp.csr_matrix(np.array([[0, 3.0], [1, 0]])))
  abc_merfish.check_counts(np.array([[0, 3], [1, 0]], dtype=np.int64))
  fails_with(lambda: abc_merfish.check_counts(sp.csr_matrix(np.log2(np.array([[1, 4.0], [3, 1]]) + 1))), "not whole numbers")
  fails_with(lambda: abc_merfish.check_counts(np.array([[np.nan, 1.0]])), "not whole numbers")
  fails_with(lambda: abc_merfish.check_counts(np.array([[-1.0, 1.0]])), "negative values")


@case
def test_account():
  """Every column of the tables the loader reads is kept or dropped; an unknown one fails, naming it"""
  abc_merfish.account("cell_metadata", VIEW_COLUMNS)
  abc_merfish.account("genes", ["gene_identifier", "gene_symbol", "name", "mapped_ncbi_identifier"])
  others = [f"boundary{axis}_z{z}" for z in range(7) for axis in "XY"]
  abc_merfish.account("boundaries", ["cell_id", *others], abc_merfish.boundary_dropped(others))
  fails_with(lambda: abc_merfish.account("cell_metadata", [*VIEW_COLUMNS, "parcellation_index"]),
             "cell_metadata['parcellation_index'] of the source is neither kept nor dropped")
  fails_with(lambda: abc_merfish.account("spots", ["global_x", "target_gene", "x"]), "spots['x'] of the source")
  counts = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame({"fov": [1, 2], "center_x": [0.0, 1.0]}, index=["a", "b"]))
  fails_with(lambda: abc_merfish.account_counts(counts), "counts_obs['center_x'] of the source")
  counts.obs = counts.obs.drop(columns="center_x")
  counts.layers["log2"] = counts.X
  fails_with(lambda: abc_merfish.account_counts(counts), "counts_layers['log2'] of the source")


@case
def test_read_annotations():
  """The levels, the section and the confidence of the cell types are read; a flag other than True or False fails"""
  path = temp_dir / "view.csv"
  view = abc_view(["1", "2"], ["01 IT-ET Glut", "33 Vascular"], ABCA)
  view.to_csv(path, index=False)
  result = abc_merfish.read_annotations(path, pd.Index(["2", "3"]))
  assert result.loc["2", "cell_type_class"] == "33 Vascular" and result.loc["2", "cell_type"] == "33 Vascular subclass"
  assert result.loc["3"].isna().all()
  assert result["high_quality_transfer"].dtype == "boolean" and bool(result.loc["2", "high_quality_transfer"]) is False
  assert result.loc["2", "subclass_confidence_score"] == 1.0
  assert result.loc["2", "donor_id"] == ABCA
  view.assign(high_quality_transfer="maybe").to_csv(path, index=False)
  fails_with(lambda: abc_merfish.read_annotations(path, pd.Index(["2"])), "values other than True and False")

  # the sex as the labels and terms of CELLxGENE, in the spellings of the atlas and others; missing without a row
  abc_view(["1", "2", "3", "4"], ["a"] * 4, ABCA, sex=["F", " male ", "M", "Female"]).to_csv(path, index=False)
  result = abc_merfish.read_annotations(path, pd.Index(["1", "2", "3", "4", "5"]))
  assert result["sex"].astype(object).tolist()[:4] == ["female", "male", "male", "female"]
  assert result["sex_ontology_term_id"].astype(object).tolist()[:4] == [
    "PATO:0000383", "PATO:0000384", "PATO:0000384", "PATO:0000383",
  ]
  assert result.loc["5", ["sex", "sex_ontology_term_id", "donor_id"]].isna().all()
  abc_view(["1", "2"], ["a"] * 2, ABCA, sex=["F", "U"]).to_csv(path, index=False)
  fails_with(lambda: abc_merfish.read_annotations(path, pd.Index(["1", "2"])), "has the value 'U', which is neither")


@case
def test_argument_problems():
  """Missing sources, sources of items the datasets never have, another source of the assignment and missing levels
  are all reported, and a disease without its term or a term without its disease"""
  par = {key: None for key in script.par} | {key: value for key, value in PAR.items()}
  assert abc_merfish.argument_problems(par) == []
  bad = par | {
    "image_source": None, "he_image_source": "author", "spatial_domain_method": "manual",
    "transcript_assignment_source": "author", "annotation_columns": LEVELS[:2],
    "annotation_columns_source": ["author"] * 2, "annotation_columns_method": ["manual"] * 2,
    "annotation_columns_source_description": ["Made up."] * 2,
  }
  problems = "\n".join(abc_merfish.argument_problems(bad))
  for message in [
    "--image_source is required: every dataset of this loader has the morphology image",
    "--he_image_source is set, but a dataset of this loader has no H&E image",
    "--spatial_domain_method is set",
    "--transcript_assignment_source is 'author', but the loader makes the assignment",
    "--annotation_columns is ['cell_type_class', 'cell_type_supertype'], expected",
  ]:
    assert message in problems, problems
  assert "transcript_assignment_method" not in problems, problems
  for key, value in [("disease", "normal"), ("disease_ontology_term_id", "PATO:0000461")]:
    problems = "\n".join(abc_merfish.argument_problems(par | {key: value}))
    assert "disease and disease_ontology_term_id are only given together" in problems, problems


@case
def test_downloads():
  """Downloads resume after a cut, finish a complete partial file, restart when ranges are ignored, and fail clearly"""
  root = temp_dir / "served"
  root.mkdir()
  blob = np.random.default_rng(5).integers(0, 256, size=3 * 2**20, dtype=np.uint8).tobytes()
  (root / "blob.bin").write_bytes(blob)
  server, url = serve(root)
  abc_merfish.BACKOFF = 0
  try:
    for name, part, setup, ranges in [
      ("resume", blob[: 2**20], {}, ["bytes=1048576-"]),
      ("cut", b"", {"drop_after": 2**20}, [None, "bytes=1048576-"]),
      ("complete", blob, {}, [f"bytes={len(blob)}-"]),
      ("no ranges", blob[:1000], {"ranges": False}, ["bytes=1000-"]),
    ]:
      work = temp_dir / f"download_{name.replace(' ', '_')}"
      work.mkdir()
      if part:
        (work / "blob.bin.part").write_bytes(part)
      RangeHandler.asked = []
      for key, value in setup.items():
        setattr(RangeHandler, key, value)
      path = abc_merfish.fetch(f"{url}/blob.bin", work)
      RangeHandler.ranges, RangeHandler.drop_after = True, None
      assert path.read_bytes() == blob, name
      assert RangeHandler.asked == ranges, (name, RangeHandler.asked)

    work = temp_dir / "download_too_long"
    work.mkdir()
    (work / "blob.bin.part").write_bytes(blob + b"extra")
    fails_with(lambda: abc_merfish.fetch(f"{url}/blob.bin", work), f"'blob.bin' has {len(blob)} bytes on the server")

    RangeHandler.omit_length = True
    fails_with(
      lambda: abc_merfish.fetch(f"{url}/blob.bin", temp_dir / "download_too_long"), "'blob.bin' has no Content-Length"
    )
    RangeHandler.omit_length = False

    assert abc_merfish.exists(f"{url}/blob.bin") and not abc_merfish.exists(f"{url}/missing.bin")
  finally:
    server.shutdown()
  with socket.socket() as sock:
    sock.bind(("127.0.0.1", 0))
    port = sock.getsockname()[1]
  fails_with(lambda: abc_merfish.exists(f"http://127.0.0.1:{port}/blob.bin"), f"'http://127.0.0.1:{port}/blob.bin' failed")
  abc_merfish.BACKOFF = 5


# ── the synthetic mirror ────────────────────────────────────────────────────────────────────────────────────────────


def make_cells(mosaic):
  """Cells on a jittered grid inside the mosaic, as centres in global pixels."""
  rng = np.random.default_rng(1)
  height, width = mosaic["shape"]
  steps_x, steps_y = np.arange(16, width - 12, 26), np.arange(16, height - 12, 26)
  xx, yy = np.meshgrid(steps_x, steps_y)
  centres = np.column_stack([xx.ravel(), yy.ravel()]).astype(float) + rng.uniform(-2, 2, size=(xx.size, 2))
  ids = [str(182941331246012878296807398333956011710 + 7919 * i) for i in range(len(centres))]
  return pd.DataFrame(centres, columns=["x", "y"], index=ids)


def truth_image(mosaic, cells):
  """The DAPI image in global: nuclei under the cells, a bright mark under one cell."""
  height, width = mosaic["shape"]
  yy, xx = np.mgrid[:height, :width] + 0.5
  image = np.full((height, width), 100, dtype=np.uint16)
  for x, y in cells[["x", "y"]].to_numpy():
    image[(xx - x) ** 2 + (yy - y) ** 2 <= NUCLEUS_RADIUS**2] = 2000
  x, y = cells.iloc[MARKED][["x", "y"]].astype(int)
  image[y - 1:y + 2, x - 1:x + 2] = MARK
  return image


def write_dax(path, frames):
  path.with_suffix(".inf").write_text(
    "binning = 1 x 1\ndata type = 16 bit integers (binary, little endian)\n"
    f"frame dimensions = {SIZE} x {SIZE}\nnumber of frames = {len(frames)}\n"
  )
  np.asarray(frames, dtype="<u2").tofile(path)


def build_mirror(root, orientation=lambda frame: frame, abca=ABCA):
  """A mirror of the Brain Image Library and ABC layouts in `root`; returns the expected output."""
  rng = np.random.default_rng(2)
  base, abc = root / "bil", root / "abc"
  mosaic = abc_merfish.make_mosaic(FOVS, SIZE)
  cells = make_cells(mosaic)
  image = truth_image(mosaic, cells)

  # experiment metadata and data organization
  (base / "additional_files" / "dataorganization" / MOUSE).mkdir(parents=True)
  pd.DataFrame({
    "experiment_id": [EXPERIMENT, "220301_wb3_co_11_merfish4"],
    "animal_id": [MOUSE, MOUSE],
    "sample_id": ["sample1", "sample0"],
    "codebook": ["codebook_32bit_v2.csv"] * 2,
  }).to_csv(base / "additional_files" / "experiment_metadata.csv", index=False)
  pd.DataFrame({
    "channelName": ["bit1", "bit2", "polyT", "DAPI"],
    "readoutName": ["RS1", "RS2", "polyT", "DAPI"],
    "imageType": ["Epi-750s1-635s1", "Epi-750s1-635s1", PREFIX, PREFIX],
    "imageRegExp": [r"(?P<imageType>[\w|-]+)_(?P<fov>[0-9]+)_(?P<imagingRound>[0-9]+)"] * 4,
    "imagingRound": [1, 1, 0, 0],
    "color": [750, 635, 473, 408],
    "frame": ["[0]", "[1]", "[1, 4, 7]", "[" + ", ".join(map(str, DAPI_FRAMES)) + "]"],
    "zPos": ["[0]", "[0]", "[0, 1.5, 3]", "[0, 1.5, 3]"],
  }).to_csv(base / "additional_files" / "dataorganization" / MOUSE / f"dataorganization_{EXPERIMENT}.csv", index=False)

  # one dax file per field of view, DAPI in three z-planes whose maximum is the image
  data = base / abc_merfish.DATA_DIRS[MOUSE] / EXPERIMENT / "data"
  data.mkdir(parents=True)
  for fov, (ox, oy) in mosaic["offsets"][["ox", "oy"]].iterrows():
    tile = image[oy:oy + SIZE, ox:ox + SIZE]
    frame = orientation(tile.T[::-1])
    frames = rng.integers(0, 3000, size=(N_FRAMES, SIZE, SIZE))
    for k, z in enumerate(DAPI_FRAMES):
      frames[z] = frame // (k + 1)
    write_dax(data / f"{PREFIX}_{fov:03d}_0.dax", frames)

  # the cells of the sample (one without a polygon) and of another sample, with their counts
  polygons = {cell: abc_merfish.from_global(disk((x, y), CELL_RADIUS), mosaic) for cell, (x, y) in cells.iterrows()}
  centre_fov = [
    int(((mosaic["offsets"]["ox"] <= x) & (mosaic["offsets"]["oy"] <= y)).to_numpy().nonzero()[0][-1])
    for x, y in cells[["x", "y"]].to_numpy()
  ]
  obs = pd.DataFrame({
    "sample_id": "sample1",
    "fov": centre_fov,
    "fov_x": FOVS.loc[centre_fov, "fov_x"].to_numpy(),
    "fov_y": FOVS.loc[centre_fov, "fov_y"].to_numpy(),
    "volume": rng.uniform(500, 1500, size=len(cells)),
  }, index=cells.index)
  others = pd.DataFrame(
    {"sample_id": "sample0", "fov": 0, "fov_x": -5000.0, "fov_y": -5000.0, "volume": 1000.0},
    index=["other1", "other2", NO_POLYGON],
  )
  others.loc[NO_POLYGON, ["sample_id", "fov", "fov_x", "fov_y"]] = ["sample1", 0, *FOVS.loc[0, ["fov_x", "fov_y"]]]
  obs = pd.concat([obs, others]).astype({"fov": int})
  counts = rng.poisson(rng.uniform(0.2, 20, size=len(GENES)), size=(len(obs), len(GENES))).astype(np.float32)
  (base / "processed_data" / "counts_updated").mkdir(parents=True)
  ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=GENES)).write_h5ad(
    base / "processed_data" / "counts_updated" / f"raw_counts_{MOUSE}.h5ad"
  )

  # boundaries in seven z-planes, missing for one cell of the sample
  rows = {}
  for cell, xy in [*polygons.items(), ("other1", disk((-4000, -4000), 5))]:
    rows[cell] = {
      **{f"boundaryX_z{z}": ", ".join(f"{v:.6f}" for v in xy[:, 0]) for z in range(7)},
      **{f"boundaryY_z{z}": ", ".join(f"{v:.6f}" for v in xy[:, 1]) for z in range(7)},
    }
  rows[NO_POLYGON] = {key: np.nan for key in rows["other1"]}
  (base / "processed_data" / "cell_boundaries_updated" / MOUSE).mkdir(parents=True)
  pd.DataFrame.from_dict(rows, orient="index").to_csv(
    base / "processed_data" / "cell_boundaries_updated" / MOUSE / f"{EXPERIMENT}.csv"
  )

  # three transcripts in each cell, some between the cells, some outside the fields of view
  # the field of view of each spot is the one its cell is in, and one of another section for those outside
  spots, expected, spot_fovs = [], [], []
  for (cell, (x, y)), fov in zip(cells.iterrows(), centre_fov):
    for dx, dy in [(0, 0), (4, -3), (-6, 5)]:
      spots.append(abc_merfish.from_global([[x + dx, y + dy]], mosaic)[0])
      expected.append(cell)
      spot_fovs.append(fov)
  for (x, y), fov in list(zip(cells[["x", "y"]].to_numpy(), centre_fov))[:10]:
    spots.append(abc_merfish.from_global([(x + 13, y + 13)], mosaic)[0])
    expected.append(None)
    spot_fovs.append(fov)
  outside = [[-4000.0, -4000.0], [X0 + 500, Y0]]
  spots += outside
  spot_fovs += [99, 99]
  genes = rng.choice([*GENES, "Blank-1"], size=len(spots))
  (base / "processed_data" / "decoded_spots" / MOUSE).mkdir(parents=True)
  pd.DataFrame({
    "fov": spot_fovs,
    "barcode_id": rng.integers(0, 1000, size=len(spots)),
    "global_x": [xy[0] for xy in spots],
    "global_y": [xy[1] for xy in spots],
    "global_z": rng.choice([0.0, 1.5, 3.0], size=len(spots)),
    "target_gene": genes,
  }).to_csv(base / "processed_data" / "decoded_spots" / MOUSE / f"spots_{EXPERIMENT}.csv", index=False)

  # ABC metadata: every cell of the sample but one is annotated, and cells of other animals
  annotated = [cell for i, cell in enumerate(cells.index) if i != UNANNOTATED]
  classes = {cell: CLASSES[i % len(CLASSES)] for i, cell in enumerate(annotated)}
  abc_dir = abc / "metadata" / abca / VERSION
  (abc_dir / "views").mkdir(parents=True)
  view = abc_view([*annotated, "999"], [*classes.values(), "33 Vascular"], abca)
  view.to_csv(abc_dir / "views" / "cell_metadata_with_cluster_annotation.csv", index=False)
  pd.DataFrame({
    "gene_identifier": [f"ENSMUSG{i:011d}" for i in range(len(GENES) - 1)],
    "gene_symbol": GENES[:-1],
    "name": "a gene",
    "mapped_ncbi_identifier": "NCBIGene:1",
  }).to_csv(abc_dir / "gene.csv", index=False)

  return {
    "base": base, "abc": abc, "mosaic": mosaic, "cells": cells, "image": image, "polygons": polygons,
    "classes": classes, "view": view.set_index("cell_label"), "spots": spots, "expected": expected, "n_outside": len(outside), "counts": obs,
  }


def run(mirror, output, base_url=None, par=PAR):
  args = [
    "--mouse", MOUSE, "--experiment_id", EXPERIMENT, "--abca_version", VERSION,
    "--base_url", base_url or str(mirror["base"]), "--abc_url", f"file://{mirror['abc']}", "--output", output,
  ]
  for key, value in par.items():
    if value is None:
      continue
    if key == "annotation_columns_source_description":
      args += [f"--{key}", ";;".join(value)]
      continue
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def files(path):
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


def to_global(element, coords):
  affine = get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
  return np.asarray(coords) @ affine[:2, :2].T + affine[:2, 2]


print(">> Building the synthetic mirror", flush=True)
mirror = build_mirror(temp_dir / "mirror")

print(">> Running the loader on the mirror", flush=True)
output = temp_dir / "out" / "raw.spatialdata.zarr"
out = run(mirror, output)
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr
sdata = sd.read_zarr(output)
N_CASES += 1

print(">> The store has the elements of the spec", flush=True)
assert {name for _, name, _ in sdata.gen_elements()} == {"image", "transcripts", "cell_boundaries", "table"}

print(">> attrs hold the dataset metadata and the provenance", flush=True)
ONTOLOGY = list(dataset_metadata.CONSTANT_COLUMNS)
ANNOTATION_KEYS = [f"annotation_columns_{suffix}" for suffix in ["source", "method", "source_description"]]
assert sdata.attrs == {
  **{key: value for key, value in PAR.items() if key not in [*ONTOLOGY, *ANNOTATION_KEYS]},
  **{
    f"{column}_{suffix}": PAR[f"annotation_columns_{suffix}"][i]
    for i, column in enumerate(LEVELS) for suffix in ["source", "method", "source_description"]
  },
  **{f"dataset_{key}": PAR[key] for key in ONTOLOGY},
  "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
  "transcript_assignment_source": "loader",
  "transcript_assignment_method": "algorithmic",
  "transcript_assignment_source_description": abc_merfish.LOADER_ITEMS["transcript_assignment"],
  "ground_truth_level": "none",
  "micrometers_per_unit": MPP,
}, sdata.attrs

print(">> Every element is in global only; the image is global", flush=True)
assert list(sdata.coordinate_systems) == ["global"], sdata.coordinate_systems
for _, name, element in sdata.gen_spatial_elements():
  assert list(get_transformation(element, get_all=True)) == ["global"], name
affine = get_transformation(sdata.images["image"], "global").to_affine_matrix(("x", "y"), ("x", "y"))
assert affine.tolist() == np.eye(3).tolist()

print(">> The stitched image is the DAPI maximum projection, placed as the upstream loader places it", flush=True)
image = np.asarray(sdata.images["image"]["scale0"]["image"])
assert image.shape == (1, *mirror["mosaic"]["shape"]), image.shape
assert sdata.images["image"]["scale0"]["image"].coords["c"].values.tolist() == ["DAPI"]
assert np.array_equal(image[0], mirror["image"])

print(">> The table: counts of the cells with a polygon, taxonomy levels, ontology constants, gene ids", flush=True)
table = sdata.tables["table"]
cells = mirror["cells"]
assert list(table.obs_names) == list(cells.index)
assert np.issubdtype(table.layers["counts"].dtype, np.integer)
source = ad.read_h5ad(mirror["base"] / "processed_data" / "counts_updated" / f"raw_counts_{MOUSE}.h5ad")
assert np.array_equal(table.layers["counts"].toarray(), source[cells.index].X)
assert table.X is None
assert list(table.var.columns) == ["feature_id", "feature_name"]
assert table.var["feature_name"].tolist() == GENES
assert table.var["feature_id"].tolist() == [f"ENSMUSG{i:011d}" for i in range(len(GENES) - 1)] + ["Unlisted"]
assert list(table.var_names) == table.var["feature_id"].tolist()
for column in ["cell_type", "cell_type_class", "cell_type_supertype", "cell_type_cluster"]:
  assert isinstance(table.obs[column].dtype, pd.CategoricalDtype), column
  assert table.obs[column].isna().tolist() == [i == UNANNOTATED for i in range(len(cells))], column
expected_class = pd.Series(mirror["classes"]).reindex(cells.index)
assert table.obs["cell_type_class"].astype(object).where(table.obs["cell_type_class"].notna(), None).tolist() == [
  None if pd.isna(v) else v for v in expected_class
]
assert table.obs["cell_type"].dropna().astype(str).str.endswith(" subclass").all()
view = mirror["view"].reindex(cells.index)
for column in ["subclass_confidence_score", "cluster_confidence_score"]:
  assert np.allclose(table.obs[column].to_numpy(dtype=float), view[column].to_numpy(dtype=float), equal_nan=True), column
assert table.obs["high_quality_transfer"].astype(object).where(table.obs["high_quality_transfer"].notna(), None).tolist() == [
  None if pd.isna(v) else bool(v) for v in view["high_quality_transfer"]
]
annotated = table.obs["cell_type"].notna()
assert set(table.obs.loc[annotated, "donor_id"]) == {ABCA} and table.obs.loc[~annotated, "donor_id"].isna().all()
assert set(table.obs.loc[annotated, "sex"]) == {"male"}
assert set(table.obs.loc[annotated, "sex_ontology_term_id"]) == {"PATO:0000384"}
assert table.obs["brain_section_label"].astype(object).where(table.obs["brain_section_label"].notna(), None).tolist() == [
  None if pd.isna(v) else v for v in view["brain_section_label"]
]
assert set(table.obs.columns) == {
  "sample_id", "fov", "fov_x", "fov_y", "volume", "cell_type", *LEVELS, "brain_section_label",
  "subclass_confidence_score", "cluster_confidence_score", "high_quality_transfer", *ONTOLOGY, "region", "cell_id",
  "donor_id", "sex", "sex_ontology_term_id",
}, table.obs.columns
assert "cell_type_ontology_term_id" not in table.obs
for key in ["organism", "assay", "tissue"]:
  for column in [key, f"{key}_ontology_term_id"]:
    assert set(table.obs[column]) == {PAR[column]}, column
attrs = table.uns["spatialdata_attrs"]
assert (attrs["region"], attrs["instance_key"]) == ("cell_boundaries", "cell_id")
assert table.obs["cell_id"].tolist() == list(table.obs_names)

print(">> The polygons are the author polygons of the table's cells, in micrometers", flush=True)
boundaries = sdata.shapes["cell_boundaries"]
assert list(boundaries.index) == list(table.obs_names)
for cell in cells.index[:5]:
  assert np.allclose(shapely.get_coordinates(boundaries.geometry.loc[cell])[:-1], mirror["polygons"][cell], atol=1e-5)

print(">> Centroids and the mark lie in their cells in global, and everything in the image", flush=True)
height, width = mirror["mosaic"]["shape"]
for (x, y), cell in zip(table.obsm["spatial"], table.obs_names):
  polygon = shapely.Polygon(to_global(boundaries, shapely.get_coordinates(boundaries.geometry.loc[cell])))
  assert polygon.contains(shapely.Point(x, y)), cell
  assert np.allclose((x, y), cells.loc[cell, ["x", "y"]], atol=0.01)
marked = cells.index[MARKED]
mark_y, mark_x = np.argwhere(image[0] == MARK).mean(axis=0) + 0.5
polygon = shapely.Polygon(to_global(boundaries, shapely.get_coordinates(boundaries.geometry.loc[marked])))
assert polygon.contains(shapely.Point(mark_x, mark_y))
bounds = to_global(boundaries, shapely.get_coordinates(boundaries.geometry))
assert (bounds >= 0).all() and (bounds[:, 0] <= width).all() and (bounds[:, 1] <= height).all()

print(">> Transcripts: in the fields of view only, assigned to the cell they lie in, missing outside cells", flush=True)
transcripts = sdata.points["transcripts"]
assert str(transcripts["cell_id"].dtype) == "string"
assert list(transcripts.columns) == ["x", "y", "z", "feature_name", "cell_id"]
df = transcripts.compute()
n_kept = len(mirror["spots"]) - mirror["n_outside"]
assert len(df) == n_kept, (len(df), n_kept)
assert np.allclose(df[["x", "y"]].to_numpy(), np.asarray(mirror["spots"][:n_kept]))
assert df["cell_id"].astype(object).where(df["cell_id"].notna(), None).tolist() == mirror["expected"]
coords = to_global(transcripts, df[["x", "y"]].to_numpy())
assert (coords >= 0).all() and (coords[:, 0] <= width).all() and (coords[:, 1] <= height).all()
assert df["feature_name"].dtype == "category" and "Blank-1" in set(df["feature_name"])

print(">> No annotation is ground truth when the methods are algorithmic; cells are the observations", flush=True)
inventory = spatialdata_utils.inventory(sdata)
assert spatial_ground_truth.check(inventory) == []
flags = spatial_ground_truth.flags(inventory)
assert flags["ground_truth_level"] == "none" and flags["ground_truth"] == [], flags
for flag in [
  "has_cell_types", "has_cell_segmentation", "has_transcripts", "has_transcript_assignment", "has_morphology_image",
]:
  assert flags[flag], flag
assert not flags["has_cell_type_ontology"] and not flags["has_nucleus_segmentation"]
assert flags["observation_unit"] == "cell"

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})
N_CASES += 1

print(">> Loading twice gives identical stores", flush=True)
again = temp_dir / "out" / "again.spatialdata.zarr"
out = run(mirror, again)
assert out.returncode == 0, out.stdout + out.stderr
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
assert [file for file in files_out if files_out[file] != files_again[file]] == []
N_CASES += 1

print(">> A disease is stored as constant columns of obs only when given, and not in the attrs", flush=True)
DISEASE = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
assert not set(DISEASE) & set(table.obs.columns), table.obs.columns
with_disease = temp_dir / "out" / "disease.spatialdata.zarr"
out = run(mirror, with_disease, par=PAR | DISEASE)
assert out.returncode == 0, out.stdout + out.stderr
disease_sdata = sd.read_zarr(with_disease)
disease_obs = disease_sdata.tables["table"].obs
assert [column for column in disease_obs.columns if column not in table.obs.columns] == list(DISEASE)
for key, value in DISEASE.items():
  assert disease_obs[key].dtype == "category" and set(disease_obs[key]) == {value}, (key, set(disease_obs[key]))
assert disease_sdata.attrs == sdata.attrs, disease_sdata.attrs
N_CASES += 1

print(">> Loading over HTTP, with and without range requests, gives the same store", flush=True)
server, url = serve(mirror["base"])
for ranges in [True, False]:
  RangeHandler.ranges = ranges
  remote = temp_dir / "out" / f"remote_{ranges}.spatialdata.zarr"
  out = run(mirror, remote, base_url=url)
  assert out.returncode == 0, out.stdout + out.stderr
  assert "Downloaded 'http://127.0.0.1" in out.stdout, out.stdout
  assert files(remote) == files_out, ranges
server.shutdown()
N_CASES += 1

print(">> A truncated dax file fails the run, naming it", flush=True)
dax = mirror["base"] / abc_merfish.DATA_DIRS[MOUSE] / EXPERIMENT / "data" / f"{PREFIX}_004_0.dax"
original = dax.read_bytes()
dax.write_bytes(original[: len(original) - 1000])
out = run(mirror, temp_dir / "out" / "truncated.spatialdata.zarr")
dax.write_bytes(original)
assert out.returncode != 0
message = f"'{PREFIX}_004_0.dax' has {len(original) - 1000} bytes, expected {len(original)}"
assert message in out.stderr, out.stdout + out.stderr
N_CASES += 1

print(">> Invalid arguments fail the run before anything is read", flush=True)
out = run(mirror, temp_dir / "out" / "arguments.spatialdata.zarr", base_url="file:///nonexistent",
          par=PAR | {"he_image_source": "author", "he_image_source_description": "Made up."})
assert out.returncode != 0
assert "The arguments are invalid" in out.stderr and "no H&E image" in out.stderr, out.stdout + out.stderr
assert "Reading the experiment metadata" not in out.stdout, out.stdout
N_CASES += 1

print(">> Frames in another orientation fail the run, naming the orientation that fits", flush=True)
transposed = build_mirror(temp_dir / "transposed", orientation=lambda frame: frame.T)
out = run(transposed, temp_dir / "out" / "transposed.spatialdata.zarr")
assert out.returncode != 0
message = "they match best transposed and rotated by 180 degrees"
assert message in out.stderr, out.stdout + out.stderr
N_CASES += 1

print(">> Cells without any annotation in the ABC dataset fail the run", flush=True)
wrong = build_mirror(temp_dir / "wrong", abca="Zhuang-ABCA-1")
(wrong["abc"] / "metadata" / ABCA / VERSION / "views").mkdir(parents=True)
abc_view(["1"], ["a"], ABCA).to_csv(
  wrong["abc"] / "metadata" / ABCA / VERSION / "views" / "cell_metadata_with_cluster_annotation.csv", index=False
)
out = run(wrong, temp_dir / "out" / "wrong.spatialdata.zarr")
assert out.returncode != 0
message = f"has an annotation in {ABCA}, the mouse may be mapped to the wrong ABC dataset"
assert message in out.stderr, out.stdout + out.stderr
N_CASES += 1

print(">> The downloads are removed, also after a failure", flush=True)
leftovers = [path.name for path in (temp_dir / "out").iterdir() if path.name.startswith(".abc_merfish_")]
assert leftovers == [], leftovers

print(f">> All {N_CASES} tests passed", flush=True)
