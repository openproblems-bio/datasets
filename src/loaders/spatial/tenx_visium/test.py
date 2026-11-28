import io
import json
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import scipy.sparse as sp
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/tenx_visium/tenx_visium",
  "config": "target/executable/loaders/spatial/tenx_visium/.config.vsh.yaml",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# the smallest of the Visium datasets in scripts/create_resources/tenx_visium.sh (15.5 MB for both files)
BASE_URL = (
  "https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_Mouse_Olfactory_Bulb/Visium_Mouse_Olfactory_Bulb"
)

PAR = {
  "dataset_id": "tenx_visium_test",
  "dataset_name": "Visium test",
  "dataset_url": "https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard-1",
  "dataset_reference": ["foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "Visium Spatial Gene Expression",
  "assay_ontology_term_id": "EFO:0010961",
  "tissue": "olfactory bulb",
  "tissue_ontology_term_id": "UBERON:0002264",
}

FILTERS = {
  "spot_filter_min_counts": 5000,
  "spot_filter_min_genes": 2000,
  "gene_filter_min_counts": 20,
  "gene_filter_min_spots": 30,
}

# the diameter of a Visium spot and the distance between the centres of neighbouring spots, in micrometers, and the
# neighbours of a spot on the hexagonal grid, by array row and column
SPOT_DIAMETER = 65
SPOT_DISTANCE = 100
NEIGHBOURS = [(0, 2), (1, 1), (1, -1)]

FLAGS = {
  "has_cell_types": False,
  "has_cell_type_ontology": False,
  "has_cell_segmentation": False,
  "has_nucleus_segmentation": False,
  "has_transcripts": False,
  "has_transcript_assignment": False,
  "has_spatial_domains": False,
  "has_he_image": True,
  "has_morphology_image": False,
  "observation_unit": "spot",
  "ground_truth_level": "minimal",
}


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(expression, spatial, output, **extra):
  args = ["--input_expression", expression, "--input_spatial", spatial, "--output", output]
  for key, value in {**PAR, **extra}.items():
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return args


def download(url, path, timeout=60, retry_after=10):
  """Download `url` to `path`, trying once more after `retry_after` seconds when it fails or stalls for `timeout`."""
  request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; generic-client)"})
  for attempt in range(2):
    try:
      with urllib.request.urlopen(request, timeout=timeout) as response, open(path, "wb") as f:
        f.write(response.read())
      return
    except OSError as error:
      if attempt == 1:
        raise
      print(f">> Downloading failed ({error}), retrying in {retry_after} seconds", flush=True)
      time.sleep(retry_after)


def files(path):
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


def read_h5(path):
  """The barcodes, the gene ids and symbols, and the spots x genes counts of a Space Ranger feature-barcode matrix."""
  with h5py.File(path) as f:
    matrix = f["matrix"]
    decode = lambda values: [value.decode() for value in values[:]]
    counts = sp.csc_matrix(
      (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]), shape=matrix["shape"][:]
    ).T.tocsr()
    return decode(matrix["barcodes"]), decode(matrix["features/id"]), decode(matrix["features/name"]), counts


def affine(element):
  return get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))


def to_global(element, coords):
  """`coords` (an n x 2 array of x, y in the units of `element`) in `global`."""
  matrix = affine(element)
  return coords @ matrix[:2, :2].T + matrix[:2, 2]


def from_global(element, coords):
  """`coords` (an n x 2 array of x, y in `global`) in the units of `element`."""
  matrix = np.linalg.inv(affine(element))
  return coords @ matrix[:2, :2].T + matrix[:2, 2]


def spot_centres(spots):
  return np.c_[spots.geometry.x, spots.geometry.y]


def expected_filtering(counts, symbols):
  """The spots and genes the filters keep, applied one after the other as the loader does."""
  n_counts = lambda matrix, axis: np.asarray(matrix.sum(axis=axis)).ravel()
  n_nonzero = lambda matrix, axis: np.asarray((matrix > 0).sum(axis=axis)).ravel()
  spots = n_counts(counts, 1) >= FILTERS["spot_filter_min_counts"]
  spots[spots] = n_nonzero(counts[spots], 1) >= FILTERS["spot_filter_min_genes"]
  genes = n_counts(counts[spots], 0) >= FILTERS["gene_filter_min_counts"]
  genes[genes] = n_nonzero(counts[spots][:, genes], 0) >= FILTERS["gene_filter_min_spots"]
  genes &= ~np.array([symbol.startswith(spatialdata_utils.MITOCHONDRIAL_PREFIXES) for symbol in symbols])
  return spots, genes


print(">> Downloading the test dataset", flush=True)
download_dir = temp_dir / "download"
download_dir.mkdir(parents=True, exist_ok=True)
expression = download_dir / "filtered_feature_bc_matrix.h5"
spatial = download_dir / "spatial.tar.gz"
download(f"{BASE_URL}_filtered_feature_bc_matrix.h5", expression)
download(f"{BASE_URL}_spatial.tar.gz", spatial)
with tarfile.open(spatial) as tf:
  member = next(member for member in tf.getmembers() if Path(member.name).name == "scalefactors_json.json")
  scalefactors = json.load(tf.extractfile(member))
barcodes, gene_ids, symbols, counts = read_h5(expression)
with h5py.File(expression) as f:
  software_version = f.attrs["software_version"]
  software_version = software_version.decode() if isinstance(software_version, bytes) else str(software_version)

print(">> Running the loader on the tarball", flush=True)
output = temp_dir / "output.spatialdata.zarr"
out = run(*loader_args(expression, spatial, output))
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr

sdata = sd.read_zarr(output)
print(sdata, flush=True)

print(">> The store has the elements of the spec", flush=True)
names = {name for _, name, _ in sdata.gen_elements()}
assert names == {"he_image", "spots", "table"}, names

print(">> attrs hold the dataset metadata and the scale, no provenance", flush=True)
assert set(sdata.attrs) == {*spatialdata_utils.DATASET_KEYS, "micrometers_per_unit"}, sdata.attrs
assert all(sdata.attrs[key] == PAR[key] for key in spatialdata_utils.DATASET_KEYS), sdata.attrs
micrometers_per_unit = sdata.attrs["micrometers_per_unit"]
assert 0.1 < micrometers_per_unit < 10, sdata.attrs

print(">> Every element is in global only", flush=True)
assert list(sdata.coordinate_systems) == ["global"], sdata.coordinate_systems
for _, name, element in sdata.gen_spatial_elements():
  assert list(get_transformation(element, get_all=True)) == ["global"], name

print(">> The table has the integer counts of every spot and gene of the feature-barcode matrix", flush=True)
table = sdata.tables["table"]
assert list(table.obs_names) == barcodes
assert list(table.var_names) == gene_ids
assert table.X is None
assert list(table.layers) == ["counts"]
assert np.issubdtype(table.layers["counts"].dtype, np.integer), table.layers["counts"].dtype
assert (table.layers["counts"] != counts).nnz == 0
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var["feature_id"]) == gene_ids
assert table.var["feature_id"].str.match(r"^ENSMUSG\d{11}$").all(), table.var["feature_id"].head()
assert dict(table.uns) == {
  "spaceranger_version": software_version,
  "spatialdata_attrs": {"region": "spots", "region_key": "region", "instance_key": "spot_id"},
}, table.uns

print(">> Gene symbols are kept as they are, also when they are not unique", flush=True)
assert list(table.var["feature_name"]) == symbols
assert table.var["feature_name"].duplicated().any()

print(">> obs has the columns of the reader and the ontology terms", flush=True)
assert list(table.obs.columns) == [
  "in_tissue", "array_row", "array_col", "spot_id", "region",
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
], table.obs.columns
for key in ["organism", "assay", "tissue"]:
  for column in [key, f"{key}_ontology_term_id"]:
    assert set(table.obs[column]) == {PAR[column]}, (column, set(table.obs[column]))

print(">> The table annotates the spots, one to one and in the same order", flush=True)
attrs = table.uns["spatialdata_attrs"]
assert (attrs["region"], attrs["region_key"], attrs["instance_key"]) == ("spots", "region", "spot_id"), attrs
spots = sdata.shapes["spots"]
assert list(spots.index) == list(table.obs["spot_id"])
assert np.allclose(spots["radius"], scalefactors["spot_diameter_fullres"] / 2)

print(">> obsm['spatial'] holds the spot centres in global, inside the tissue image", flush=True)
centres = to_global(spots, spot_centres(spots))
assert table.obsm["spatial"].dtype == np.float64, table.obsm["spatial"].dtype
assert np.array_equal(table.obsm["spatial"], centres)
image = sdata.images["he_image"]
pixels = from_global(image, centres)
array = np.asarray(image.data)
height, width = array.shape[1:]
assert ((pixels >= 0) & (pixels < [width, height])).all(), (pixels.min(axis=0), pixels.max(axis=0))
assert np.isclose(affine(image)[0, 0], 1 / scalefactors["tissue_hires_scalef"])
# the stained tissue under the spots is darker than the background of the slide
gray = array.mean(axis=0)
x, y = np.round(pixels).astype(int).T
assert gray[y, x].mean() < np.median(gray) - 10, (gray[y, x].mean(), np.median(gray))

print(">> Neighbouring spots are 100 µm apart, and spots are 65 µm wide on a slide without CytAssist", flush=True)
grid = {(row, col): i for i, (row, col) in enumerate(zip(table.obs["array_row"], table.obs["array_col"]))}
for d_row, d_col in NEIGHBOURS:
  pairs = np.array([
    (i, grid[(row + d_row, col + d_col)]) for (row, col), i in grid.items() if (row + d_row, col + d_col) in grid
  ])
  distances = np.linalg.norm(centres[pairs[:, 0]] - centres[pairs[:, 1]], axis=1)
  measured = distances.mean() * micrometers_per_unit
  print(f">> {len(pairs)} pairs of neighbours ({d_row}, {d_col}) are {measured:.2f} µm apart", flush=True)
  assert abs(measured - SPOT_DISTANCE) < 1, measured
diameter = 2 * spots["radius"].iloc[0] * micrometers_per_unit
print(f">> Spots are {diameter:.2f} µm wide", flush=True)
assert abs(diameter - SPOT_DIAMETER) < 0.5, diameter

print(">> The ground truth is minimal, with spots as observations", flush=True)
inventory = spatialdata_utils.inventory(sdata)
assert spatial_ground_truth.check(inventory) == []
flags = spatial_ground_truth.flags(inventory)
assert flags == FLAGS, flags

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})

print(">> Loading twice gives identical stores", flush=True)
again = temp_dir / "again.spatialdata.zarr"
out = run(*loader_args(expression, spatial, again))
assert out.returncode == 0, out.stdout + out.stderr
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> The filters remove spots and genes from the table and spots from the spots element", flush=True)
filtered = temp_dir / "filtered.spatialdata.zarr"
out = run(*loader_args(expression, spatial, filtered, **FILTERS, remove_mitochondrial="true"))
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr
sdata_filtered = sd.read_zarr(filtered)
table_filtered = sdata_filtered.tables["table"]
keep_spots, keep_genes = expected_filtering(counts, symbols)
assert 0 < keep_spots.sum() < len(barcodes), keep_spots.sum()
assert 0 < keep_genes.sum() < len(gene_ids), keep_genes.sum()
assert list(table_filtered.obs_names) == list(np.asarray(barcodes)[keep_spots])
assert list(table_filtered.var_names) == list(np.asarray(gene_ids)[keep_genes])
assert not table_filtered.var["feature_name"].str.match(r"^(MT|mt)-").any()
assert (table_filtered.layers["counts"] != counts[keep_spots][:, keep_genes]).nnz == 0
spots_filtered = sdata_filtered.shapes["spots"]
assert list(spots_filtered.index) == list(table_filtered.obs["spot_id"])
assert list(spots_filtered.index) == list(spots.index[keep_spots])
assert np.array_equal(table_filtered.obsm["spatial"], table[keep_spots].obsm["spatial"])
assert spatial_ground_truth.check(spatialdata_utils.inventory(sdata_filtered)) == []

print(">> Filters that remove every spot or every gene fail", flush=True)
for key, removed in [("spot_filter_min_counts", "spot"), ("gene_filter_min_counts", "gene")]:
  out = run(*loader_args(expression, spatial, temp_dir / "none.spatialdata.zarr", **{key: 10**9}))
  assert out.returncode != 0
  assert f"The filters remove every {removed} ({key} = {10**9})" in out.stderr, out.stdout + out.stderr

print(">> An immunofluorescence image is stored as image, also from an extracted spatial directory", flush=True)
extracted = temp_dir / "extracted"
with tarfile.open(spatial) as tf:
  tf.extractall(extracted, filter="data")
spatial_dir = next(path.parent for path in extracted.rglob("scalefactors_json.json"))
stained = temp_dir / "if.spatialdata.zarr"
out = run(*loader_args(expression, spatial_dir, stained, stain="if"))
assert out.returncode == 0, out.stdout + out.stderr
sdata_if = sd.read_zarr(stained)
assert {name for _, name, _ in sdata_if.gen_elements()} == {"image", "spots", "table"}
flags_if = spatial_ground_truth.flags(spatialdata_utils.inventory(sdata_if))
assert flags_if == {**FLAGS, "has_he_image": False, "has_morphology_image": True}, flags_if
assert np.array_equal(np.asarray(sdata_if.images["image"].data), array)

print(">> A tarball with a member outside the extraction directory fails", flush=True)
evil = temp_dir / "evil.tar.gz"
with tarfile.open(evil, "w:gz") as tf:
  info = tarfile.TarInfo("../escaped.txt")
  info.size = 4
  tf.addfile(info, io.BytesIO(b"data"))
out = run(*loader_args(expression, evil, temp_dir / "evil.spatialdata.zarr"))
assert out.returncode != 0
assert "outside the extraction directory" in out.stderr, out.stdout + out.stderr
assert not (temp_dir / "escaped.txt").exists()

print(">> A file that is not a tarball fails", flush=True)
not_a_tarball = temp_dir / "not_a_tarball.txt"
not_a_tarball.write_text("not a tarball")
out = run(*loader_args(expression, not_a_tarball, temp_dir / "not_a_tarball.spatialdata.zarr"))
assert out.returncode != 0
assert "Expected a Space Ranger spatial tarball or directory" in out.stderr, out.stdout + out.stderr

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in temp_dir.iterdir() if path.name.startswith(".visium_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
