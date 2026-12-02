import io
import json
import re
import subprocess
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import shapely
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/tenx_xenium/tenx_xenium",
  "config": "target/executable/loaders/spatial/tenx_xenium/.config.vsh.yaml",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# the smallest public Xenium output, one of the datasets spatialdata-io tests its reader on
URL = "https://cf.10xgenomics.com/samples/xenium/4.0.0/Xenium_V1_Human_Ovary_tiny/Xenium_V1_Human_Ovary_tiny_outs.zip"

PAR = {
  "dataset_id": "tenx_xenium_test",
  "dataset_name": "Xenium test",
  "dataset_url": URL,
  "dataset_reference": ["foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "10x Xenium",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "ovary",
  "tissue_ontology_term_id": "UBERON:0000992",
}

ELEMENTS = {"image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries", "nucleus_boundaries", "table"}

# feature names of the control probes, codewords and blanks of a Xenium panel
NOT_GENES = re.compile(r"^(NegControl|BLANK|Blank|UnassignedCodeword|DeprecatedCodeword|GenomicControl|Intergenic)")

N_SAMPLE = 200


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(input, output):
  args = ["--input", input, "--output", output]
  for key, value in PAR.items():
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


def to_global(element, coords):
  """`coords` (an n x 2 array of x, y in the units of `element`) in `global`."""
  affine = get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
  return coords @ affine[:2, :2].T + affine[:2, 2]


def inside_extent(coords, extent, tolerance=0.0):
  (min_x, min_y), (max_x, max_y) = extent
  x, y = coords[:, 0], coords[:, 1]
  return (x >= min_x - tolerance) & (x <= max_x + tolerance) & (y >= min_y - tolerance) & (y <= max_y + tolerance)


print(">> Downloading the test dataset and reading its experiment.xenium", flush=True)
archive = temp_dir / "download" / "outs.zip"
archive.parent.mkdir(parents=True, exist_ok=True)
download(URL, archive)
with zipfile.ZipFile(archive) as zf:
  member = next(name for name in zf.namelist() if Path(name).name == "experiment.xenium")
  experiment = json.loads(zf.read(member))

print(">> Running the loader on the zip", flush=True)
output = temp_dir / "output.spatialdata.zarr"
out = run(*loader_args(archive, output))
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr

sdata = sd.read_zarr(output)
print(sdata, flush=True)

print(">> The store has the elements of the spec", flush=True)
names = {name for _, name, _ in sdata.gen_elements()}
assert names == ELEMENTS, names
assert spatialdata_utils.inventory(sdata)["images"] == ["image"]

print(">> attrs hold the dataset metadata and the provenance", flush=True)
assert sdata.attrs == {
  **{key: PAR[key] for key in spatialdata_utils.DATASET_KEYS},
  "segmentation_source": "vendor",
  "transcript_assignment_source": "vendor",
  "micrometers_per_unit": experiment["pixel_size"],
}, sdata.attrs

print(">> Every element is in global only", flush=True)
assert list(sdata.coordinate_systems) == ["global"], sdata.coordinate_systems
for _, name, element in sdata.gen_spatial_elements():
  assert list(get_transformation(element, get_all=True)) == ["global"], name

print(">> The table has integer counts of genes only", flush=True)
table = sdata.tables["table"]
assert table.n_obs == experiment["num_cells"], (table.n_obs, experiment["num_cells"])
assert table.X is None
assert list(table.layers) == ["counts"]
assert np.issubdtype(table.layers["counts"].dtype, np.integer), table.layers["counts"].dtype
assert table.layers["counts"].sum() > 0
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var_names) == list(table.var["feature_id"])
# Ensembl gene ids, and transcript ids for the probes of an isoform (CD45RA and CD45RO in the test dataset)
assert table.var["feature_id"].str.match(r"^ENS[A-Z]*[GT]\d{11}(\.\d+)?$").all(), table.var["feature_id"].head()
assert not table.var["feature_name"].str.match(NOT_GENES).any()
for key in ["organism", "assay", "tissue"]:
  for column in [key, f"{key}_ontology_term_id"]:
    assert set(table.obs[column]) == {PAR[column]}, (column, set(table.obs[column]))
assert table.uns["xenium_analysis_sw_version"] == experiment["analysis_sw_version"]

print(">> The table annotates the cell segmentation", flush=True)
attrs = table.uns["spatialdata_attrs"]
region, instance_key = attrs["region"], attrs["instance_key"]
assert region in ["cell_labels", "cell_boundaries"], region
if region == "cell_labels":
  labels = np.asarray(sdata.labels[region]["scale0"]["image"])
  assert set(table.obs[instance_key]) == set(np.unique(labels[labels > 0]).tolist())
else:
  assert set(table.obs[instance_key]) == set(sdata.shapes[region].index)

print(">> The table's centroids are in global units, inside the cells and the image", flush=True)
rng = np.random.default_rng(0)
image = sdata.images["image"]["scale0"]["image"]
image_extent = ((0, 0), (image.sizes["x"], image.sizes["y"]))
assert get_transformation(sdata.images["image"], "global").to_affine_matrix(("x", "y"), ("x", "y")).tolist() == np.eye(3).tolist()
boundaries = sdata.shapes["cell_boundaries"]
sample = rng.choice(table.n_obs, size=min(N_SAMPLE, table.n_obs), replace=False)
centroids = table.obsm["spatial"][sample]
assert inside_extent(centroids, image_extent).all()
for (x, y), cell_id in zip(centroids, table.obs_names[sample]):
  polygon = shapely.transform(boundaries.geometry.loc[cell_id], lambda xy: to_global(boundaries, xy))
  distance = polygon.distance(shapely.Point(x, y))
  assert distance < 3, (cell_id, distance)

print(">> Transcripts are assigned to the cells of the table, inside the image", flush=True)
transcripts = sdata.points["transcripts"]
assert str(transcripts["cell_id"].dtype) == "string", transcripts["cell_id"].dtype
transcripts = transcripts.compute()
assert {"x", "y", "feature_name", "cell_id"} <= set(transcripts.columns)
sample = transcripts.sample(n=min(10_000, len(transcripts)), random_state=0)
assigned = sample["cell_id"].isin(table.obs_names)
assert assigned.mean() > 0.5, assigned.mean()
coords = to_global(sdata.points["transcripts"], sample[["x", "y"]].to_numpy())
assert inside_extent(coords, image_extent, tolerance=1).all()

print(">> Unassigned transcripts have a missing cell_id, every other one is a cell of the table", flush=True)
cell_id = transcripts["cell_id"]
assert cell_id.dropna().isin(table.obs_names).all()
# the source marks unassigned transcripts with the vendor marker of Xenium Onboard Analysis 1.3.0 and later
with zipfile.ZipFile(archive) as zf:
  member = next(name for name in zf.namelist() if Path(name).name == "transcripts.parquet")
  source = pq.read_table(io.BytesIO(zf.read(member)), columns=["cell_id"]).column("cell_id").to_pandas()
source = source.astype(str).astype("string")
unassigned = ~source.isin(table.obs_names)
assert set(source[unassigned]) == {"UNASSIGNED"}, source[unassigned].unique()[:5]
assert len(cell_id) == len(source)
assert 0 < cell_id.isna().sum() == unassigned.sum(), (cell_id.isna().sum(), unassigned.sum())

print(">> Control probes, codewords and blanks stay in the transcripts", flush=True)
not_genes = set(transcripts.loc[~transcripts["is_gene"], "feature_name"].astype(str))
assert not_genes, "expected non-gene features in the transcripts of the test dataset"
assert not not_genes & set(table.var["feature_name"])

print(">> The store is consistent, with cells as observations", flush=True)
inventory = spatialdata_utils.inventory(sdata)
assert spatial_ground_truth.check(inventory, require_ground_truth=False) == []
flags = spatial_ground_truth.flags(inventory)
assert flags["has_transcripts"] and flags["has_morphology_image"], flags
assert flags["observation_unit"] == "cell", flags

print(">> The vendor segmentation and assignment are not ground truth, so validate_dataset refuses the store", flush=True)
assert flags["ground_truth_level"] is None, flags
for key in ["has_cell_types", "has_cell_segmentation", "has_nucleus_segmentation", "has_transcript_assignment"]:
  assert flags[key] is False, (key, flags)
problems = spatial_ground_truth.check(inventory)
assert len(problems) == 1 and "no ground truth" in problems[0], problems

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})

print(">> Loading twice gives identical stores", flush=True)
again = temp_dir / "again.spatialdata.zarr"
out = run(*loader_args(archive, again))
assert out.returncode == 0, out.stdout + out.stderr
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> Transcripts assigned to a cell that is not in the table fail", flush=True)
unexpected = temp_dir / "unexpected"
with zipfile.ZipFile(archive) as zf:
  zf.extractall(unexpected)
path = next(unexpected.rglob("transcripts.parquet"))
parquet = pq.read_table(path)
values = parquet.column("cell_id").to_pylist()
values[values.index("UNASSIGNED")] = "not_a_cell"
parquet = parquet.set_column(
  parquet.schema.get_field_index("cell_id"), "cell_id", pa.array(values, type=parquet.schema.field("cell_id").type)
)
pq.write_table(parquet, path)
out = run(*loader_args(unexpected, temp_dir / "unexpected.spatialdata.zarr"))
assert out.returncode != 0
assert "not in the table: ['not_a_cell']" in out.stderr, out.stdout + out.stderr

print(">> A zip with a member outside the extraction directory fails", flush=True)
evil = temp_dir / "evil.zip"
with zipfile.ZipFile(evil, "w") as zf:
  zf.writestr("../escaped.txt", "data")
out = run(*loader_args(evil, temp_dir / "evil.spatialdata.zarr"))
assert out.returncode != 0
assert "outside the extraction directory" in out.stderr, out.stdout + out.stderr

print(">> A file that is not a zip fails", flush=True)
not_a_zip = temp_dir / "not_a_zip.txt"
not_a_zip.write_text("not a zip")
out = run(*loader_args(not_a_zip, temp_dir / "not_a_zip.spatialdata.zarr"))
assert out.returncode != 0
assert "Expected a Xenium output zip or a directory with experiment.xenium" in out.stderr, out.stdout + out.stderr

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in temp_dir.iterdir() if path.name.startswith(".xenium_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
