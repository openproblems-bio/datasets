import gzip
import io
import json
import re
import subprocess
import sys
import tarfile
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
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
import dataset_metadata
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# the smallest public Xenium output, one of the datasets spatialdata-io tests its reader on
URL = "https://cf.10xgenomics.com/samples/xenium/4.0.0/Xenium_V1_Human_Ovary_tiny/Xenium_V1_Human_Ovary_tiny_outs.zip"

PAR = {
  "dataset_id": "tenx_xenium_test",
  "dataset_name": "Xenium test",
  "dataset_url": URL,
  "dataset_reference": ["10.1000/foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "open",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": "Xenium Human Multi-Tissue and Cancer Panel",
  "dataset_cell_filtering": "unfiltered",
  "counts_source": "vendor",
  "counts_source_description": "Counted by Xenium Onboard Analysis, as a test says.",
  "cell_type_source": "author",
  "cell_type_method": "manual",
  "cell_type_source_description": "Made up for this test. These are not cell types.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "10x Xenium",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "ovary",
  "tissue_ontology_term_id": "UBERON:0000992",
}

ELEMENTS = {"image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries", "nucleus_boundaries", "table"}

# how the annotations file of the test is read
ANNOTATIONS = [
  "--cell_type_column", "final_CT", "--cell_type_missing", "Low quality;Unclear", "--obs_columns", "lineage;sample;plate",
]

# the items that the loader takes from the output of the vendor, and gives a source when none is given; the counts
# always have one
VENDOR_ITEMS = ["image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment"]
VENDOR_ANNOTATIONS = [item for item in VENDOR_ITEMS if spatial_ground_truth.ITEMS[item].annotation]

# feature names of the control probes, codewords and blanks of a Xenium panel
NOT_GENES = re.compile(r"^(NegControl|BLANK|Blank|UnassignedCodeword|DeprecatedCodeword|GenomicControl|Intergenic)")

N_SAMPLE = 200


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(input, output, annotations=None, annotation_args=ANNOTATIONS):
  annotations = csv if annotations is None else annotations
  args = ["--input", input, "--output", output, "--input_annotations", annotations, *annotation_args]
  for key, value in PAR.items():
    if f"--{key}" in annotation_args:
      continue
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


def assert_fails(message, *args):
  """The loader fails with `message`, and does not write a store."""
  output = temp_dir / "fails.spatialdata.zarr"
  out = run(*loader_args(*args[:1], output, *args[1:]))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr
  assert not output.exists()
  return out


def make_tar(path, contents):
  """A `.tar.gz` of `contents`: the data of each file by name, or a `TarInfo` for a member that is not a file."""
  with tarfile.open(path, "w:gz") as tar:
    for name, data in contents.items():
      if isinstance(data, tarfile.TarInfo):
        tar.addfile(data)
      else:
        info = tarfile.TarInfo(name)
        info.size = len(data)
        tar.addfile(info, io.BytesIO(data))
  return path


def link(name, target, type=tarfile.SYMTYPE):
  info = tarfile.TarInfo(name)
  info.type, info.linkname = type, target
  return info


def write_annotations(name, data):
  path = temp_dir / name
  data.to_csv(path, index=False)
  return path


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

print(">> Making annotations for some of the cells", flush=True)
unpacked = temp_dir / "unpacked"
with zipfile.ZipFile(archive) as zf:
  zf.extractall(unpacked)
cell_ids = pq.read_table(next(unpacked.rglob("cells.parquet"))).column("cell_id").to_pandas().astype(str)
# in another order than the cells, and without the first five
annotations = pd.DataFrame({"cell_id": cell_ids[5:].sample(frac=1, random_state=0).to_numpy()})
rows = np.arange(len(annotations))
annotations["final_CT"] = np.array(["T cell", "Fibroblast, resting", "Low quality", "Unclear", "", "NA", "na"])[rows % 7]
# text that a reader could take for a number or a missing value is copied as it is
annotations["lineage"] = np.array(["01", "None", "", "1e3", "NA", " nA "])[rows % 6]
annotations["sample"] = "S1"
# only digits: a reader that guesses types would make these 1 and 2
annotations["plate"] = np.array(["01", "02"])[rows % 2]
annotations["cluster"] = rows
csv = write_annotations("annotations.csv", annotations)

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

print(">> attrs hold the dataset metadata and where each item comes from", flush=True)
software = f"Xenium Onboard Analysis {experiment['analysis_sw_version'].removeprefix('xenium-')}"
taken = f"Taken from the output of {software}."
assert re.fullmatch(r"Taken from the output of Xenium Onboard Analysis [0-9.]+\.", taken), taken
assert "xenium_ranger" not in experiment
fields = [key for key, field in dataset_metadata.FIELDS.items() if field.argument]
assert sdata.attrs == {
  **{key: PAR[key] for key in fields if key in PAR},
  "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
  **{f"dataset_{column}": PAR[column] for column in dataset_metadata.CONSTANT_COLUMNS},
  **{f"{item}_source": "vendor" for item in VENDOR_ITEMS},
  **{f"{item}_method": "algorithmic" for item in VENDOR_ANNOTATIONS},
  **{f"{item}_source_description": taken for item in VENDOR_ITEMS},
  **{key: PAR[key] for key in ["counts_source", "counts_source_description"]},
  **{key: PAR[key] for key in ["cell_type_source", "cell_type_method", "cell_type_source_description"]},
  "micrometers_per_unit": experiment["pixel_size"],
  "ground_truth_level": "moderate",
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

print(">> Every cell has the annotations of its row, or missing values", flush=True)
expected = annotations.set_index("cell_id").reindex(table.obs_names).astype(object)
expected = expected.where(expected.notna() & ~expected.isin(["", "NA", "na", " nA "]))
expected["final_CT"] = expected["final_CT"].mask(expected["final_CT"].isin(["Low quality", "Unclear"]))
for column, source in [("cell_type", "final_CT"), ("lineage", "lineage"), ("sample", "sample"), ("plate", "plate")]:
  assert isinstance(table.obs[column].dtype, pd.CategoricalDtype), (column, table.obs[column].dtype)
  values = table.obs[column].astype(object)
  assert (values.isna() == expected[source].isna()).all(), column
  assert (values.dropna() == expected[source].dropna()).all(), column
assert table.obs["cell_type"].isna().any() and table.obs["sample"].isna().sum() == 5
assert set(table.obs["cell_type"].cat.categories) == {"T cell", "Fibroblast, resting"}
assert set(table.obs["lineage"].cat.categories) == {"01", "None", "1e3"}
assert set(table.obs["plate"].cat.categories) == {"01", "02"}
assert not {"final_CT", "cluster"} & set(table.obs.columns), list(table.obs.columns)
n_labelled = table.obs["cell_type"].notna().sum()
assert f"{n_labelled} of {table.n_obs} cells have a cell type" in out.stdout, out.stdout
counts = table.obs["cell_type"].value_counts(dropna=False).to_dict()
assert f">> Cell types: {counts}" in out.stdout, out.stdout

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
  polygon = shapely.transform(boundaries.geometry.loc[cell_id], lambda xy: spatialdata_utils.coords_to_global(boundaries, xy))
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
coords = spatialdata_utils.coords_to_global(sdata.points["transcripts"], sample[["x", "y"]].to_numpy())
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
spatialdata_utils.check_store(sdata, "The store is inconsistent:")
flags = spatial_ground_truth.flags(spatialdata_utils.inventory(sdata))
assert flags["has_transcripts"] and flags["has_morphology_image"], flags
assert flags["observation_unit"] == "cell", flags

print(">> The cell types are ground truth, the segmentation and assignment of the vendor are not", flush=True)
assert flags["ground_truth"] == ["cell_type"] and flags["ground_truth_level"] == "moderate", flags
# the vendor's annotations are there, they just are not ground truth
for key in ["has_cell_types", "has_cell_segmentation", "has_nucleus_segmentation", "has_transcript_assignment"]:
  assert flags[key] is True, (key, flags)

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})

print(">> A .tar.gz with nested outs and gzipped annotations with another id column give the same store", flush=True)
nested = temp_dir / "nested.tar.gz"
with tarfile.open(nested, "w:gz") as tar:
  tar.add(next(unpacked.rglob("experiment.xenium")).parent, "GSM1_sample/outs")
  tar.addfile(tarfile.TarInfo("GSM1_sample/work/cells.parquet"))
# without the extension, as a download can be named after its URL
gzipped = temp_dir / "annotations_gz"
gzipped.write_bytes(gzip.compress(annotations.rename(columns={"cell_id": "barcode"}).to_csv(index=False).encode()))
again = temp_dir / "again.spatialdata.zarr"
out = run(*loader_args(nested, again, gzipped, [*ANNOTATIONS, "--cell_id_column", "barcode"]))
assert out.returncode == 0, out.stdout + out.stderr
assert "work/cells.parquet" not in out.stdout, out.stdout
files_out, files_again = spatialdata_test_data.files(output), spatialdata_test_data.files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> A disease is stored as constant columns of obs only when given, and not in the attrs", flush=True)
DISEASE = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
DISEASE_ARGS = [argument for key, value in DISEASE.items() for argument in [f"--{key}", value]]
assert not set(DISEASE) & set(table.obs.columns), table.obs.columns
with_disease = temp_dir / "disease.spatialdata.zarr"
out = run(*loader_args(archive, with_disease, csv, [*ANNOTATIONS, *DISEASE_ARGS]))
assert out.returncode == 0, out.stdout + out.stderr
disease_sdata = sd.read_zarr(with_disease)
disease_obs = disease_sdata.tables["table"].obs
assert [column for column in disease_obs.columns if column not in table.obs.columns] == list(DISEASE)
for key, value in DISEASE.items():
  assert disease_obs[key].dtype == "category" and set(disease_obs[key]) == {value}, (key, set(disease_obs[key]))
assert disease_sdata.attrs == sdata.attrs, disease_sdata.attrs

print(">> A disease without its ontology term, or the other way round, fails before reading", flush=True)
for key in DISEASE:
  out = assert_fails(
    "disease and disease_ontology_term_id are only given together", archive, csv,
    [*ANNOTATIONS, f"--{key}", DISEASE[key]],
  )
  assert ">> Reading" not in out.stdout, out.stdout

print(">> Descriptions of the sources replace the sentences of the loader", flush=True)
ranger = temp_dir / "ranger"
with zipfile.ZipFile(archive) as zf:
  zf.extractall(ranger)
# the reader takes the version of Xenium Ranger for that of the output
specs_file = next(ranger.rglob("experiment.xenium"))
specs_file.write_text(json.dumps({**experiment, "xenium_ranger": {
  "version": "xenium-9.8.7.6", "command_line": "xeniumranger relabel --id not_import-segmentation",
}}))
described = {item: f"The {item}, as 'described' by someone (5 µm)." for item in VENDOR_ITEMS}
args = [*ANNOTATIONS]
for item, description in described.items():
  args += [f"--{item}_source_description", description]
with_descriptions = temp_dir / "descriptions.spatialdata.zarr"
out = run(*loader_args(ranger, with_descriptions, csv, args))
assert out.returncode == 0, out.stdout + out.stderr
assert sd.read_zarr(with_descriptions).attrs == {
  **sdata.attrs,
  **{f"{item}_source_description": description for item, description in described.items()},
}, sd.read_zarr(with_descriptions).attrs

print(">> Without a description, the sentence of the loader names Xenium Ranger when it was used", flush=True)
ranger_output = temp_dir / "ranger.spatialdata.zarr"
out = run(*loader_args(ranger, ranger_output))
assert out.returncode == 0, out.stdout + out.stderr
assert sd.read_zarr(ranger_output).attrs == {
  **sdata.attrs,
  **{f"{item}_source_description": f"{taken[:-1]}, later processed with Xenium Ranger 9.8.7.6." for item in described},
}, sd.read_zarr(ranger_output).attrs

print(">> Arguments replace what the loader knows of the vendor, and set how the cell types were made", flush=True)
# the annotations without --obs_columns
args = [
  *ANNOTATIONS[:4], "--cell_type_method", "algorithmic",
  "--cell_segmentation_source", "author", "--cell_segmentation_method", "both",
  "--cell_segmentation_source_description", "Drawn by the authors on the outlines of the vendor.",
  "--transcripts_source", "vendor", "--nucleus_segmentation_method", "unknown",
  "--annotation_columns", "lineage", "--annotation_columns_source", "third_party",
  "--annotation_columns_method", "manual", "--annotation_columns_source_description", "Lineages of a later study.",
]
replaced = temp_dir / "replaced.spatialdata.zarr"
out = run(*loader_args(archive, replaced, csv, args))
assert out.returncode == 0, out.stdout + out.stderr
replaced_sdata = sd.read_zarr(replaced)
assert replaced_sdata.attrs == {
  **sdata.attrs,
  "cell_type_method": "algorithmic",
  "cell_segmentation_source": "author",
  "cell_segmentation_method": "both",
  "cell_segmentation_source_description": "Drawn by the authors on the outlines of the vendor.",
  "nucleus_segmentation_method": "unknown",
  "annotation_columns": ["lineage"],
  "lineage_source": "third_party",
  "lineage_method": "manual",
  "lineage_source_description": "Lineages of a later study.",
}, replaced_sdata.attrs
# the annotation columns are kept without being named by --obs_columns
assert "lineage" in replaced_sdata.tables["table"].obs and "sample" not in replaced_sdata.tables["table"].obs
spatialdata_utils.check_store(replaced_sdata, "The store is inconsistent:")
replaced_flags = spatial_ground_truth.flags(spatialdata_utils.inventory(replaced_sdata))
assert replaced_flags["ground_truth"] == ["cell_segmentation"], replaced_flags
assert replaced_flags["has_cell_types"] and replaced_flags["has_cell_segmentation"], replaced_flags
assert replaced_flags["ground_truth_level"] == "moderate", replaced_flags

print(">> Without annotations, the output of the vendor is a dataset without ground truth", flush=True)
CELL_TYPE_KEYS = ["cell_type_source", "cell_type_method", "cell_type_source_description"]


def vendor_args(output, *extra):
  """The arguments of a run without an annotations file, nor the arguments of the cell types."""
  args = ["--input", archive, "--output", output, *extra]
  for key, value in PAR.items():
    if key not in CELL_TYPE_KEYS and f"--{key}" not in extra:
      for item in value if isinstance(value, list) else [value]:
        args += [f"--{key}", item]
  return args


vendor_output = temp_dir / "vendor.spatialdata.zarr"
out = run(*vendor_args(vendor_output))
assert out.returncode == 0, out.stdout + out.stderr
assert ">> No annotations" in out.stdout, out.stdout
vendor_sdata = sd.read_zarr(vendor_output)
spatialdata_utils.check_store(vendor_sdata, "The store is inconsistent:")
assert vendor_sdata.attrs == {
  **{key: value for key, value in sdata.attrs.items() if key not in CELL_TYPE_KEYS},
  "ground_truth_level": "none",
}, vendor_sdata.attrs
vendor_obs = vendor_sdata.tables["table"].obs
assert not {"cell_type", "lineage", "sample", "plate"} & set(vendor_obs.columns), list(vendor_obs.columns)
assert vendor_sdata.tables["table"].n_obs == table.n_obs
vendor_flags = spatial_ground_truth.flags(spatialdata_utils.inventory(vendor_sdata))
assert vendor_flags["ground_truth"] == [] and not vendor_flags["has_cell_types"], vendor_flags
assert vendor_flags["has_cell_segmentation"] and vendor_flags["has_transcript_assignment"], vendor_flags

print(">> Without annotations, the arguments of annotations are refused before anything is read", flush=True)
for extra, message in [
  (["--cell_type_column", "final_CT"], "--input_annotations and --cell_type_column go together"),
  (["--input_annotations", csv], "--input_annotations and --cell_type_column go together"),
  (["--cell_type_source", "author"], "--cell_type_source is set, but without --input_annotations"),
  (["--cell_type_method", "manual"], "--cell_type_method is set, but without --input_annotations"),
  (["--obs_columns", "lineage"], "--obs_columns is set, but without --input_annotations"),
  (
    ["--annotation_columns", "lineage", "--annotation_columns_source", "author", "--annotation_columns_method",
     "manual", "--annotation_columns_source_description", "Lineages."],
    "--annotation_columns is set, but without --input_annotations",
  ),
]:
  failed = temp_dir / "vendor_fails.spatialdata.zarr"
  out = run(*vendor_args(failed, *map(str, extra)))
  assert out.returncode != 0 and message in out.stderr, out.stdout + out.stderr
  assert ">> Reading" not in out.stdout and not failed.exists(), out.stdout

print(">> An output with outlines that were imported into it fails, before it is read", flush=True)
for command in ["xeniumranger import-segmentation --id x --nuclei outlines.geojson", "/opt/bin/xeniumranger  import-segmentation"]:
  specs_file.write_text(json.dumps({**experiment, "xenium_ranger": {"version": "xenium-9.8.7.6", "command_line": command}}))
  out = assert_fails("outlines were imported with 'xeniumranger import-segmentation'", ranger)
  assert "SpatialData object" not in out.stdout, out.stdout

print(">> The id column can be kept under its own name", flush=True)
kept = temp_dir / "kept.spatialdata.zarr"
args = ["--cell_type_column", "final_CT", "--cell_id_column", "barcode", "--obs_columns", "barcode"]
out = run(*loader_args(archive, kept, gzipped, [*args, "--counts_source_description", "Counted by someone."]))
assert out.returncode == 0, out.stdout + out.stderr
obs = sd.read_zarr(kept).tables["table"].obs
assert sd.read_zarr(kept).attrs == {**sdata.attrs, "counts_source_description": "Counted by someone."}
barcodes = obs["barcode"].astype(object).dropna()
assert len(barcodes) == len(annotations) and (barcodes == barcodes.index).all()

print(">> Annotations that do not match the cells fail", flush=True)
extra = annotations.iloc[[0]].assign(cell_id="0012")
for name, data, message in [
  # the id is read as text: it keeps its zeros
  ("not_in_data.csv", pd.concat([annotations, extra]), "1 annotated cell not in the data: ['0012']"),
  ("twice.csv", pd.concat([annotations, annotations.iloc[[3]]]), f"occurs more than once: ['{annotations['cell_id'][3]}']"),
  ("digits.csv", annotations.iloc[:2].assign(cell_id=["0012", "0013"]), "2 annotated cells not in the data: ['0012', '0013']"),
  ("no_id.csv", pd.concat([annotations, extra.assign(cell_id="")]), "1 row without a 'cell_id'"),
  ("na_id.csv", pd.concat([annotations, extra.assign(cell_id="NA")]), "1 row without a 'cell_id'"),
  ("lower_na_id.csv", pd.concat([annotations, extra.assign(cell_id="na")]), "1 row without a 'cell_id'"),
  (
    "no_labels.csv", annotations.assign(final_CT="Unclear"),
    "attrs['cell_type_source'] is set, but the dataset has no cell type annotations",
  ),
]:
  assert_fails(message, archive, write_annotations(name, data))

print(">> Columns that the annotations do not have fail", flush=True)
for args in [
  ["--cell_type_column", "nope"],
  ["--cell_type_column", "final_CT", "--cell_id_column", "nope"],
  ["--cell_type_column", "final_CT", "--obs_columns", "lineage;nope"],
]:
  assert_fails("has no column ['nope']", archive, csv, args)

print(">> Computed clusterings and spatial domains are refused before anything is read", flush=True)
computed = write_annotations("computed.csv", annotations.assign(leiden="1", louvain="2", spatial_domain="cortex"))
for args, message in [
  (["--cell_type_column", "leiden"], "--annotation_columns names leiden: computed clusterings are not kept"),
  (
    ["--cell_type_column", "final_CT", "--obs_columns", "lineage;louvain;leiden"],
    "--annotation_columns names louvain, leiden: computed clusterings are not kept",
  ),
  (
    ["--cell_type_column", "final_CT", "--annotation_columns", "louvain", "--annotation_columns_source", "author",
     "--annotation_columns_method", "manual", "--annotation_columns_source_description", "Clusters."],
    "--annotation_columns names louvain: computed clusterings are not kept",
  ),
  (
    ["--cell_type_column", "final_CT", "--obs_columns", "lineage;spatial_domain"],
    "--annotation_columns names spatial_domain",
  ),
]:
  out = assert_fails(message, archive, computed, args)
  assert ">> Reading" not in out.stdout, out.stdout

print(">> Blank descriptions of a source are refused before anything is read", flush=True)
items = ["cell_type", "counts", *VENDOR_ITEMS]
for item, blank in [*[(item, " ") for item in items], ("cell_type", "\u200b"), ("counts", "\u200b ")]:
  out = assert_fails(
    f"par['{item}_source_description'] is {blank!r}, expected one or two sentences", archive, csv,
    [*ANNOTATIONS, f"--{item}_source_description", blank],
  )
  assert ">> Reading" not in out.stdout, out.stdout

print(">> Every problem with the arguments is listed before anything is read", flush=True)
out = assert_fails(
  "The arguments are invalid:", archive, csv,
  [
    *ANNOTATIONS, "--dataset_license", "CC BY", "--cell_segmentation_source", "author", "--he_image_source", "vendor",
    "--spatial_domain_method", "manual",
  ],
)
assert ">> Reading" not in out.stdout, out.stdout
problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
for expected in [
  "par['dataset_license'] is 'CC BY'",
  "par['cell_segmentation_method'] is missing for the cell segmentation",
  "par['cell_segmentation_source_description'] is missing for the cell segmentation",
  "--he_image_source is set, but a Xenium output has no H&E image (`he_image`)",
  "--spatial_domain_method is set, but a Xenium output has no spatial domain annotations",
]:
  assert any(expected in problem for problem in problems), (expected, problems)

print(">> Columns to keep that would replace a column of the table fail", flush=True)
for column in ["cell_type", "cell_id", "region", "tissue"]:
  data = annotations.assign(**{column: annotations["cell_id"]})
  assert_fails(
    f"--obs_columns or --annotation_columns ['{column}'] would replace", archive,
    write_annotations(f"replaces_{column}.csv", data),
    ["--cell_type_column", "final_CT", "--obs_columns", column],
  )

print(">> Transcripts assigned to a cell that is not in the table fail", flush=True)
path = next(unpacked.rglob("transcripts.parquet"))
parquet = pq.read_table(path)
values = parquet.column("cell_id").to_pylist()
values[values.index("UNASSIGNED")] = "not_a_cell"
parquet = parquet.set_column(
  parquet.schema.get_field_index("cell_id"), "cell_id", pa.array(values, type=parquet.schema.field("cell_id").type)
)
pq.write_table(parquet, path)
assert_fails("not in the table: ['not_a_cell']", unpacked)

print(">> An archive with a member outside the extraction directory fails", flush=True)
evil = temp_dir / "evil.zip"
with zipfile.ZipFile(evil, "w") as zf:
  zf.writestr("../escaped.txt", "data")
assert_fails("outside the extraction directory", evil)
for i, name in enumerate(["../escaped.txt", "outs/../../escaped.txt", "/escaped.txt"]):
  evil = make_tar(temp_dir / f"evil_{i}.tar.gz", {"outs/experiment.xenium": b"{}", name: b"data"})
  assert_fails(f"'{name}' would be extracted outside the extraction directory", evil)
assert not list(temp_dir.rglob("escaped.txt"))

print(">> A .tar.gz with a link in the place of a file that the loader reads fails", flush=True)
for i, member in enumerate([
  link("outs/cells.parquet", "/etc/passwd"),
  link("outs/morphology_focus", "/etc"),
  link("outs/cells.parquet", "../../secret", tarfile.LNKTYPE),
]):
  evil = make_tar(temp_dir / f"link_{i}.tar.gz", {"outs/experiment.xenium": b"{}", member.name: member})
  assert_fails(f"'{member.name}' is not a regular file", evil)

print(">> Several Xenium outputs fail, and are named", flush=True)
specs = {f"{name}/outs/experiment.xenium": b"{}" for name in ["a", "b"]}
several_dir = temp_dir / "several"
several_zip = temp_dir / "several.zip"
with zipfile.ZipFile(several_zip, "w") as zf:
  for name, data in specs.items():
    zf.writestr(name, data)
    (several_dir / name).parent.mkdir(parents=True)
    (several_dir / name).write_bytes(data)
several_tar = make_tar(temp_dir / "several.tar.gz", specs)
assert_fails("2 folders with an experiment.xenium, expected one: a/outs, b/outs", several_zip)
assert_fails("2 folders with an experiment.xenium, expected one: a/outs, b/outs", several_tar)
assert_fails(f"expected one: {several_dir}/a/outs, {several_dir}/b/outs", several_dir)

print(">> An archive without a Xenium output fails", flush=True)
assert_fails("no experiment.xenium", make_tar(temp_dir / "empty.tar.gz", {"readme.txt": b"nothing"}))

print(">> A file that is not an archive fails", flush=True)
not_an_archive = temp_dir / "not_an_archive.txt"
not_an_archive.write_text("not an archive")
assert_fails("Expected a Xenium output zip, .tar.gz or directory with experiment.xenium", not_an_archive)

print(">> The annotations, and who made the cell types and how, are required", flush=True)
args = loader_args(archive, temp_dir / "not_written.spatialdata.zarr")
cell_type_keys = ["--cell_type_source", "--cell_type_method", "--cell_type_source_description"]
for argument in ["--input_annotations", "--counts_source", *cell_type_keys]:
  i = args.index(argument)
  out = run(*args[:i], *args[i + 2:])
  assert out.returncode != 0
  assert argument.removeprefix("--") in out.stdout + out.stderr, out.stdout + out.stderr
  assert ">> Reading" not in out.stdout, out.stdout
without = [arg for i, arg in enumerate(args) if arg not in cell_type_keys and args[i - 1] not in cell_type_keys]
out = run(*without)
assert out.returncode != 0
message = f"{', '.join(cell_type_keys[:2])} and {cell_type_keys[2]} are required: the cell types of --cell_type_column"
assert message in out.stderr, out.stdout + out.stderr

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in temp_dir.iterdir() if path.name.startswith(".xenium_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
