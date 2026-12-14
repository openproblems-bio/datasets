import io
import json
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from PIL import Image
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
import dataset_metadata
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

PAR = {
  "dataset_id": "tenx_visium_test",
  "dataset_name": "Visium test",
  "dataset_url": "https://example.org/visium",
  "dataset_reference": ["10.1000/foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "unfiltered",
  "counts_source": "vendor",
  "counts_source_description": "Made up for this test, as if counted by Space Ranger.",
  "he_image_source": "vendor",
  "he_image_source_description": "Made up for this test, as if stained and imaged by the vendor.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "Visium Spatial Gene Expression V1",
  "assay_ontology_term_id": "EFO:0022857",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}

FILTERS = {
  "spot_filter_min_counts": 60,
  "spot_filter_min_genes": 25,
  "gene_filter_min_counts": 20,
  "gene_filter_min_spots": 10,
}

# the synthetic slide: a full-resolution pixel is 2 µm, the hexagonal grid has spots 100 µm apart, the high-resolution
# image is a quarter of the full resolution, and Space Ranger 2.0.0 wrote it
MICROMETERS_PER_PIXEL = 2.0
SPOT_DISTANCE = 100
NEIGHBOURS = [(0, 2), (1, 1), (1, -1)]
SCALEFACTORS = {
  "tissue_hires_scalef": 0.25,
  "tissue_lowres_scalef": 0.05,
  "fiducial_diameter_fullres": 50.0,
  "spot_diameter_fullres": 65 / MICROMETERS_PER_PIXEL,
}
VERSION = "spaceranger-2.0.0"
CHEMISTRY = "Spatial 3' v1"
TAKEN = "Taken from the output of Space Ranger 2.0.0, which places the spots of the slide on the tissue image."

ITEMS = ["transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "batch", "cell_type",
         "spatial_domain"]


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(expression, spatial, output, par=PAR, **extra):
  args = ["--input_expression", expression, "--input_spatial", spatial, "--output", output]
  for key, value in {**par, **extra}.items():
    if value is None:
      continue
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return args


def assert_fails(message, *args, **extra):
  """The loader fails with `message`, and does not write a store."""
  output = temp_dir / "fails.spatialdata.zarr"
  out = run(*loader_args(*args, output, **extra))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr
  assert not output.exists()
  return out


def make_source(rng):
  """A synthetic Space Ranger output: the barcodes, gene ids and symbols, counts (spots x features), feature types,
  the tissue positions and the high-resolution image."""
  rows, cols = 8, 16
  grid = [(row, col) for row in range(rows) for col in range(cols) if row % 2 == col % 2]
  barcodes = [f"AAAC{i:04d}-1" for i in range(len(grid))]
  step_x = SPOT_DISTANCE / 2 / MICROMETERS_PER_PIXEL
  step_y = SPOT_DISTANCE * np.sqrt(3) / 2 / MICROMETERS_PER_PIXEL
  positions = pd.DataFrame({
    "barcode": barcodes,
    "in_tissue": 1,
    "array_row": [row for row, _ in grid],
    "array_col": [col for _, col in grid],
    # in whole pixels, as Space Ranger writes them before version 2.1
    "pxl_row_in_fullres": [int(round(100 + row * step_y)) for row, _ in grid],
    "pxl_col_in_fullres": [int(round(60 + col * step_x)) for _, col in grid],
  })
  n_genes = 40
  gene_ids = [f"ENSMUSG{i:011d}" for i in range(n_genes)] + ["ADT_CD3"]
  # a duplicated symbol and mitochondrial genes
  symbols = [f"Gene{i}" for i in range(n_genes)]
  symbols[1] = symbols[0]
  symbols[2], symbols[3] = "mt-Co1", "mt-Nd1"
  symbols.append("CD3")
  feature_types = ["Gene Expression"] * n_genes + ["Antibody Capture"]
  lam = rng.uniform(0.2, 4, size=(len(barcodes), 1)) * rng.uniform(0.1, 2, size=(1, len(gene_ids)))
  counts = sp.csr_matrix(rng.poisson(lam).astype(np.float64))
  height = int(round((200 + rows * step_y) * SCALEFACTORS["tissue_hires_scalef"]))
  width = int(round((120 + cols * step_x) * SCALEFACTORS["tissue_hires_scalef"]))
  image = rng.integers(0, 256, size=(height, width, 3), dtype=np.uint8)
  return barcodes, gene_ids, symbols, feature_types, counts, positions, image


def write_h5(path, barcodes, gene_ids, symbols, feature_types, counts, version=VERSION):
  """A feature-barcode matrix in the format of Space Ranger: features x barcodes, compressed by column."""
  matrix = sp.csc_matrix(counts.T)
  path.parent.mkdir(parents=True, exist_ok=True)
  with h5py.File(path, "w") as f:
    if version is not None:
      f.attrs["software_version"] = version
    f.attrs["chemistry_description"] = CHEMISTRY
    f.attrs["library_ids"] = np.array([b"library"])
    f.attrs["filetype"] = "matrix"
    f.attrs["version"] = 2
    group = f.create_group("matrix")
    group.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
    # Space Ranger writes integers; other values are written as they are
    whole = np.array_equal(matrix.data, np.round(matrix.data))
    group.create_dataset("data", data=matrix.data.astype(np.int32) if whole else matrix.data)
    group.create_dataset("indices", data=matrix.indices.astype(np.int64))
    group.create_dataset("indptr", data=matrix.indptr.astype(np.int64))
    group.create_dataset("shape", data=np.array(matrix.shape, dtype=np.int32))
    features = group.create_group("features")
    features.create_dataset("id", data=np.array(gene_ids, dtype="S"))
    features.create_dataset("name", data=np.array(symbols, dtype="S"))
    features.create_dataset("feature_type", data=np.array(feature_types, dtype="S"))
    features.create_dataset("genome", data=np.array(["mm10"] * len(gene_ids), dtype="S"))
    features.create_dataset("_all_tag_keys", data=np.array([b"genome"]))
  return path


def write_spatial(directory, positions, image, v1=False):
  """The spatial outputs of Space Ranger: the scale factors, the images and the tissue positions, as Space Ranger
  writes them from version 2.0 on, or before that (`v1`, without a header)."""
  directory.mkdir(parents=True, exist_ok=True)
  (directory / "scalefactors_json.json").write_text(json.dumps(SCALEFACTORS))
  Image.fromarray(image).save(directory / "tissue_hires_image.png")
  Image.fromarray(image[::5, ::5]).save(directory / "tissue_lowres_image.png")
  if v1:
    positions.to_csv(directory / "tissue_positions_list.csv", index=False, header=False)
  else:
    positions.to_csv(directory / "tissue_positions.csv", index=False)
  return directory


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


def affine(element):
  return get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))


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


print(">> Making a synthetic Space Ranger output", flush=True)
rng = np.random.default_rng(0)
barcodes, all_ids, all_symbols, feature_types, all_counts, positions, image = make_source(rng)
# the gene expression features only; the antibody feature is for the test that refuses it
genes = [i for i, kind in enumerate(feature_types) if kind == "Gene Expression"]
gene_counts = all_counts[:, genes]
gene_ids, symbols = [all_ids[i] for i in genes], [all_symbols[i] for i in genes]
source_dir = temp_dir / "source"
expression = write_h5(
  source_dir / "filtered_feature_bc_matrix.h5", barcodes, gene_ids, symbols, ["Gene Expression"] * len(genes),
  gene_counts,
)
spatial_dir = write_spatial(source_dir / "outs" / "spatial", positions, image)
# with other files of the outputs that the loader leaves out, as Space Ranger 2.x writes them for an
# immunofluorescence CytAssist dataset
LEFT_OUT = [
  "aligned_fiducials.jpg", "detected_tissue_image.jpg", "aligned_tissue_image.jpg", "cytassist_image.tiff",
  "spatial_enrichment.csv", "barcode_fluorescence_intensity.csv",
]
for name in LEFT_OUT:
  (spatial_dir / name).write_bytes(b"not read")
spatial = temp_dir / "spatial.tar.gz"
with tarfile.open(spatial, "w:gz") as tar:
  tar.add(spatial_dir, "spatial")

print(">> Running the loader on the tarball", flush=True)
output = temp_dir / "output.spatialdata.zarr"
out = run(*loader_args(expression, spatial, output))
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr
print(">> Every file of the spatial outputs is read or left out with a reason, and only the read ones are extracted",
      flush=True)
assert ">> The spatial outputs have 10 files:" in out.stdout, out.stdout
for name in ["scalefactors_json.json", "tissue_hires_image.png", "tissue_positions.csv"]:
  assert f"     spatial/{name}: read, " in out.stdout, (name, out.stdout)
for name in [*LEFT_OUT, "tissue_lowres_image.png"]:
  assert f"     spatial/{name}: left out, " in out.stdout, (name, out.stdout)
assert "spatial/barcode_fluorescence_intensity.csv: left out, the mean and standard deviation" in out.stdout
assert ">> Extracting 3 of 11 archive members" in out.stdout, out.stdout
# what the dataset metadata and the assay of the launch script should agree with
assert ">> Genomes of the features: ['mm10']" in out.stdout, out.stdout
assert f">> Chemistry: {CHEMISTRY}" in out.stdout, out.stdout

sdata = sd.read_zarr(output)
print(sdata, flush=True)

print(">> The store has the elements of the spec", flush=True)
names = {name for _, name, _ in sdata.gen_elements()}
assert names == {"he_image", "spots", "table"}, names

print(">> attrs hold the dataset metadata, where each item comes from and the scale", flush=True)
fields = [key for key, field in dataset_metadata.FIELDS.items() if field.argument]
micrometers_per_unit = sdata.attrs["micrometers_per_unit"]
assert sdata.attrs == {
  **{key: PAR[key] for key in fields if key in PAR},
  "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
  **{f"dataset_{column}": PAR[column] for column in dataset_metadata.CONSTANT_COLUMNS},
  **{key: PAR[key] for key in ["counts_source", "counts_source_description"]},
  **{key: PAR[key] for key in ["he_image_source", "he_image_source_description"]},
  "positions_source": "vendor",
  "positions_source_description": TAKEN,
  "micrometers_per_unit": micrometers_per_unit,
  "ground_truth_level": "none",
}, sdata.attrs
# the positions are whole pixels, so the grid is measured up to their rounding
assert abs(micrometers_per_unit - MICROMETERS_PER_PIXEL) < 0.01, micrometers_per_unit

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
assert (table.layers["counts"] != gene_counts).nnz == 0
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var["feature_id"]) == gene_ids
assert dict(table.uns) == {
  "spaceranger_version": VERSION,
  "chemistry_description": CHEMISTRY,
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
spots = sdata.shapes["spots"]
assert list(spots.index) == list(table.obs["spot_id"])
assert np.allclose(spots["radius"], SCALEFACTORS["spot_diameter_fullres"] / 2)

print(">> obsm['spatial'] holds the spot centres in global, which are the full-resolution pixels", flush=True)
centres = spatialdata_utils.coords_to_global(spots, np.c_[spots.geometry.x, spots.geometry.y])
assert table.obsm["spatial"].dtype == np.float64, table.obsm["spatial"].dtype
assert np.array_equal(table.obsm["spatial"], centres)
expected = positions.set_index("barcode").loc[barcodes, ["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
assert np.allclose(centres, expected)

print(">> The image is the high-resolution image, scaled to the full resolution", flush=True)
he_image = sdata.images["he_image"]
assert np.array_equal(np.asarray(he_image.data), image.transpose(2, 0, 1))
assert np.allclose(affine(he_image), np.diag([1 / SCALEFACTORS["tissue_hires_scalef"]] * 2 + [1]))

print(">> Neighbouring spots are 100 µm apart, and spots are 65 µm wide on a slide without CytAssist", flush=True)
grid = {(row, col): i for i, (row, col) in enumerate(zip(table.obs["array_row"], table.obs["array_col"]))}
for d_row, d_col in NEIGHBOURS:
  pairs = np.array([
    (i, grid[(row + d_row, col + d_col)]) for (row, col), i in grid.items() if (row + d_row, col + d_col) in grid
  ])
  measured = np.linalg.norm(centres[pairs[:, 0]] - centres[pairs[:, 1]], axis=1).mean() * micrometers_per_unit
  assert abs(measured - SPOT_DISTANCE) < 1, measured
diameter = 2 * spots["radius"].iloc[0] * micrometers_per_unit
assert abs(diameter - 65) < 0.5, diameter

print(">> There is no ground truth, with spots as observations", flush=True)
spatialdata_utils.check_store(sdata, "The store is inconsistent:")
flags = spatial_ground_truth.flags(spatialdata_utils.inventory(sdata))
assert flags == {
  "has_cell_types": False,
  "has_cell_type_ontology": False,
  "has_cell_segmentation": False,
  "has_nucleus_segmentation": False,
  "has_transcripts": False,
  "has_transcript_assignment": False,
  "has_spatial_domains": False,
  "has_he_image": True,
  "has_morphology_image": False,
  "ground_truth": [],
  "observation_unit": "spot",
  "ground_truth_level": "none",
}, flags

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})

print(">> The positions of Space Ranger before 2.0, from a directory, give the same store", flush=True)
v1_dir = write_spatial(temp_dir / "v1" / "spatial", positions, image, v1=True)
again = temp_dir / "again.spatialdata.zarr"
out = run(*loader_args(expression, v1_dir, again))
assert out.returncode == 0, out.stdout + out.stderr
files_out, files_again = spatialdata_test_data.files(output), spatialdata_test_data.files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> A disease is stored as constant columns of obs only when given, and not in the attrs", flush=True)
DISEASE = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
assert not set(DISEASE) & set(table.obs.columns), table.obs.columns
with_disease = temp_dir / "disease.spatialdata.zarr"
out = run(*loader_args(expression, spatial, with_disease, **DISEASE))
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
    "disease and disease_ontology_term_id are only given together", expression, spatial, **{key: DISEASE[key]}
  )
  assert ">> Reading" not in out.stdout, out.stdout

print(">> The filters remove spots and genes from the table and spots from the spots element", flush=True)
filtered = temp_dir / "filtered.spatialdata.zarr"
out = run(*loader_args(expression, spatial, filtered, **FILTERS, remove_mitochondrial="true"))
assert out.returncode == 0, out.stdout + out.stderr
sdata_filtered = sd.read_zarr(filtered)
table_filtered = sdata_filtered.tables["table"]
keep_spots, keep_genes = expected_filtering(gene_counts, symbols)
assert 0 < keep_spots.sum() < len(barcodes), keep_spots.sum()
assert 0 < keep_genes.sum() < len(gene_ids), keep_genes.sum()
assert list(table_filtered.obs_names) == list(np.asarray(barcodes)[keep_spots])
assert list(table_filtered.var_names) == list(np.asarray(gene_ids)[keep_genes])
assert not table_filtered.var["feature_name"].str.startswith(spatialdata_utils.MITOCHONDRIAL_PREFIXES).any()
assert (table_filtered.layers["counts"] != gene_counts[keep_spots][:, keep_genes]).nnz == 0
spots_filtered = sdata_filtered.shapes["spots"]
assert list(spots_filtered.index) == list(table_filtered.obs["spot_id"])
assert list(spots_filtered.index) == list(spots.index[keep_spots])
assert np.array_equal(table_filtered.obsm["spatial"], table[keep_spots].obsm["spatial"])
spatialdata_utils.check_store(sdata_filtered, "The store is inconsistent:")

print(">> Filters that remove every spot or every gene fail", flush=True)
for key, removed in [("spot_filter_min_counts", "spot"), ("gene_filter_min_counts", "gene")]:
  assert_fails(f"The filters remove every {removed} ({key} = {10**9})", expression, spatial, **{key: 10**9})

print(">> An immunofluorescence image is stored as image, with the source of image", flush=True)
if_par = {
  **{key: value for key, value in PAR.items() if not key.startswith("he_image")},
  "image_source": "author",
  "image_source_description": "Made up for this test, as if stained and imaged by the authors.",
}
stained = temp_dir / "if.spatialdata.zarr"
out = run(*loader_args(expression, spatial, stained, par=if_par, stain="if"))
assert out.returncode == 0, out.stdout + out.stderr
sdata_if = sd.read_zarr(stained)
assert {name for _, name, _ in sdata_if.gen_elements()} == {"image", "spots", "table"}
assert sdata_if.attrs == {
  **{key: value for key, value in sdata.attrs.items() if not key.startswith("he_image")},
  "image_source": if_par["image_source"],
  "image_source_description": if_par["image_source_description"],
}, sdata_if.attrs
flags_if = spatial_ground_truth.flags(spatialdata_utils.inventory(sdata_if))
assert flags_if == {**flags, "has_he_image": False, "has_morphology_image": True}, flags_if
assert np.array_equal(np.asarray(sdata_if.images["image"].data), np.asarray(he_image.data))

print(">> Arguments replace the source of the positions", flush=True)
replaced = temp_dir / "replaced.spatialdata.zarr"
described = "Made up for this test, as if the authors aligned the spots by hand."
out = run(*loader_args(
  expression, spatial, replaced, positions_source="author", positions_source_description=described,
))
assert out.returncode == 0, out.stdout + out.stderr
assert sd.read_zarr(replaced).attrs == {
  **sdata.attrs, "positions_source": "author", "positions_source_description": described,
}, sd.read_zarr(replaced).attrs

print(">> Without a version in the matrix, the sentence of the loader names Space Ranger only", flush=True)
unversioned = temp_dir / "unversioned.h5"
shutil.copy(expression, unversioned)
with h5py.File(unversioned, "a") as f:
  del f.attrs["software_version"]
unversioned_output = temp_dir / "unversioned.spatialdata.zarr"
out = run(*loader_args(unversioned, spatial, unversioned_output))
assert out.returncode == 0, out.stdout + out.stderr
unversioned_sdata = sd.read_zarr(unversioned_output)
assert unversioned_sdata.attrs["positions_source_description"] == TAKEN.replace(" 2.0.0", ""), unversioned_sdata.attrs
assert "spaceranger_version" not in unversioned_sdata.tables["table"].uns

print(">> Every problem with the arguments is listed before anything is read", flush=True)
without_image = {key: value for key, value in PAR.items() if not key.startswith("he_image")}
out = assert_fails(
  "The arguments are invalid:", expression, spatial, par=without_image,
  dataset_license="CC BY", image_source="vendor", positions_source="author", annotation_columns="region",
  **{f"{item}_source": "author" for item in ITEMS},
  **{f"{item}_method": "manual" for item in ITEMS if spatial_ground_truth.ITEMS[item].annotation},
)
assert ">> Reading" not in out.stdout, out.stdout
problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
for expected in [
  "par['dataset_license'] is 'CC BY'",
  "--he_image_source and --he_image_source_description are required: a Visium output has a tissue image, stored as "
  "he_image (--stain he)",
  "--image_source is set, but the image of --stain he is stored as he_image, not image",
  "par['positions_source_description'] is missing",
  "--annotation_columns is set, but this loader keeps no annotated columns",
  *[f"--{item}_source is set, but a Visium output has no {spatial_ground_truth.ITEMS[item].what}" for item in ITEMS],
  "--cell_type_method is set, but a Visium output has no cell type annotations",
  "--spatial_domain_method is set, but a Visium output has no spatial domain annotations",
]:
  assert any(expected in problem for problem in problems), (expected, problems)

print(">> The source of the image of the other stain is refused", flush=True)
out = assert_fails(
  "--he_image_source is set, but the image of --stain if is stored as image, not he_image", expression, spatial,
  par={**if_par, "he_image_source": "vendor"}, stain="if",
)
assert ">> Reading" not in out.stdout, out.stdout

print(">> The source of the counts is required", flush=True)
for key in ["counts_source", "counts_source_description"]:
  out = run(*loader_args(expression, spatial, temp_dir / "none.spatialdata.zarr", par={**PAR, key: None}))
  assert out.returncode != 0
  assert key in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Counts that are not non-negative whole numbers fail", flush=True)
for name, value, message in [
  ("fractional", 0.5, "counts that are not whole numbers"),
  ("negative", -1.0, "negative counts"),
]:
  bad = gene_counts.copy().tolil()
  bad[0, 0] = value
  path = write_h5(temp_dir / name / "filtered_feature_bc_matrix.h5", barcodes, gene_ids, symbols,
                  ["Gene Expression"] * len(gene_ids), bad.tocsr())
  assert_fails(message, path, spatial)

print(">> Features that are not genes fail, before any is stored", flush=True)
with_protein = write_h5(
  temp_dir / "protein" / "filtered_feature_bc_matrix.h5", barcodes, all_ids, all_symbols, feature_types, all_counts,
)
out = assert_fails(
  "The feature-barcode matrix has features that are not 'Gene Expression': 1 'Antibody Capture'", with_protein, spatial,
)
assert ">> Making the spots" not in out.stdout, out.stdout

print(">> A key of the reader's table that the loader does not account for fails", flush=True)
extra_tag = temp_dir / "extra_tag" / "filtered_feature_bc_matrix.h5"
extra_tag.parent.mkdir(parents=True)
shutil.copy(expression, extra_tag)
with h5py.File(extra_tag, "a") as f:
  features = f["matrix/features"]
  features.create_dataset("probe_region", data=np.array(["spliced"] * len(gene_ids), dtype="S"))
  del features["_all_tag_keys"]
  features.create_dataset("_all_tag_keys", data=np.array([b"genome", b"probe_region"]))
assert_fails("var['probe_region'] of the source is neither kept nor dropped", extra_tag, spatial)

print(">> A tarball with a member outside the extraction directory fails", flush=True)
for i, name in enumerate(["../escaped.txt", "spatial/../../escaped.txt", "/escaped.txt"]):
  evil = make_tar(temp_dir / f"evil_{i}.tar.gz", {"spatial/scalefactors_json.json": b"{}", name: b"data"})
  assert_fails(f"'{name}' would be extracted outside the extraction directory", expression, evil)
assert not list(temp_dir.rglob("escaped.txt"))

print(">> A tarball with a link in the place of a file that the loader reads fails", flush=True)
link = tarfile.TarInfo("spatial/tissue_positions.csv")
link.type, link.linkname = tarfile.SYMTYPE, "/etc/passwd"
evil = make_tar(temp_dir / "link.tar.gz", {
  "spatial/scalefactors_json.json": b"{}", "spatial/tissue_hires_image.png": b"png", link.name: link,
})
assert_fails("'spatial/tissue_positions.csv' is not a regular file", expression, evil)

print(">> A tarball without the files the reader reads, or with files in several directories, fails", flush=True)
assert_fails(
  "Expected scalefactors_json.json, tissue_hires_image.png and one of", expression,
  make_tar(temp_dir / "empty.tar.gz", {"readme.txt": b"nothing"}),
)
assert_fails(
  "are in different directories", expression,
  make_tar(temp_dir / "split.tar.gz", {
    "a/scalefactors_json.json": b"{}", "a/tissue_hires_image.png": b"png", "b/tissue_positions.csv": b"",
  }),
)

print(">> A file of the spatial outputs that the loader does not know fails, in a tarball or a directory", flush=True)
unknown_dir = temp_dir / "unknown" / "spatial"
shutil.copytree(spatial_dir, unknown_dir)
(unknown_dir / "new_output.csv").write_text("a,b")
(unknown_dir / "._tissue_hires_image.png").write_bytes(b"macOS metadata")
unknown_tar = temp_dir / "unknown.tar.gz"
with tarfile.open(unknown_tar, "w:gz") as tar:
  tar.add(unknown_dir, "spatial")
for source, path in [(unknown_tar, "spatial/new_output.csv"), (unknown_dir, f"{unknown_dir}/new_output.csv")]:
  out = assert_fails(f"files['{path}'] of the source is neither kept nor dropped", expression, source)
  assert "._tissue_hires_image.png" not in out.stderr, out.stderr
  assert ">> Reading the Space Ranger output" not in out.stdout, out.stdout

print(">> A file that is not a tarball fails", flush=True)
not_a_tarball = temp_dir / "not_a_tarball.txt"
not_a_tarball.write_text("not a tarball")
assert_fails("Expected a Space Ranger spatial tarball or directory", expression, not_a_tarball)

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in temp_dir.iterdir() if path.name.startswith(".visium_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
