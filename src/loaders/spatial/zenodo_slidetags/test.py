import gzip
import io
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
import scipy.io
import scipy.sparse as sp
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/zenodo_slidetags/zenodo_slidetags",
  "config": "target/executable/loaders/spatial/zenodo_slidetags/.config.vsh.yaml",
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
  "dataset_id": "zenodo_slidetags_test",
  "dataset_name": "Slide-tags test",
  "dataset_url": "https://zenodo.org/records/12785822",
  "dataset_reference": ["10.1038/s41586-023-06837-4"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "open",
  "dataset_genome_reference": "GRCh38",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "not_reported",
  "counts_source": "author",
  "counts_source_description": "Made up for this test, as if counted by the authors.",
  "positions_source": "author",
  "positions_source_description": "Made up for this test, as if the authors placed each nucleus.",
  "cell_type_source": "author",
  "cell_type_method": "manual",
  "cell_type_source_description": "Made up for this test. These are not cell types.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "spatial transcriptomics by high-throughput sequencing",
  "assay_ontology_term_id": "EFO:0030005",
  "tissue": "prefrontal cortex",
  "tissue_ontology_term_id": "UBERON:0000451",
}

FLAGS = {
  "has_cell_types": True,
  "has_cell_type_ontology": False,
  "has_cell_segmentation": False,
  "has_nucleus_segmentation": False,
  "has_transcripts": False,
  "has_transcript_assignment": False,
  "has_spatial_domains": False,
  "has_he_image": False,
  "has_morphology_image": False,
  "ground_truth": ["cell_type"],
  "observation_unit": "cell",
  "ground_truth_level": "moderate",
}

# the source has a nucleus per row of spatial.csv, with a position in micrometers and a cell type (one is empty);
# the matrix holds more barcodes than have a position, and a few positions have no barcode in the matrix
CELL_TYPES = ["Excitatory", "Oligo", "Microglia"]
N_GENES = 30
DIRECTORY = "slidetag_test"
APPLE_DOUBLE = b"\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X        \x00\x02"
HEADER = "NAME,X,Y,cell_type\nTYPE,numeric,numeric,group\n"


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(source, output, **extra):
  args = ["--input", source, "--output", output]
  for key, value in {**PAR, **extra}.items():
    if value is None:
      continue
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return args


def assert_fails(message, source, **extra):
  """The loader fails with `message`, and does not write a store."""
  output = temp_dir / "fails.spatialdata.zarr"
  out = run(*loader_args(source, output, **extra))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr
  assert not output.exists()
  return out


def gz(data):
  return gzip.compress(data, mtime=0)


def make_source(seed=0):
  """Barcodes, gene ids and symbols, barcodes x genes counts and a positions table as the source has them."""
  rng = np.random.default_rng(seed)
  barcodes = sorted({"".join(rng.choice(list("ACGT"), 16)) + "-1" for _ in range(70)})
  assert len(barcodes) == 70
  # 65 barcodes in the matrix, 65 positions, 60 nuclei with both
  in_matrix, with_position = barcodes[:65], barcodes[5:]
  gene_ids = [f"ENSG{i:011d}" for i in range(1, N_GENES + 1)]
  symbols = [f"GENE{i}" for i in range(1, N_GENES + 1)]
  symbols[7] = symbols[6]
  symbols[-2:] = ["MT-CO1", "MT-ND1"]
  # cells and genes with different depths, so that the filters keep some of each
  depth = np.outer(rng.uniform(0.2, 3, len(in_matrix)), rng.uniform(0.05, 2, N_GENES))
  counts = sp.csr_matrix(rng.poisson(depth))
  order = rng.permutation(len(with_position))
  positions = {
    "barcode": [with_position[i] for i in order],
    "x": [float(value) for value in rng.uniform(0, 10, len(order))],
    "y": [float(value) for value in rng.uniform(100, 110, len(order))],
    "cell_type": [CELL_TYPES[i % len(CELL_TYPES)] for i in range(len(order))],
  }
  # one nucleus with both counts and a position has no cell type
  positions["cell_type"][positions["barcode"].index(in_matrix[10])] = ""
  return in_matrix, gene_ids, symbols, counts, positions


def mtx(counts, field="integer"):
  matrix = io.BytesIO()
  scipy.io.mmwrite(matrix, counts.T.tocoo(), field=field)
  return gz(matrix.getvalue())


def source_files(in_matrix, gene_ids, symbols, counts, positions, header=HEADER, extra_column=None):
  """The files of the source: the 10x matrix files and spatial.csv with its two header rows."""
  rows = zip(positions["barcode"], positions["x"], positions["y"], positions["cell_type"])
  return {
    "spatial.csv": (
      header + "".join(
        f"{barcode},{x!r},{y!r},{cell_type}{'' if extra_column is None else ',' + extra_column}\n"
        for barcode, x, y, cell_type in rows
      )
    ).encode(),
    "features.tsv.gz": gz("".join(f"{i}\t{s}\tGene Expression\n" for i, s in zip(gene_ids, symbols)).encode()),
    "barcodes.tsv.gz": gz("".join(f"{barcode}\n" for barcode in in_matrix).encode()),
    "matrix.mtx.gz": mtx(counts),
  }


def make_tarball(path, members, raw=None):
  """A tarball with a directory of `members`, each preceded by a macOS AppleDouble member as in the source, and the
  `raw` members as they are named."""
  entries = [
    (f"{DIRECTORY}/{prefix}{name}", content)
    for name, data in members.items()
    for prefix, content in [("._", APPLE_DOUBLE), ("", data)]
  ]
  with tarfile.open(path, "w:gz") as tf:
    info = tarfile.TarInfo(DIRECTORY)
    info.type = tarfile.DIRTYPE
    tf.addfile(info)
    for name, content in [*entries, *(raw or {}).items()]:
      info = tarfile.TarInfo(name)
      info.size = len(content)
      tf.addfile(info, io.BytesIO(content))
  return path


def expected_filtering(counts, symbols, filters):
  """The nuclei and genes the filters keep, applied one after the other as the loader does."""
  n_counts = lambda matrix, axis: np.asarray(matrix.sum(axis=axis)).ravel()
  n_nonzero = lambda matrix, axis: np.asarray((matrix > 0).sum(axis=axis)).ravel()
  cells = n_counts(counts, 1) >= filters["spot_filter_min_counts"]
  cells[cells] = n_nonzero(counts[cells], 1) >= filters["spot_filter_min_genes"]
  genes = n_counts(counts[cells], 0) >= filters["gene_filter_min_counts"]
  genes[genes] = n_nonzero(counts[cells][:, genes], 0) >= filters["gene_filter_min_spots"]
  genes &= ~np.array([symbol.startswith(spatialdata_utils.MITOCHONDRIAL_PREFIXES) for symbol in symbols])
  return cells, genes


print(">> Making a source tarball", flush=True)
source = make_source()
in_matrix, gene_ids, symbols, counts, positions = source
members = source_files(*source)
tarball = make_tarball(temp_dir / "slidetag_test.tar.gz", members, raw={"._slidetag_test": APPLE_DOUBLE})
position_of = {
  barcode: (x, y, cell_type)
  for barcode, x, y, cell_type in zip(positions["barcode"], positions["x"], positions["y"], positions["cell_type"])
}
kept = [barcode for barcode in in_matrix if barcode in position_of]
keep = np.isin(in_matrix, kept)
assert len(kept) == 60

print(">> Running the loader on the tarball", flush=True)
output = temp_dir / "output.spatialdata.zarr"
out = run(*loader_args(tarball, output))
print(out.stdout, out.stderr, flush=True)
assert out.returncode == 0, out.stdout + out.stderr

print(">> The loader accounts for every file of the source and extracts only the files it reads", flush=True)
for name in members:
  assert f"     {DIRECTORY}/{name}: read, " in out.stdout, (name, out.stdout)
  assert f"     {DIRECTORY}/._{name}: left out, macOS AppleDouble" in out.stdout, (name, out.stdout)
assert "     ._slidetag_test: left out, macOS AppleDouble" in out.stdout, out.stdout
assert ">> The source has 9 files:" in out.stdout, out.stdout
assert ">> Extracting 4 of 10 archive members" in out.stdout, out.stdout
assert ">> 65 barcodes in the matrix, 65 positions, 60 nuclei with both" in out.stdout, out.stdout
assert ">> Features by type: {'Gene Expression': 30}" in out.stdout, out.stdout

sdata = sd.read_zarr(output)
print(sdata, flush=True)

print(">> The store has the elements of the spec", flush=True)
names = {name for _, name, _ in sdata.gen_elements()}
assert names == {"cell_circles", "table"}, names

print(">> attrs hold the dataset metadata, the scale and where each item comes from", flush=True)
fields = [key for key, field in dataset_metadata.FIELDS.items() if field.argument]
assert sdata.attrs == {
  **{key: PAR[key] for key in fields if key in PAR},
  "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
  **{f"dataset_{column}": PAR[column] for column in dataset_metadata.CONSTANT_COLUMNS},
  **{key: PAR[key] for key in ["counts_source", "counts_source_description"]},
  **{key: PAR[key] for key in ["positions_source", "positions_source_description"]},
  **{key: PAR[key] for key in ["cell_type_source", "cell_type_method", "cell_type_source_description"]},
  "micrometers_per_unit": 1.0,
  "ground_truth_level": "moderate",
}, sdata.attrs

print(">> Every element is in global only, by the identity", flush=True)
assert list(sdata.coordinate_systems) == ["global"], sdata.coordinate_systems
circles = sdata.shapes["cell_circles"]
assert list(get_transformation(circles, get_all=True)) == ["global"]
assert np.array_equal(
  get_transformation(circles, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y")), np.eye(3)
)

print(">> The table has the integer counts of the nuclei with both counts and a position", flush=True)
table = sdata.tables["table"]
assert list(table.obs_names) == kept
assert list(table.var_names) == gene_ids
assert table.X is None
assert list(table.layers) == ["counts"]
assert np.issubdtype(table.layers["counts"].dtype, np.integer), table.layers["counts"].dtype
assert (table.layers["counts"] != counts[keep]).nnz == 0
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var["feature_id"]) == gene_ids
assert dict(table.uns) == {
  "spatialdata_attrs": {"region": "cell_circles", "region_key": "region", "instance_key": "cell_id"},
}, table.uns

print(">> Gene symbols are kept as they are, also when they are not unique", flush=True)
assert list(table.var["feature_name"]) == symbols
assert table.var["feature_name"].duplicated().sum() == 1

print(">> obs has the cell types as they are, and the ontology terms", flush=True)
assert list(table.obs.columns) == [
  "cell_type",
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
  "region", "cell_id",
], table.obs.columns
assert table.obs["cell_type"].dtype == "category", table.obs["cell_type"].dtype
expected_types = [position_of[barcode][2] or None for barcode in kept]
assert table.obs["cell_type"].astype(object).where(table.obs["cell_type"].notna(), None).tolist() == expected_types
assert table.obs["cell_type"].isna().sum() == 1
assert set(table.obs["cell_type"].cat.categories) == set(CELL_TYPES)
for key in ["organism", "assay", "tissue"]:
  for column in [key, f"{key}_ontology_term_id"]:
    assert set(table.obs[column]) == {PAR[column]}, (column, set(table.obs[column]))

print(">> The table annotates the circles, one to one and in the same order", flush=True)
assert list(circles.index) == list(table.obs["cell_id"]) == kept
assert np.allclose(circles["radius"], 5.0)

print(">> obsm['spatial'] holds (x, y) in micrometers, the circle centres", flush=True)
spatial = table.obsm["spatial"]
assert spatial.dtype == np.float64, spatial.dtype
assert np.array_equal(spatial, [position_of[barcode][:2] for barcode in kept])
assert np.array_equal(spatial, np.c_[circles.geometry.x, circles.geometry.y])

print(">> The nuclei are the observations, placed without a segmentation; the cell types are ground truth", flush=True)
inventory = spatialdata_utils.inventory(sdata)
assert spatial_ground_truth.check(inventory) == []
assert spatial_ground_truth.present_items(inventory) == ["positions", "counts", "cell_type"]
flags = spatial_ground_truth.flags(inventory)
assert flags == FLAGS, flags

print(">> The output matches the raw spatial format", flush=True)
with open(meta["config"]) as f:
  config = yaml.safe_load(f)
arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
check_format({**arg, "clean_name": "output", "value": str(output)})

print(">> Loading twice gives identical stores", flush=True)
files_out = spatialdata_test_data.files(output)
again = temp_dir / "again.spatialdata.zarr"
out = run(*loader_args(tarball, again))
assert out.returncode == 0, out.stdout + out.stderr
files_again = spatialdata_test_data.files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> A disease is stored as constant columns of obs only when given, and not in the attrs", flush=True)
DISEASE = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
assert not set(DISEASE) & set(table.obs.columns), table.obs.columns
with_disease = temp_dir / "disease.spatialdata.zarr"
out = run(*loader_args(tarball, with_disease, **DISEASE))
assert out.returncode == 0, out.stdout + out.stderr
disease_sdata = sd.read_zarr(with_disease)
disease_obs = disease_sdata.tables["table"].obs
assert [column for column in disease_obs.columns if column not in table.obs.columns] == list(DISEASE)
for key, value in DISEASE.items():
  assert disease_obs[key].dtype == "category" and set(disease_obs[key]) == {value}, (key, set(disease_obs[key]))
assert disease_sdata.attrs == sdata.attrs, disease_sdata.attrs

print(">> A disease without its ontology term, or the other way round, fails before reading", flush=True)
for key in DISEASE:
  out = assert_fails("disease and disease_ontology_term_id are only given together", tarball, **{key: DISEASE[key]})
  assert ">> Reading" not in out.stdout, out.stdout

print(">> An extracted directory gives the same store, and a different radius", flush=True)
extracted_dir = temp_dir / "extracted"
with tarfile.open(tarball) as tf:
  tf.extractall(extracted_dir, filter="data")
assert (extracted_dir / DIRECTORY / "._spatial.csv").exists()
from_dir = temp_dir / "from_dir.spatialdata.zarr"
out = run(*loader_args(extracted_dir, from_dir))
assert out.returncode == 0, out.stdout + out.stderr
assert spatialdata_test_data.files(from_dir) == files_out
wider = temp_dir / "wider.spatialdata.zarr"
out = run(*loader_args(extracted_dir, wider, radius=7.5))
assert out.returncode == 0, out.stdout + out.stderr
assert np.allclose(sd.read_zarr(wider).shapes["cell_circles"]["radius"], 7.5)

print(">> Cell types that nobody verified are no ground truth", flush=True)
unverified = temp_dir / "unverified.spatialdata.zarr"
out = run(*loader_args(tarball, unverified, cell_type_method="unknown"))
assert out.returncode == 0, out.stdout + out.stderr
unverified_sdata = sd.read_zarr(unverified)
assert unverified_sdata.attrs == {**sdata.attrs, "cell_type_method": "unknown", "ground_truth_level": "none"}
assert spatial_ground_truth.flags(spatialdata_utils.inventory(unverified_sdata)) == {
  **FLAGS, "ground_truth": [], "ground_truth_level": "none",
}

print(">> Whole counts in a matrix of real values are counts", flush=True)
real = make_tarball(temp_dir / "real.tar.gz", {**members, "matrix.mtx.gz": mtx(counts.astype(float), "real")})
real_output = temp_dir / "real.spatialdata.zarr"
out = run(*loader_args(real, real_output))
assert out.returncode == 0, out.stdout + out.stderr
real_counts = sd.read_zarr(real_output).tables["table"].layers["counts"]
assert np.issubdtype(real_counts.dtype, np.integer) and (real_counts != counts[keep]).nnz == 0

print(">> The filters remove nuclei and genes from the table and nuclei from the circles", flush=True)
quantile = lambda matrix, axis, q: int(np.quantile(np.asarray(matrix.sum(axis=axis)).ravel(), q))
filters = {
  "spot_filter_min_counts": quantile(counts[keep], 1, 0.2),
  "spot_filter_min_genes": quantile(counts[keep] > 0, 1, 0.1),
  "gene_filter_min_counts": quantile(counts[keep], 0, 0.2),
  "gene_filter_min_spots": quantile(counts[keep] > 0, 0, 0.2),
}
filtered = temp_dir / "filtered.spatialdata.zarr"
out = run(*loader_args(tarball, filtered, **filters, remove_mitochondrial="true"))
assert out.returncode == 0, out.stdout + out.stderr
sdata_filtered = sd.read_zarr(filtered)
table_filtered = sdata_filtered.tables["table"]
keep_cells, keep_genes = expected_filtering(counts[keep], symbols, filters)
assert 0 < keep_cells.sum() < len(kept), keep_cells.sum()
assert 0 < keep_genes.sum() < N_GENES - 2, keep_genes.sum()
assert list(table_filtered.obs_names) == list(np.asarray(kept)[keep_cells])
assert list(table_filtered.var_names) == list(np.asarray(gene_ids)[keep_genes])
assert not table_filtered.var["feature_name"].str.startswith(spatialdata_utils.MITOCHONDRIAL_PREFIXES).any()
assert (table_filtered.layers["counts"] != counts[keep][keep_cells][:, keep_genes]).nnz == 0
circles_filtered = sdata_filtered.shapes["cell_circles"]
assert list(circles_filtered.index) == list(table_filtered.obs["cell_id"]) == list(table_filtered.obs_names)
assert np.array_equal(table_filtered.obsm["spatial"], spatial[keep_cells])
spatialdata_utils.check_store(sdata_filtered, "The store is inconsistent:")

print(">> Filters that remove every nucleus or every gene fail", flush=True)
for key, removed in [("spot_filter_min_counts", "nucleus"), ("gene_filter_min_counts", "gene")]:
  assert_fails(f"The filters remove every {removed} ({key} = {10**9})", tarball, **{key: 10**9})

print(">> Values that are not counts fail", flush=True)
for name, values in [("half", 0.5), ("negative", -1.0), ("nan", np.nan)]:
  bad = counts.astype(float).tolil()
  bad[3, 4] = values
  path = make_tarball(temp_dir / f"{name}.tar.gz", {**members, "matrix.mtx.gz": mtx(bad.tocsr(), "real")})
  assert_fails("that are not counts (non-negative whole numbers)", path)

print(">> A file that the loader neither reads nor knowingly leaves out fails, and is named", flush=True)
unknown = make_tarball(temp_dir / "unknown.tar.gz", members, raw={f"{DIRECTORY}/raw/positions_all.csv": b"a,b\n"})
assert_fails(f"files['{DIRECTORY}/raw/positions_all.csv'] of the source is neither kept nor dropped", unknown)

print(">> A column that the loader neither reads nor knowingly leaves out fails, and is named", flush=True)
header = "NAME,X,Y,cell_type,subtype\nTYPE,numeric,numeric,group,group\n"
column = make_tarball(temp_dir / "column.tar.gz", source_files(*source, header=header, extra_column="L2/3"))
assert_fails("spatial.csv['subtype'] of the source is neither kept nor dropped", column)
four = {**members, "barcodes.tsv.gz": gz("".join(f"{barcode}\tx\n" for barcode in in_matrix).encode())}
assert_fails(
  "barcodes.tsv.gz['2'] of the source is neither kept nor dropped", make_tarball(temp_dir / "two_columns.tar.gz", four)
)

print(">> Features that are not genes fail", flush=True)
features = "".join(
  f"{i}\t{s}\t{'Antibody Capture' if n == 0 else 'Gene Expression'}\n"
  for n, (i, s) in enumerate(zip(gene_ids, symbols))
)
antibodies = make_tarball(temp_dir / "antibodies.tar.gz", {**members, "features.tsv.gz": gz(features.encode())})
assert_fails("Expected only 'Gene Expression' features", antibodies)

print(">> spatial.csv without its header rows or with other types fails", flush=True)
for name, header in [
  ("one_header", "NAME,X,Y,cell_type\n"), ("types", "NAME,X,Y,cell_type\nTYPE,group,numeric,group\n"),
]:
  path = make_tarball(temp_dir / f"{name}.tar.gz", source_files(*source, header=header))
  assert_fails("spatial.csv", path)

print(">> A source whose positions match no barcode of the matrix fails", flush=True)
unmatched = make_tarball(temp_dir / "unmatched.tar.gz", source_files(
  in_matrix[:5], gene_ids, symbols, counts[:5], {key: values[-5:] for key, values in positions.items()},
))
assert_fails("No barcode of the matrix has a position", unmatched)

print(">> Arguments for items a Slide-tags dataset never has, and other problems, fail before reading", flush=True)
out = assert_fails(
  "The arguments are invalid:", tarball,
  he_image_source="vendor", nucleus_segmentation_method="manual", batch_source="author", spatial_domain_source="author",
  annotation_columns="subtype", annotation_columns_source="author", annotation_columns_method="manual",
  annotation_columns_source_description="Subtypes.", radius=0, dataset_license="CC BY",
)
assert ">> Reading" not in out.stdout, out.stdout
problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
for expected in [
  "--he_image_source is set, but a Slide-tags dataset has no H&E image (`he_image`)",
  "--nucleus_segmentation_method is set, but a Slide-tags dataset has no nucleus segmentation",
  "--batch_source is set, but a Slide-tags dataset has no batch labels",
  "--spatial_domain_source is set, but a Slide-tags dataset has no spatial domain annotations",
  "--annotation_columns is set, but a Slide-tags dataset has no annotation besides cell_type: subtype",
  "--radius must be positive, got 0.0",
  "par['dataset_license'] is 'CC BY'",
]:
  assert any(expected in problem for problem in problems), (expected, problems)

print(">> Who made the positions and the cell types, and how, is required", flush=True)
for item, keys in [
  ("positions", ["positions_source", "positions_source_description"]),
  ("cell_type", ["cell_type_source", "cell_type_method", "cell_type_source_description"]),
]:
  out = assert_fails("are required: a Slide-tags dataset has", tarball, **dict.fromkeys(keys))
  assert ">> Reading" not in out.stdout, out.stdout
out = assert_fails("par['positions_source_description'] is missing", tarball, positions_source_description=None)
assert ">> Reading" not in out.stdout, out.stdout

print(">> A tarball with a member outside the extraction directory fails", flush=True)
# the loader extracts into a directory two levels below the output's directory
evil_dir = temp_dir / "evil"
evil_dir.mkdir()
sources = {name: data for name, data in members.items() if name != "spatial.csv"}
evil = make_tarball(temp_dir / "evil.tar.gz", sources, raw={"../../spatial.csv": members["spatial.csv"]})
out = run(*loader_args(evil, evil_dir / "evil.spatialdata.zarr"))
assert out.returncode != 0
assert "outside the extraction directory" in out.stderr, out.stdout + out.stderr
assert not (evil_dir / "spatial.csv").exists()

print(">> A link in the place of a file that the loader reads fails", flush=True)
linked = temp_dir / "link.tar.gz"
make_tarball(linked, sources)
with tarfile.open(linked, "r:gz") as tf:
  entries = [(info, tf.extractfile(info).read() if info.isfile() else None) for info in tf.getmembers()]
with tarfile.open(linked, "w:gz") as tf:
  for info, data in entries:
    tf.addfile(info, None if data is None else io.BytesIO(data))
  link = tarfile.TarInfo(f"{DIRECTORY}/spatial.csv")
  link.type, link.linkname = tarfile.SYMTYPE, "barcodes.tsv.gz"
  tf.addfile(link)
assert_fails(f"Archive member '{DIRECTORY}/spatial.csv' is not a regular file", linked)

print(">> A file that is not a tarball fails", flush=True)
not_a_tarball = temp_dir / "not_a_tarball.txt"
not_a_tarball.write_text("not a tarball")
assert_fails("Expected a Slide-tags tarball or directory", not_a_tarball)

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in [*temp_dir.iterdir(), *evil_dir.iterdir()] if path.name.startswith(".slidetags_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
