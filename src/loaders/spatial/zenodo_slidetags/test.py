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
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

PAR = {
  "dataset_id": "zenodo_slidetags_test",
  "dataset_name": "Slide-tags test",
  "dataset_url": "https://www.nature.com/articles/s41586-023-06837-4",
  "dataset_reference": ["foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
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
  "observation_unit": "cell",
  "ground_truth_level": "moderate",
}

# the source has a nucleus per row of spatial.csv, with a position in micrometers and the author cell type; the
# matrix holds more barcodes than have a position, and a few positions have no barcode in the matrix
CELL_TYPES = ["Excitatory", "Oligo", "Microglia"]
N_GENES = 30
DIRECTORY = "slidetag_test"
APPLE_DOUBLE = b"\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X        \x00\x02"


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(source, output, **extra):
  args = ["--input", source, "--output", output]
  for key, value in {**PAR, **extra}.items():
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return args


def files(path):
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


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
  return in_matrix, gene_ids, symbols, counts, positions


def source_files(in_matrix, gene_ids, symbols, counts, positions):
  """The files of the source: the 10x matrix files and spatial.csv with its two header rows."""
  matrix = io.BytesIO()
  scipy.io.mmwrite(matrix, counts.T.tocoo(), field="integer")
  rows = zip(positions["barcode"], positions["x"], positions["y"], positions["cell_type"])
  return {
    "spatial.csv": (
      "NAME,X,Y,cell_type\nTYPE,numeric,numeric,group\n"
      + "".join(f"{barcode},{x!r},{y!r},{cell_type}\n" for barcode, x, y, cell_type in rows)
    ).encode(),
    "features.tsv.gz": gz("".join(f"{i}\t{s}\tGene Expression\n" for i, s in zip(gene_ids, symbols)).encode()),
    "barcodes.tsv.gz": gz("".join(f"{barcode}\n" for barcode in in_matrix).encode()),
    "matrix.mtx.gz": gz(matrix.getvalue()),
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
in_matrix, gene_ids, symbols, counts, positions = make_source()
members = source_files(in_matrix, gene_ids, symbols, counts, positions)
tarball = temp_dir / "slidetag_test.tar.gz"
make_tarball(tarball, members)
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

print(">> The loader extracts only the files it reads and logs what it keeps", flush=True)
extracted = [line.strip() for line in out.stdout.splitlines() if line.startswith(f"     {DIRECTORY}/")]
assert sorted(extracted) == sorted(f"{DIRECTORY}/{name}" for name in members), extracted
assert ">> 65 barcodes in the matrix, 65 positions, 60 nuclei with both" in out.stdout, out.stdout

sdata = sd.read_zarr(output)
print(sdata, flush=True)

print(">> The store has the elements of the spec", flush=True)
names = {name for _, name, _ in sdata.gen_elements()}
assert names == {"cell_circles", "table"}, names

print(">> attrs hold the dataset metadata, the scale and the cell type provenance", flush=True)
assert set(sdata.attrs) == {*spatialdata_utils.DATASET_KEYS, "micrometers_per_unit", "cell_type_source"}, sdata.attrs
assert all(sdata.attrs[key] == PAR[key] for key in spatialdata_utils.DATASET_KEYS), sdata.attrs
assert sdata.attrs["micrometers_per_unit"] == 1.0, sdata.attrs
assert sdata.attrs["cell_type_source"] == "author", sdata.attrs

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
assert table.var["feature_id"].is_unique
assert dict(table.uns) == {
  "spatialdata_attrs": {"region": "cell_circles", "region_key": "region", "instance_key": "cell_id"},
}, table.uns

print(">> Gene symbols are kept as they are, also when they are not unique", flush=True)
assert list(table.var["feature_name"]) == symbols
assert table.var["feature_name"].duplicated().sum() == 1

print(">> obs has the author cell types and the ontology terms", flush=True)
assert list(table.obs.columns) == [
  "cell_type",
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
  "region", "cell_id",
], table.obs.columns
assert table.obs["cell_type"].dtype == "category", table.obs["cell_type"].dtype
assert list(table.obs["cell_type"]) == [position_of[barcode][2] for barcode in kept]
assert set(table.obs["cell_type"]) == set(CELL_TYPES)
for key in ["organism", "assay", "tissue"]:
  for column in [key, f"{key}_ontology_term_id"]:
    assert set(table.obs[column]) == {PAR[column]}, (column, set(table.obs[column]))

print(">> The table annotates the circles, one to one and in the same order", flush=True)
assert list(circles.index) == list(table.obs["cell_id"]) == kept
assert np.allclose(circles["radius"], 5.0)

print(">> obsm['spatial'] holds (x, y) in micrometers, the circle centres", flush=True)
spatial = table.obsm["spatial"]
assert spatial.dtype == np.float64, spatial.dtype
assert ((spatial[:, 0] >= 0) & (spatial[:, 0] <= 10)).all(), spatial[:, 0]
assert ((spatial[:, 1] >= 100) & (spatial[:, 1] <= 110)).all(), spatial[:, 1]
assert np.array_equal(spatial, [position_of[barcode][:2] for barcode in kept])
assert np.array_equal(spatial, np.c_[circles.geometry.x, circles.geometry.y])

print(">> The ground truth is moderate, with cells as observations", flush=True)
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
out = run(*loader_args(tarball, again))
assert out.returncode == 0, out.stdout + out.stderr
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> An extracted directory gives the same store, and a different radius", flush=True)
extracted_dir = temp_dir / "extracted"
with tarfile.open(tarball) as tf:
  tf.extractall(extracted_dir, filter="data")
assert (extracted_dir / DIRECTORY / "._spatial.csv").exists()
from_dir = temp_dir / "from_dir.spatialdata.zarr"
out = run(*loader_args(extracted_dir, from_dir))
assert out.returncode == 0, out.stdout + out.stderr
assert files(from_dir) == files_out
wider = temp_dir / "wider.spatialdata.zarr"
out = run(*loader_args(extracted_dir, wider, radius=7.5))
assert out.returncode == 0, out.stdout + out.stderr
assert np.allclose(sd.read_zarr(wider).shapes["cell_circles"]["radius"], 7.5)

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
print(out.stdout, out.stderr, flush=True)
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
assert np.array_equal(table_filtered.obsm["spatial"], np.c_[circles_filtered.geometry.x, circles_filtered.geometry.y])
assert list(table_filtered.obs["cell_type"]) == list(table.obs["cell_type"][keep_cells])
assert spatial_ground_truth.check(spatialdata_utils.inventory(sdata_filtered)) == []

print(">> Filters that remove every nucleus or every gene fail", flush=True)
for key, removed in [("spot_filter_min_counts", "nucleus"), ("gene_filter_min_counts", "gene")]:
  out = run(*loader_args(tarball, temp_dir / "none.spatialdata.zarr", **{key: 10**9}))
  assert out.returncode != 0
  assert f"The filters remove every {removed} ({key} = {10**9})" in out.stderr, out.stdout + out.stderr

print(">> A source whose positions match no barcode of the matrix fails", flush=True)
unmatched = temp_dir / "unmatched.tar.gz"
make_tarball(unmatched, source_files(
  in_matrix[:5], gene_ids, symbols, counts[:5], {key: values[-5:] for key, values in positions.items()},
))
out = run(*loader_args(unmatched, temp_dir / "unmatched.spatialdata.zarr"))
assert out.returncode != 0
assert "No barcode of the matrix has a position" in out.stderr, out.stdout + out.stderr

print(">> A tarball with a member outside the extraction directory fails", flush=True)
# the loader extracts into a directory two levels below the output's directory
evil_dir = temp_dir / "evil"
evil_dir.mkdir()
evil = temp_dir / "evil.tar.gz"
sources = {name: data for name, data in members.items() if name != "spatial.csv"}
make_tarball(evil, sources, raw={"../../spatial.csv": members["spatial.csv"]})
out = run(*loader_args(evil, evil_dir / "evil.spatialdata.zarr"))
assert out.returncode != 0
assert "outside the extraction directory" in out.stderr, out.stdout + out.stderr
assert not (evil_dir / "spatial.csv").exists()

print(">> A file that is not a tarball fails", flush=True)
not_a_tarball = temp_dir / "not_a_tarball.txt"
not_a_tarball.write_text("not a tarball")
out = run(*loader_args(not_a_tarball, temp_dir / "not_a_tarball.spatialdata.zarr"))
assert out.returncode != 0
assert "Expected a Slide-tags tarball or directory" in out.stderr, out.stdout + out.stderr

print(">> The extracted files are removed, also after a failure", flush=True)
leftovers = [path.name for path in [*temp_dir.iterdir(), *evil_dir.iterdir()] if path.name.startswith(".slidetags_")]
assert leftovers == [], leftovers

print(">> All tests passed", flush=True)
