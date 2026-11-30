import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.transformations import get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/zenodo/zenodo",
  "config": "target/executable/loaders/spatial/zenodo/.config.vsh.yaml",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

PAR = {
  "dataset_id": "zenodo_test",
  "dataset_name": "Zenodo test",
  "dataset_url": "https://zenodo.org/records/12785822",
  "dataset_reference": ["foo2000bar"],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "seqFISH",
  "assay_ontology_term_id": "EFO:0008991",
  "tissue": "embryo",
  "tissue_ontology_term_id": "UBERON:0000922",
}

FLAGS = {
  "has_cell_types": False,
  "has_cell_type_ontology": False,
  "has_cell_segmentation": False,
  "has_nucleus_segmentation": False,
  "has_transcripts": False,
  "has_transcript_assignment": False,
  "has_spatial_domains": False,
  "has_he_image": False,
  "has_morphology_image": False,
  "observation_unit": "spot",
  "ground_truth_level": "minimal",
}

ONTOLOGY_COLUMNS = [
  "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
]
N_GENES = 25
CELL_TYPES = ["Erythroid", "Gut tube", "Low quality", "Spinal cord"]


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(source, output, **extra):
  args = ["--input", source, "--output", output]
  for key, value in {**PAR, **extra}.items():
    for item in value if isinstance(value, list) else [value]:
      args += [f"--{key}", item]
  return args


def load(source, name, **extra):
  """Run the loader, check that it succeeds and read the store."""
  output = temp_dir / f"{name}.spatialdata.zarr"
  out = run(*loader_args(source, output, **extra))
  print(out.stdout, out.stderr, flush=True)
  assert out.returncode == 0, out.stdout + out.stderr
  return output, sd.read_zarr(output)


def fails(source, message, **extra):
  """Run the loader, check that it fails with `message`."""
  out = run(*loader_args(source, temp_dir / "failed.spatialdata.zarr", **extra))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr


def files(path):
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


def affine(element):
  return get_transformation(element, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))


def centres(shapes):
  return np.c_[shapes.geometry.x, shapes.geometry.y]


def gene_names(rng):
  names = [f"Gene{i}" for i in range(1, N_GENES - 1)] + ["mt-Co1", "mt-Nd1"]
  return list(rng.permutation(names))


def counts_matrix(rng, n_obs):
  """Integer counts with different depths per observation and gene, so that the filters keep some of each."""
  depth = np.outer(rng.uniform(0.2, 3, n_obs), rng.uniform(0.05, 2, N_GENES))
  return rng.poisson(depth)


def make_cells(path, seed=0):
  """A cells file as the seqFISH and MERFISH files are: counts in X stored as floats, coordinates in non-overlapping
  x and y ranges, an author cell type with a value that means no cell type, two more label columns, a computed
  clustering and obs names of two imaging planes."""
  rng = np.random.default_rng(seed)
  n_obs = 60
  names = [f"embryo1_Pos0_cell{i // 2}_z{2 if i % 2 == 0 else 5}" for i in range(n_obs)]
  cell_type = pd.Series([CELL_TYPES[(i // 2) % len(CELL_TYPES)] for i in range(n_obs)], dtype=object)
  cell_type[[4, 9]] = np.nan
  obs = pd.DataFrame({
    "Area": rng.integers(700, 25000, n_obs).astype(np.int32),
    "celltype_mapped_refined": pd.Categorical(cell_type),
    "cluster_L1": pd.Categorical([["EXC", "INC"][i % 2] for i in range(n_obs)]),
    "cluster_L3": pd.Categorical([f"EXC.{i % 5}" for i in range(n_obs)]),
    "leiden": pd.Categorical([str(i % 3) for i in range(n_obs)]),
  }, index=names)
  coords = np.c_[rng.uniform(-2.5, 2.5, n_obs), rng.uniform(100, 110, n_obs)]
  adata = ad.AnnData(
    X=counts_matrix(rng, n_obs).astype(np.float32),
    obs=obs,
    var=pd.DataFrame(index=gene_names(rng)),
    obsm={"spatial": coords, "X_umap": rng.normal(size=(n_obs, 2))},
    uns={"celltype_mapped_refined_colors": np.array(["#000000"] * 4, dtype=object)},
  )
  adata.write_h5ad(path)
  return adata


def make_spots(path, seed=1):
  """A spots file as the Stereo-seq files are: the counts in a layer as floats and transformed values in X, the
  coordinates under another obsm key, an author tissue annotation, a computed clustering and a constant column."""
  rng = np.random.default_rng(seed)
  n_obs = 50
  counts = counts_matrix(rng, n_obs)
  transformed = np.log1p(counts / np.maximum(counts.sum(axis=1, keepdims=True), 1) * 1e4)
  obs = pd.DataFrame({
    "annotation": pd.Categorical([["CNS", "midgut", "epidermis"][i % 3] for i in range(n_obs)]),
    "leiden": pd.Categorical([str(i % 4) for i in range(n_obs)]),
    "time_point": np.full(n_obs, 5.6),
  }, index=[f"E14-16h_a_S09_{54400 + 20 * i}x66780-8" for i in range(n_obs)])
  adata = ad.AnnData(
    X=sp.csr_matrix(transformed.astype(np.float32)),
    obs=obs,
    var=pd.DataFrame(index=pd.Index(gene_names(rng), name="geneID")),
    obsm={"spatial_registered": np.c_[rng.uniform(-18, -10, n_obs), rng.uniform(20, 25, n_obs)]},
    layers={"raw_counts": counts.astype(np.float32)},
  )
  adata.write_h5ad(path)
  return adata


def make_minimal(path, seed=2):
  """A spots file as the DBiT-seq and Slide-seqV2 files are: integer counts in X and only a computed clustering."""
  rng = np.random.default_rng(seed)
  n_obs = 40
  obs = pd.DataFrame(
    {"leiden": pd.Categorical([str(i % 5) for i in range(n_obs)])},
    index=["".join(rng.choice(list("ACGT"), 14)) for _ in range(n_obs)],
  )
  adata = ad.AnnData(
    X=sp.csr_matrix(counts_matrix(rng, n_obs).astype(np.int64)),
    obs=obs,
    var=pd.DataFrame(index=pd.Index(gene_names(rng), name="GENE")),
    obsm={"spatial": np.c_[rng.uniform(150, 5000, n_obs), rng.uniform(6000, 9000, n_obs)]},
  )
  adata.write_h5ad(path)
  return adata


def make_visium(path, seed=3, scale=0.25):
  """A Visium file as the Zenodo ones are: counts in X, spot centres in full-resolution pixels, gene ids in a var
  column and the tissue images with their scale factors in `uns['spatial']`. The image is dark under the spots."""
  rng = np.random.default_rng(seed)
  n_obs, height, width = 30, 60, 90
  hires = np.full((height, width, 3), 220, dtype=np.uint8)
  pixels = np.c_[rng.integers(5, width - 5, n_obs), rng.integers(5, height - 5, n_obs)]
  for x, y in pixels:
    hires[y - 1:y + 2, x - 1:x + 2] = 30
  coords = (pixels / scale).astype(np.int64)
  symbols = gene_names(rng)
  var = pd.DataFrame({
    "gene_ids": [f"ENSMUSG{i:011d}" for i in range(1, N_GENES + 1)],
    "feature_types": "Gene Expression",
    "genome": "mm10",
  }, index=symbols)
  obs = pd.DataFrame({
    "in_tissue": np.ones(n_obs, dtype=np.int64),
    "array_row": rng.integers(0, 77, n_obs),
    "array_col": rng.integers(0, 127, n_obs),
  }, index=[f"{''.join(rng.choice(list('ACGT'), 16))}-1" for _ in range(n_obs)])
  adata = ad.AnnData(
    X=sp.csr_matrix(counts_matrix(rng, n_obs).astype(np.float32)),
    obs=obs,
    var=var,
    obsm={"spatial": coords},
    uns={"spatial": {"10X009": {
      "images": {"hires": hires, "lowres": hires[::3, ::3]},
      "scalefactors": {
        "fiducial_diameter_fullres": 93.0,
        "spot_diameter_fullres": 57.6,
        "tissue_hires_scalef": scale,
        "tissue_lowres_scalef": scale / 3,
      },
    }}},
  )
  adata.write_h5ad(path)
  return adata, pixels


def check_common(output, sdata, source, region, instance_key, radius, flags, obs_columns, attrs):
  """What every store has: the elements, attrs, coordinate systems, the circles and the table annotating them, the
  integer counts, the ontology columns, the flags and the format."""
  names = {name for _, name, _ in sdata.gen_elements()}
  images = {name for name in sdata.images}
  assert names == {region, "table", *images}, names

  assert set(sdata.attrs) == {*spatialdata_utils.DATASET_KEYS, *attrs}, sdata.attrs
  assert all(sdata.attrs[key] == PAR[key] for key in spatialdata_utils.DATASET_KEYS), sdata.attrs
  assert all(sdata.attrs[key] == value for key, value in attrs.items()), sdata.attrs

  assert list(sdata.coordinate_systems) == ["global"], sdata.coordinate_systems
  for _, name, element in sdata.gen_spatial_elements():
    assert list(get_transformation(element, get_all=True)) == ["global"], name
  shapes = sdata.shapes[region]
  assert np.array_equal(affine(shapes), np.eye(3))

  table = sdata.tables["table"]
  assert table.X is None
  assert list(table.layers) == ["counts"]
  assert np.issubdtype(table.layers["counts"].dtype, np.integer), table.layers["counts"].dtype
  assert sp.issparse(table.layers["counts"])
  assert table.uns == {
    "spatialdata_attrs": {"region": region, "region_key": "region", "instance_key": instance_key},
  }, table.uns
  assert list(table.obsm) == ["spatial"], list(table.obsm)
  assert table.obsp is None or len(table.obsp) == 0
  assert table.varm is None or len(table.varm) == 0

  assert list(table.obs.columns) == [*obs_columns, *ONTOLOGY_COLUMNS, "region", instance_key], table.obs.columns
  for column in ONTOLOGY_COLUMNS:
    assert set(table.obs[column]) == {PAR[column]}, (column, set(table.obs[column]))
  for column in ["cell_type", "spatial_domain"]:
    if column in table.obs:
      assert table.obs[column].dtype == "category", (column, table.obs[column].dtype)

  assert list(shapes.index) == list(table.obs[instance_key]) == list(table.obs_names)
  assert np.allclose(shapes["radius"], radius)
  spatial = table.obsm["spatial"]
  assert spatial.dtype == np.float64, spatial.dtype
  assert np.array_equal(spatial, centres(shapes))
  assert np.array_equal(spatial, source.obsm[source_key(source)][source.obs_names.get_indexer(table.obs_names)])

  inventory = spatialdata_utils.inventory(sdata)
  assert spatial_ground_truth.check(inventory) == []
  assert spatial_ground_truth.flags(inventory) == flags, spatial_ground_truth.flags(inventory)

  with open(meta["config"]) as f:
    config = yaml.safe_load(f)
  arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")
  check_format({**arg, "clean_name": "output", "value": str(output)})


def source_key(source):
  return "spatial_registered" if "spatial_registered" in source.obsm else "spatial"


def dense(matrix):
  return matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)


print(">> Making the source files", flush=True)
cells_file, spots_file, minimal_file, visium_file = (
  temp_dir / f"{name}.h5ad" for name in ["cells", "spots", "minimal", "visium"]
)
cells = make_cells(cells_file)
spots = make_spots(spots_file)
minimal = make_minimal(minimal_file)
visium, visium_pixels = make_visium(visium_file)

print(">> A cells file: one imaging plane, the author cell types without 'Low quality', two more label columns", flush=True)
cells_args = {
  "observation_unit": "cell",
  "radius": 0.01,
  "micrometers_per_unit": 50.0,
  "cell_type_column": "celltype_mapped_refined",
  "cell_type_source": "author",
  "cell_type_missing": ["Low quality"],
  "obs_columns": ["cluster_L1", "cluster_L3"],
  "obs_names_pattern": "_z2$",
}
output, sdata = load(cells_file, "cells", **cells_args)
print(sdata, flush=True)
table = sdata.tables["table"]
plane = cells.obs_names.str.endswith("_z2")
assert list(table.obs_names) == list(cells.obs_names[plane])
assert list(table.var_names) == list(cells.var_names)
assert list(table.var.columns) == ["feature_name"], table.var.columns
assert list(table.var["feature_name"]) == list(cells.var_names)
assert np.array_equal(dense(table.layers["counts"]), cells.X[plane])
expected = cells.obs["celltype_mapped_refined"][plane].astype(object)
expected = expected.where(expected != "Low quality")
assert list(table.obs["cell_type"].astype(object).fillna("<na>")) == list(expected.fillna("<na>"))
assert table.obs["cell_type"].isna().sum() == expected.isna().sum() > 0
assert "Low quality" not in table.obs["cell_type"].cat.categories
for column in ["cluster_L1", "cluster_L3"]:
  assert list(table.obs[column]) == list(cells.obs[column][plane]), column
  assert table.obs[column].dtype == "category", (column, table.obs[column].dtype)
  assert set(table.obs[column].cat.categories) == set(cells.obs[column][plane]), column
assert "leiden" not in table.obs and "Area" not in table.obs
check_common(
  output, sdata, cells, "cell_circles", "cell_id", 0.01,
  {**FLAGS, "has_cell_types": True, "observation_unit": "cell", "ground_truth_level": "moderate"},
  ["cell_type", "cluster_L1", "cluster_L3"],
  {"micrometers_per_unit": 50.0, "cell_type_source": "author"},
)
print(">> x and y are not swapped", flush=True)
spatial = table.obsm["spatial"]
assert ((spatial[:, 0] >= -2.5) & (spatial[:, 0] <= 2.5)).all() and ((spatial[:, 1] >= 100) & (spatial[:, 1] <= 110)).all()

print(">> The other imaging plane holds the other observations", flush=True)
_, sdata_z5 = load(cells_file, "cells_z5", **{**cells_args, "obs_names_pattern": "_z5$"})
assert list(sdata_z5.tables["table"].obs_names) == list(cells.obs_names[~plane])

print(">> Loading twice gives identical stores", flush=True)
again, _ = load(cells_file, "cells_again", **cells_args)
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> A spots file: counts from the layer, coordinates from another key, the author tissue annotation", flush=True)
spots_args = {
  "observation_unit": "spot",
  "radius": 0.5,
  "counts_layer": "raw_counts",
  "coordinate_key": "spatial_registered",
  "spatial_domain_column": "annotation",
  "spatial_domain_source": "author",
}
output, sdata = load(spots_file, "spots", **spots_args)
table = sdata.tables["table"]
assert list(table.obs_names) == list(spots.obs_names)
assert np.array_equal(dense(table.layers["counts"]), spots.layers["raw_counts"])
assert table.var.index.name is None
assert list(table.obs["spatial_domain"]) == list(spots.obs["annotation"])
assert "time_point" not in table.obs and "leiden" not in table.obs
check_common(
  output, sdata, spots, "spots", "spot_id", 0.5,
  {**FLAGS, "has_spatial_domains": True, "ground_truth_level": "moderate"},
  ["spatial_domain"],
  {"spatial_domain_source": "author"},
)

print(">> A spots file with only a computed clustering is minimal", flush=True)
output, sdata = load(minimal_file, "minimal", observation_unit="spot", radius=7.5)
table = sdata.tables["table"]
assert (table.layers["counts"] != minimal.X).nnz == 0
check_common(output, sdata, minimal, "spots", "spot_id", 7.5, FLAGS, [], {})

print(">> A Visium file: the tissue image in place, gene ids and symbols", flush=True)
output, sdata = load(visium_file, "visium", observation_unit="spot", radius=28.8, obs_columns=["array_row", "array_col"])
table = sdata.tables["table"]
assert list(table.var_names) == list(visium.var["gene_ids"])
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var["feature_id"]) == list(visium.var["gene_ids"])
assert list(table.var["feature_name"]) == list(visium.var_names)
check_common(
  output, sdata, visium, "spots", "spot_id", 28.8, {**FLAGS, "has_he_image": True}, ["array_row", "array_col"], {},
)
image = sdata.images["he_image"]
array = np.asarray(image.data)
assert array.shape == (3, 60, 90), array.shape
assert np.array_equal(array, visium.uns["spatial"]["10X009"]["images"]["hires"].transpose(2, 0, 1))
assert np.allclose(affine(image), np.diag([4, 4, 1])), affine(image)
print(">> Spots mapped into the image land inside it, on the dark marks under them", flush=True)
matrix = np.linalg.inv(affine(image))
pixels = table.obsm["spatial"] @ matrix[:2, :2].T + matrix[:2, 2]
height, width = array.shape[1:]
assert ((pixels >= 0) & (pixels < [width, height])).all(), (pixels.min(axis=0), pixels.max(axis=0))
assert np.array_equal(np.round(pixels), visium_pixels[visium.obs_names.get_indexer(table.obs_names)])
x, y = np.round(pixels).astype(int).T
assert (array[:, y, x] == 30).all()

print(">> An immunofluorescence image is stored as image", flush=True)
_, sdata_if = load(visium_file, "visium_if", observation_unit="spot", radius=28.8, stain="if")
assert {name for _, name, _ in sdata_if.gen_elements()} == {"image", "spots", "table"}
assert spatial_ground_truth.flags(spatialdata_utils.inventory(sdata_if)) == {**FLAGS, "has_morphology_image": True}

print(">> Labels joined from a second file by obs name are the cell types, missing where there is no match", flush=True)
labelled = minimal.obs_names[::3]
labels = ad.AnnData(obs=pd.DataFrame(
  {"cluster": pd.Categorical([["Astrocytes", "Interneurons"][i % 2] for i in range(len(labelled))] + ["Microglia"])},
  index=[*labelled, "NOTINTHEPUCK00"],
))
labels_file = temp_dir / "labels.h5ad"
labels.write_h5ad(labels_file)
output, sdata = load(
  minimal_file, "joined",
  observation_unit="spot", radius=7.5, input_labels=labels_file, labels_column="cluster", cell_type_source="derived",
)
table = sdata.tables["table"]
expected = labels.obs["cluster"].reindex(minimal.obs_names).astype(object)
assert list(table.obs["cell_type"].astype(object).fillna("<na>")) == list(expected.fillna("<na>"))
assert table.obs["cell_type"].notna().sum() == len(labelled)
assert set(table.obs["cell_type"].cat.categories) == {"Astrocytes", "Interneurons"}
check_common(
  output, sdata, minimal, "spots", "spot_id", 7.5,
  {**FLAGS, "has_cell_types": True, "ground_truth_level": "moderate"},
  ["cell_type"],
  {"cell_type_source": "derived"},
)

print(">> The filters remove observations and genes from the table and observations from the circles", flush=True)
quantile = lambda matrix, axis, q: int(np.quantile(matrix.sum(axis=axis), q))
counts = cells.X[plane].astype(int)
filters = {
  "spot_filter_min_counts": quantile(counts, 1, 0.2),
  "spot_filter_min_genes": quantile(counts > 0, 1, 0.1),
  "gene_filter_min_counts": quantile(counts, 0, 0.2),
  "gene_filter_min_spots": quantile(counts > 0, 0, 0.2),
}
output, sdata = load(cells_file, "filtered", **cells_args, **filters, remove_mitochondrial="true")
table = sdata.tables["table"]
keep_cells = counts.sum(axis=1) >= filters["spot_filter_min_counts"]
keep_cells[keep_cells] = (counts[keep_cells] > 0).sum(axis=1) >= filters["spot_filter_min_genes"]
keep_genes = counts[keep_cells].sum(axis=0) >= filters["gene_filter_min_counts"]
keep_genes[keep_genes] = (counts[keep_cells][:, keep_genes] > 0).sum(axis=0) >= filters["gene_filter_min_spots"]
keep_genes &= ~cells.var_names.str.startswith("mt-")
assert 0 < keep_cells.sum() < plane.sum(), keep_cells.sum()
assert 0 < keep_genes.sum() < N_GENES - 2, keep_genes.sum()
assert list(table.obs_names) == list(cells.obs_names[plane][keep_cells])
assert list(table.var_names) == list(cells.var_names[keep_genes])
assert np.array_equal(dense(table.layers["counts"]), counts[keep_cells][:, keep_genes])
assert list(sdata.shapes["cell_circles"].index) == list(table.obs_names)
check_common(
  output, sdata, cells, "cell_circles", "cell_id", 0.01,
  {**FLAGS, "has_cell_types": True, "observation_unit": "cell", "ground_truth_level": "moderate"},
  ["cell_type", "cluster_L1", "cluster_L3"],
  {"micrometers_per_unit": 50.0, "cell_type_source": "author"},
)

print(">> Failures have clear messages", flush=True)
negative = minimal.copy()
negative.X.data[0] = -1
negative_file = temp_dir / "negative.h5ad"
negative.write_h5ad(negative_file)
spot = {"observation_unit": "spot", "radius": 1}
fails(spots_file, "The counts in X are not integers", **spot, coordinate_key="spatial_registered")
fails(negative_file, "The counts in X have negative values", **spot)
fails(cells_file, "--cell_type_source is given without --cell_type_column or --input_labels", **spot,
      cell_type_source="author")
fails(cells_file, "--cell_type_column is given without --cell_type_source", **spot,
      cell_type_column="celltype_mapped_refined")
fails(spots_file, "--spatial_domain_source is given without --spatial_domain_column", **spot,
      coordinate_key="spatial_registered", counts_layer="raw_counts", spatial_domain_source="author")
fails(spots_file, "--spatial_domain_column is given without --spatial_domain_source", **spot,
      coordinate_key="spatial_registered", counts_layer="raw_counts", spatial_domain_column="annotation")
fails(cells_file, "No obs name matches the pattern '_z9$'", **spot, obs_names_pattern="_z9$")
fails(cells_file, "obsm has no key 'spatial_registered'", **spot, coordinate_key="spatial_registered")
fails(cells_file, "obs has no column 'celltype'", **spot, cell_type_column="celltype", cell_type_source="author")
fails(spots_file, "The file has no layer 'counts'", **spot, coordinate_key="spatial_registered", counts_layer="counts")
fails(minimal_file, "No obs name of the input matches one of the labels file", **spot,
      input_labels=cells_file, labels_column="cluster_L1", cell_type_source="derived")
fails(minimal_file, "The filters remove every observation", **spot, spot_filter_min_counts=10**9)
fails(minimal_file, "The filters remove every gene", **spot, gene_filter_min_counts=10**9)

print(">> Computed clusterings are refused as labels and as columns to keep", flush=True)
for key, extra in [
  ("cell_type_column", {"cell_type_source": "author"}),
  ("spatial_domain_column", {"spatial_domain_source": "author"}),
  ("labels_column", {"input_labels": cells_file, "cell_type_source": "derived"}),
]:
  fails(minimal_file, f"--{key} names leiden: computed clusterings are not kept", **spot, **{key: "leiden"}, **extra)
fails(minimal_file, "--obs_columns names leiden, louvain: computed clusterings are not kept", **spot,
      obs_columns=["leiden", "louvain"])

print(">> All tests passed", flush=True)
