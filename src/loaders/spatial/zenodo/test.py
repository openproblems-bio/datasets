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
import dataset_metadata
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# a publication without a DOI is given by its BibTeX entry, which has to reach the store with its braces, quotes,
# backslash and commas
BIBTEX = (
  '@misc{foo2000bar, author = {M\\"{u}ller, Foo and O\'Bar, Baz}, title = {Foo\'s "bar" of $HOME and `id`}, '
  "url = {https://example.org/foo?a=1&b=2}, year = {2000}}"
)

PAR = {
  "dataset_id": "zenodo_test",
  "dataset_name": "Zenodo test",
  "dataset_url": "https://zenodo.org/records/12785822",
  "dataset_reference": ["10.1000/foo2000bar", BIBTEX],
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "not_reported",
  "counts_source": "author",
  "counts_source_description": "Made up for this test.",
  "positions_source": "author",
  "positions_source_description": "Made up for this test, too.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "seqFISH",
  "assay_ontology_term_id": "EFO:0008991",
  "tissue": "embryo",
  "tissue_ontology_term_id": "UBERON:0000922",
}
CELL_TYPE_SOURCES = {
  "cell_type_source": "author",
  "cell_type_method": "both",
  "cell_type_source_description": "The authors mapped the cells onto an atlas and checked the labels.",
}
ANNOTATION_COLUMNS = {
  "annotation_columns": ["cluster_L1", "cluster_L3"],
  "annotation_columns_source": ["author", "author"],
  "annotation_columns_method": ["manual", "manual"],
  "annotation_columns_source_description": ["Coarser types of the authors.", "Finer types of the authors."],
}
DOMAIN_SOURCES = {
  "spatial_domain_source": "author",
  "spatial_domain_method": "manual",
  "spatial_domain_source_description": "The authors drew the tissues by hand.",
}
HE_SOURCES = {"he_image_source": "author", "he_image_source_description": "The authors stained and imaged the section."}
IF_SOURCES = {"image_source": "author", "image_source_description": "The authors stained and imaged the section."}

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
  "ground_truth": [],
  "observation_unit": "spot",
  "ground_truth_level": "none",
}

ONTOLOGY_COLUMNS = list(dataset_metadata.CONSTANT_COLUMNS)
N_GENES = 25
CELL_TYPES = ["Erythroid", "Gut tube", "Low quality", "Spinal cord"]


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(source, output, **extra):
  args = ["--input", source, "--output", output]
  for key, value in {**PAR, **extra}.items():
    if value is None:
      continue
    if isinstance(value, list):
      separator = ";;" if key == "annotation_columns_source_description" else ";"
      args += [f"--{key}", separator.join(map(str, value))]
    else:
      args += [f"--{key}", value]
  return args


def load(source, name, **extra):
  """Run the loader, check that it succeeds and read the store."""
  output = temp_dir / f"{name}.spatialdata.zarr"
  out = run(*loader_args(source, output, **extra))
  print(out.stdout, out.stderr, flush=True)
  assert out.returncode == 0, out.stdout + out.stderr
  return output, sd.read_zarr(output)


def fails(source, message, **extra):
  """Run the loader, check that it fails with `message` and writes nothing."""
  output = temp_dir / "failed.spatialdata.zarr"
  out = run(*loader_args(source, output, **extra))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr
  assert not output.exists()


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
  clustering, an embedding, colours, and obs names of two imaging planes."""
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
  counts = counts_matrix(rng, n_obs)
  obs["n_counts"] = counts.sum(axis=1).astype(np.float32)
  obs["name"] = names
  adata = ad.AnnData(
    X=counts.astype(np.float32),
    obs=obs,
    var=pd.DataFrame(index=gene_names(rng)),
    obsm={"spatial": coords, "X_umap": rng.normal(size=(n_obs, 2))},
    uns={"celltype_mapped_refined_colors": np.array(["#000000"] * 4, dtype=object)},
  )
  adata.write_h5ad(path)
  return adata


def make_spots(path, seed=1):
  """A spots file as the Stereo-seq files are: the counts in a layer as floats and transformed values in X and in
  another layer, the coordinates under another obsm key, an author tissue annotation and a computed clustering."""
  rng = np.random.default_rng(seed)
  n_obs = 50
  counts = counts_matrix(rng, n_obs)
  transformed = np.log1p(counts / np.maximum(counts.sum(axis=1, keepdims=True), 1) * 1e4).astype(np.float32)
  obs = pd.DataFrame({
    "annotation": pd.Categorical([["CNS", "midgut", "epidermis"][i % 3] for i in range(n_obs)]),
    "leiden": pd.Categorical([str(i % 4) for i in range(n_obs)]),
  }, index=[f"E14-16h_a_S09_{54400 + 20 * i}x66780-8" for i in range(n_obs)])
  adata = ad.AnnData(
    X=sp.csr_matrix(transformed),
    obs=obs,
    var=pd.DataFrame(index=pd.Index(gene_names(rng), name="geneID")),
    obsm={"spatial_registered": np.c_[rng.uniform(-18, -10, n_obs), rng.uniform(20, 25, n_obs)]},
    layers={"raw_counts": counts.astype(np.float32), "counts": transformed},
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
  var = pd.DataFrame({
    "gene_ids": [f"ENSMUSG{i:011d}" for i in range(1, N_GENES + 1)],
    "feature_types": "Gene Expression",
    "genome": "mm10",
  }, index=gene_names(rng))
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
  assert names == {region, "table", *sdata.images}, names

  fields = [key for key, field in dataset_metadata.FIELDS.items() if field.argument]
  expected = {
    **{key: PAR[key] for key in fields if key in PAR},
    "dataset_schema_version": dataset_metadata.SCHEMA_VERSION,
    **{f"dataset_{column}": PAR[column] for column in ONTOLOGY_COLUMNS},
    **{key: PAR[key] for key in PAR if key.startswith(("counts_", "positions_"))},
    "ground_truth_level": flags["ground_truth_level"],
    **attrs,
  }
  assert sdata.attrs == expected, (sdata.attrs, expected)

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
  for column in ["cell_type", "author_cell_type", "spatial_domain"]:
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

print(">> A cells file: one imaging plane, the author cell types without 'Low quality', two annotation columns", flush=True)
cells_args = {
  "observation_unit": "cell",
  "radius": 0.01,
  "micrometers_per_unit": 50.0,
  "cell_type_column": "celltype_mapped_refined",
  "cell_type_missing": ["Low quality"],
  "obs_names_pattern": "_z2$",
  **CELL_TYPE_SOURCES,
  **ANNOTATION_COLUMNS,
}
cells_attrs = {
  "micrometers_per_unit": 50.0,
  **CELL_TYPE_SOURCES,
  "annotation_columns": ANNOTATION_COLUMNS["annotation_columns"],
  **{
    f"{column}_{suffix}": ANNOTATION_COLUMNS[f"annotation_columns_{suffix}"][i]
    for i, column in enumerate(ANNOTATION_COLUMNS["annotation_columns"])
    for suffix in ["source", "method", "source_description"]
  },
}
cells_flags = {
  **FLAGS, "has_cell_types": True, "ground_truth": ["cell_type"], "observation_unit": "cell",
  "ground_truth_level": "moderate",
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
source_types = cells.obs["celltype_mapped_refined"][plane].astype(object)
expected = source_types.where(source_types != "Low quality")
assert list(table.obs["cell_type"].astype(object).fillna("<na>")) == list(expected.fillna("<na>"))
assert table.obs["cell_type"].isna().sum() == expected.isna().sum() > 0
assert "Low quality" not in table.obs["cell_type"].cat.categories
print(">> The values of the file are kept as author_cell_type", flush=True)
assert list(table.obs["author_cell_type"].astype(object).fillna("<na>")) == list(source_types.fillna("<na>"))
assert "Low quality" in table.obs["author_cell_type"].cat.categories
for column in ["cluster_L1", "cluster_L3"]:
  assert list(table.obs[column]) == list(cells.obs[column][plane]), column
  assert table.obs[column].dtype == "category", (column, table.obs[column].dtype)
  assert set(table.obs[column].cat.categories) == set(cells.obs[column][plane]), column
assert not {"leiden", "Area", "n_counts", "name"} & set(table.obs.columns)
check_common(
  output, sdata, cells, "cell_circles", "cell_id", 0.01, cells_flags,
  ["cell_type", "author_cell_type", "cluster_L1", "cluster_L3"], cells_attrs,
)
print(">> x and y are not swapped", flush=True)
spatial = table.obsm["spatial"]
assert ((spatial[:, 0] >= -2.5) & (spatial[:, 0] <= 2.5)).all() and ((spatial[:, 1] >= 100) & (spatial[:, 1] <= 110)).all()

print(">> Cell types of an algorithm nobody checked are no ground truth", flush=True)
output, sdata = load(cells_file, "cells_algorithmic", **{**cells_args, "cell_type_method": "algorithmic"})
assert spatial_ground_truth.flags(spatialdata_utils.inventory(sdata)) == {
  **cells_flags, "ground_truth": [], "ground_truth_level": "none",
}

print(">> The other imaging plane holds the other observations", flush=True)
_, sdata_z5 = load(cells_file, "cells_z5", **{**cells_args, "obs_names_pattern": "_z5$"})
assert list(sdata_z5.tables["table"].obs_names) == list(cells.obs_names[~plane])

print(">> Loading twice gives identical stores", flush=True)
output, _ = load(cells_file, "cells_once", **cells_args)
again, _ = load(cells_file, "cells_again", **cells_args)
files_out, files_again = files(output), files(again)
assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
different = [file for file in files_out if files_out[file] != files_again[file]]
assert different == [], different

print(">> A disease is stored as constant columns of obs only when given, and not in the attrs", flush=True)
DISEASE = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
plain_sdata = sd.read_zarr(output)
plain_obs = plain_sdata.tables["table"].obs
assert not set(DISEASE) & set(plain_obs.columns), plain_obs.columns
_, disease_sdata = load(cells_file, "cells_disease", **cells_args, **DISEASE)
disease_obs = disease_sdata.tables["table"].obs
assert [column for column in disease_obs.columns if column not in plain_obs.columns] == list(DISEASE)
for key, value in DISEASE.items():
  assert disease_obs[key].dtype == "category" and set(disease_obs[key]) == {value}, (key, set(disease_obs[key]))
assert disease_sdata.attrs == plain_sdata.attrs, disease_sdata.attrs

print(">> A spots file: counts from a layer, coordinates from another key, the author tissue annotation", flush=True)
spots_args = {
  "observation_unit": "spot",
  "radius": 0.5,
  "counts_layer": "raw_counts",
  "coordinate_key": "spatial_registered",
  "spatial_domain_column": "annotation",
  **DOMAIN_SOURCES,
}
output, sdata = load(spots_file, "spots", **spots_args)
table = sdata.tables["table"]
assert list(table.obs_names) == list(spots.obs_names)
assert np.array_equal(dense(table.layers["counts"]), spots.layers["raw_counts"])
assert table.var.index.name is None
assert list(table.obs["spatial_domain"]) == list(spots.obs["annotation"])
assert "leiden" not in table.obs and "author_cell_type" not in table.obs
check_common(
  output, sdata, spots, "spots", "spot_id", 0.5,
  {**FLAGS, "has_spatial_domains": True, "ground_truth": ["spatial_domain"], "ground_truth_level": "moderate"},
  ["spatial_domain"],
  DOMAIN_SOURCES,
)

print(">> A spots file with only a computed clustering has no ground truth", flush=True)
output, sdata = load(minimal_file, "minimal", observation_unit="spot", radius=7.5)
table = sdata.tables["table"]
assert (table.layers["counts"] != minimal.X).nnz == 0
check_common(output, sdata, minimal, "spots", "spot_id", 7.5, FLAGS, [], {})

print(">> Counts in .raw", flush=True)
with_raw = minimal.copy()
with_raw.raw = with_raw
with_raw.X = sp.csr_matrix(np.log1p(minimal.X.toarray()))
raw_file = temp_dir / "with_raw.h5ad"
with_raw.write_h5ad(raw_file)
output, sdata = load(raw_file, "raw", observation_unit="spot", radius=7.5, counts_layer="raw")
assert (sdata.tables["table"].layers["counts"] != minimal.X).nnz == 0
fails(raw_file, "The counts in X are not whole numbers", observation_unit="spot", radius=7.5)

print(">> A Visium file: the H&E image in place, gene ids and symbols", flush=True)
visium_args = {"observation_unit": "spot", "radius": 28.8, "obs_columns": ["array_row", "array_col"]}
output, sdata = load(visium_file, "visium", stain="he", **visium_args, **HE_SOURCES)
table = sdata.tables["table"]
assert list(table.var_names) == list(visium.var["gene_ids"])
assert list(table.var.columns) == ["feature_id", "feature_name"], table.var.columns
assert list(table.var["feature_id"]) == list(visium.var["gene_ids"])
assert list(table.var["feature_name"]) == list(visium.var_names)
check_common(
  output, sdata, visium, "spots", "spot_id", 28.8, {**FLAGS, "has_he_image": True}, ["array_row", "array_col"],
  HE_SOURCES,
)
image = sdata.images["he_image"]
array = np.asarray(image.data)
assert array.shape == (3, 60, 90), array.shape
assert np.array_equal(array, visium.uns["spatial"]["10X009"]["images"]["hires"].transpose(2, 0, 1))
assert np.allclose(affine(image), np.diag([4, 4, 1])), affine(image)
# named as the Visium loader names the channels of the image of Space Ranger
assert image.coords["c"].values.tolist() == ["r", "g", "b"], image.coords["c"].values
print(">> Spots mapped into the image land inside it, on the dark marks under them", flush=True)
matrix = np.linalg.inv(affine(image))
pixels = table.obsm["spatial"] @ matrix[:2, :2].T + matrix[:2, 2]
height, width = array.shape[1:]
assert ((pixels >= 0) & (pixels < [width, height])).all(), (pixels.min(axis=0), pixels.max(axis=0))
assert np.array_equal(np.round(pixels), visium_pixels[visium.obs_names.get_indexer(table.obs_names)])
x, y = np.round(pixels).astype(int).T
assert (array[:, y, x] == 30).all()

print(">> An immunofluorescence image is stored as image", flush=True)
_, sdata_if = load(visium_file, "visium_if", observation_unit="spot", radius=28.8, stain="if", **IF_SOURCES)
assert {name for _, name, _ in sdata_if.gen_elements()} == {"image", "spots", "table"}
assert spatial_ground_truth.flags(spatialdata_utils.inventory(sdata_if)) == {**FLAGS, "has_morphology_image": True}

print(">> The channels of an image that does not have three are numbered", flush=True)
two_channels = visium.copy()
hires = two_channels.uns["spatial"]["10X009"]["images"]["hires"]
two_channels.uns["spatial"]["10X009"]["images"] = {"hires": hires[:, :, :2], "lowres": hires[::3, ::3, :2]}
two_channels_file = temp_dir / "two_channels.h5ad"
two_channels.write_h5ad(two_channels_file)
_, sdata_two = load(two_channels_file, "two_channels", observation_unit="spot", radius=28.8, stain="if", **IF_SOURCES)
assert sdata_two.images["image"].coords["c"].values.tolist() == [0, 1], sdata_two.images["image"].coords["c"].values

print(">> Labels joined from a second file by obs name are the cell types, missing where there is no match", flush=True)
labelled = minimal.obs_names[::3]
labels = ad.AnnData(obs=pd.DataFrame(
  {"cluster": pd.Categorical([["Astrocytes", "Interneurons"][i % 2] for i in range(len(labelled))] + ["Microglia"])},
  index=[*labelled, "NOTINTHEPUCK00"],
))
labels_file = temp_dir / "labels.h5ad"
labels.write_h5ad(labels_file)
third_party = {
  "cell_type_source": "third_party",
  "cell_type_method": "unknown",
  "cell_type_source_description": "A later study labelled the beads.",
}
output, sdata = load(
  minimal_file, "joined", observation_unit="spot", radius=7.5, input_labels=labels_file, labels_column="cluster",
  **third_party,
)
table = sdata.tables["table"]
expected = labels.obs["cluster"].reindex(minimal.obs_names).astype(object)
assert list(table.obs["cell_type"].astype(object).fillna("<na>")) == list(expected.fillna("<na>"))
assert table.obs["cell_type"].notna().sum() == len(labelled)
assert set(table.obs["cell_type"].cat.categories) == {"Astrocytes", "Interneurons"}
check_common(output, sdata, minimal, "spots", "spot_id", 7.5, {**FLAGS, "has_cell_types": True}, ["cell_type"], third_party)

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
  output, sdata, cells, "cell_circles", "cell_id", 0.01, cells_flags,
  ["cell_type", "author_cell_type", "cluster_L1", "cluster_L3"], cells_attrs,
)

print(">> Counts that are not counts are refused", flush=True)
negative = minimal.copy()
negative.X.data[0] = -1
negative_file = temp_dir / "negative.h5ad"
negative.write_h5ad(negative_file)
spot = {"observation_unit": "spot", "radius": 1}
fails(spots_file, "The counts in X are not whole numbers", **spot, coordinate_key="spatial_registered")
fails(spots_file, "The counts in layers['counts'] are not whole numbers", **spot, coordinate_key="spatial_registered",
      counts_layer="counts")
fails(negative_file, "The counts in X have negative values", **spot)
# whole numbers that are not the counts, as X of the Stereo-seq files, do not add up to the totals of the file
rounded = cells.copy()
rounded.X = np.round(np.log1p(rounded.X))
rounded_file = temp_dir / "rounded.h5ad"
rounded.write_h5ad(rounded_file)
fails(rounded_file, "The row sums of the counts in X differ from obs['n_counts']", **spot)
fails(spots_file, "The file has no layer 'other'", **spot, coordinate_key="spatial_registered", counts_layer="other")
fails(minimal_file, "--counts_layer is 'raw', but the file has no .raw", **spot, counts_layer="raw")

print(">> Every key of the file is kept or dropped", flush=True)
unknown = minimal.copy()
unknown.obs["my_annotation"] = "a"
unknown.uns["something"] = "b"
unknown_file = temp_dir / "unknown.h5ad"
unknown.write_h5ad(unknown_file)
fails(unknown_file, "obs['my_annotation'] of the source is neither kept nor dropped", **spot)
fails(unknown_file, "uns['something'] of the source is neither kept nor dropped", **spot)

print(">> The tissue image needs a stain and its source, and a stain needs an image", flush=True)
fails(visium_file, "The file has a tissue image in uns['spatial']['10X009']", **spot)
fails(minimal_file, "--stain is he, but the file has no image", **spot, stain="he", **HE_SOURCES)
fails(visium_file, "--he_image_source is required with --stain he", **spot, stain="he")
fails(visium_file, "--image_source is given without --stain if", **spot, stain="he", **HE_SOURCES, **IF_SOURCES)

print(">> Arguments are checked before anything is read", flush=True)
# the file is not read: the arguments fail first
missing = minimal_file
fails(missing, "--cell_type_source is given without --cell_type_column or --input_labels", **spot,
      cell_type_source="author")
fails(missing, "--cell_type_method is required with --cell_type_column or --input_labels", **spot,
      cell_type_column="celltype_mapped_refined", cell_type_source="author", cell_type_source_description="Some.")
fails(missing, "--spatial_domain_source is given without --spatial_domain_column", **spot, spatial_domain_source="author")
fails(missing, "--transcripts_source is set, but an h5ad file of this loader has no transcript locations", **spot,
      transcripts_source="vendor")
fails(missing, "--batch_source is set, but an h5ad file of this loader has no batch labels", **spot, batch_source="author")
fails(missing, "--cell_type_column and --input_labels are both given", **spot, cell_type_column="a",
      input_labels=labels_file, labels_column="cluster", **third_party)
fails(missing, "--input_labels and --labels_column are only given together", **spot, input_labels=labels_file,
      **third_party)
fails(missing, "--cell_type_missing is given without --cell_type_column or --input_labels", **spot,
      cell_type_missing=["Low quality"])
fails(missing, "--obs_columns or --annotation_columns ['cell_type'] would replace columns the loader writes", **spot,
      obs_columns=["cell_type"])
fails(missing, "--radius must be positive", observation_unit="spot", radius=0)
for key in DISEASE:
  fails(missing, "disease and disease_ontology_term_id are only given together", **spot, **{key: DISEASE[key]})
original = PAR.pop("positions_source")
try:
  fails(missing, "--positions_source is required: every dataset has cell or spot positions", **spot)
finally:
  PAR["positions_source"] = original
for key, extra in [
  ("cell_type_column", CELL_TYPE_SOURCES),
  ("spatial_domain_column", DOMAIN_SOURCES),
  ("labels_column", {"input_labels": labels_file, **third_party}),
]:
  fails(missing, "names leiden: computed clusterings are not kept", **spot, **{key: "leiden"}, **extra)
fails(missing, "names leiden, louvain: computed clusterings are not kept", **spot, obs_columns=["leiden", "louvain"])

print(">> Failures in the file have clear messages", flush=True)
fails(cells_file, "No obs name matches the pattern '_z9$'", **spot, obs_names_pattern="_z9$")
fails(cells_file, "obsm has no key 'spatial_registered'", **spot, coordinate_key="spatial_registered")
fails(cells_file, "obs has no column 'celltype'", **spot, cell_type_column="celltype", **CELL_TYPE_SOURCES)
other_labels = ad.AnnData(obs=pd.DataFrame({"cluster": pd.Categorical(["Astrocytes"])}, index=["NOTINTHEPUCK00"]))
other_labels_file = temp_dir / "other_labels.h5ad"
other_labels.write_h5ad(other_labels_file)
fails(minimal_file, "No obs name of the input matches one of the labels file", **spot,
      input_labels=other_labels_file, labels_column="cluster", **third_party)
fails(minimal_file, "The filters remove every observation", **spot, spot_filter_min_counts=10**9)
fails(minimal_file, "The filters remove every gene", **spot, gene_filter_min_counts=10**9)

print(">> All tests passed", flush=True)
