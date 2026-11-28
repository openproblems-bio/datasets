import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import spatialdata as sd
from spatialdata.models import Image2DModel
from spatialdata.transformations import Scale

## VIASH START
par = {
  "input": "seqfish.h5ad",
  "counts_layer": None,
  "coordinate_key": "spatial",
  "obs_names_pattern": "_z2$",
  "stain": "he",
  "observation_unit": "cell",
  "radius": 0.005,
  "micrometers_per_unit": None,
  "cell_type_column": "celltype_mapped_refined",
  "cell_type_source": "author",
  "cell_type_missing": ["Low quality"],
  "input_labels": None,
  "labels_column": None,
  "spatial_domain_column": None,
  "spatial_domain_source": None,
  "obs_columns": None,
  "dataset_id": "zenodo/seqfish/mouse_organogenesis_z2",
  "dataset_name": "seqFISH - Mouse Organogenesis (z2)",
  "dataset_url": "https://www.nature.com/articles/s41587-021-01006-2",
  "dataset_reference": ["lohoff2021integration"],
  "dataset_summary": "Single-cell spatial expression of mouse organogenesis.",
  "dataset_description": "Sagittal sections from mouse embryo at the 8-12 ss was profiled by seqFISH.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "seqFISH",
  "assay_ontology_term_id": "EFO:0008991",
  "tissue": "embryo",
  "tissue_ontology_term_id": "UBERON:0000922",
  "spot_filter_min_genes": 10,
  "spot_filter_min_counts": None,
  "gene_filter_min_spots": 10,
  "gene_filter_min_counts": None,
  "remove_mitochondrial": True,
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE

REGIONS = {"cell": "cell_circles", "spot": "spots"}
INSTANCE_KEYS = {"cell": "cell_id", "spot": "spot_id"}
IMAGE_NAMES = {"he": "he_image", "if": "image"}
# the var column in which scanpy's readers of 10x data keep the gene ids
GENE_IDS = "gene_ids"
# the obs columns the loader writes itself, which a kept source column must not replace
RESERVED = [
  "cell_type", "spatial_domain", "region", *INSTANCE_KEYS.values(),
  *spatialdata_utils.OBS_CONSTANTS, *[f"{key}_ontology_term_id" for key in spatialdata_utils.OBS_CONSTANTS],
]


def check_arguments():
  if par["radius"] <= 0:
    raise ValueError(f"radius must be positive, got {par['radius']}")
  if par["micrometers_per_unit"] is not None and par["micrometers_per_unit"] <= 0:
    raise ValueError(f"micrometers_per_unit must be positive, got {par['micrometers_per_unit']}")
  has_cell_types = par["cell_type_column"] is not None or par["input_labels"] is not None
  for column, source, what in [
    ("cell_type_column", "cell_type_source", has_cell_types),
    ("spatial_domain_column", "spatial_domain_source", par["spatial_domain_column"] is not None),
  ]:
    if what and par[source] is None:
      given = "--input_labels" if column == "cell_type_column" and par[column] is None else f"--{column}"
      raise ValueError(f"{given} is given without --{source}")
    if not what and par[source] is not None:
      alternatives = " or --input_labels" if column == "cell_type_column" else ""
      raise ValueError(f"--{source} is given without --{column}{alternatives}")
  if par["cell_type_column"] is not None and par["input_labels"] is not None:
    raise ValueError("--cell_type_column and --input_labels are both given; the cell types come from one of them")
  if (par["input_labels"] is None) != (par["labels_column"] is None):
    raise ValueError("--input_labels and --labels_column are only given together")
  if par["cell_type_missing"] and not has_cell_types:
    raise ValueError("--cell_type_missing is given without --cell_type_column or --input_labels")
  reserved = sorted(set(par["obs_columns"] or []) & set(RESERVED))
  if reserved:
    raise ValueError(f"--obs_columns {reserved} would replace columns the loader writes")


def obs_column(obs, column, where="obs"):
  if column not in obs:
    raise ValueError(f"{where} has no column '{column}'; it has {list(obs.columns)}")
  return obs[column]


def select_observations(adata):
  """The observations whose obs name matches the pattern, or all of them."""
  if par["obs_names_pattern"] is None:
    return adata
  keep = adata.obs_names.str.contains(par["obs_names_pattern"], regex=True)
  print(f">> {keep.sum()} of {adata.n_obs} obs names match '{par['obs_names_pattern']}'", flush=True)
  if not keep.any():
    raise ValueError(f"No obs name matches the pattern '{par['obs_names_pattern']}', e.g. {list(adata.obs_names[:3])}")
  return adata[keep]


def read_counts(adata):
  """The counts of the layer, or of X, as a sparse matrix of integers; fail when they are not integers."""
  layer = par["counts_layer"]
  if layer is None:
    counts, name = adata.X, "X"
  elif layer in adata.layers:
    counts, name = adata.layers[layer], f"layers['{layer}']"
  else:
    raise ValueError(f"The file has no layer '{layer}'; it has {list(adata.layers)}")
  counts = sp.csr_matrix(counts)
  values = counts.data
  if not np.issubdtype(values.dtype, np.integer):
    if not np.isfinite(values).all() or not np.array_equal(values, np.round(values)):
      raise ValueError(f"The counts in {name} are not integers, e.g. {values[values != np.round(values)][:5]}")
  if (values < 0).any():
    raise ValueError(f"The counts in {name} have negative values")
  print(f">> Counts from {name} ({values.dtype}), between {values.min(initial=0)} and {values.max(initial=0)}", flush=True)
  counts = counts.astype(np.int32)
  counts.eliminate_zeros()
  return counts


def read_coordinates(adata):
  """The x and y coordinates of the observations."""
  key = par["coordinate_key"]
  if key not in adata.obsm:
    raise ValueError(f"obsm has no key '{key}'; it has {list(adata.obsm)}")
  coords = np.asarray(adata.obsm[key], dtype=float)
  if coords.ndim != 2 or coords.shape[1] != 2:
    raise ValueError(f"obsm['{key}'] has shape {coords.shape}, expected x and y for each observation")
  if not np.isfinite(coords).all():
    raise ValueError(f"obsm['{key}'] has missing or infinite coordinates")
  return coords


def labels(values, missing=()):
  """`values` as a categorical, missing where they are missing or one of `missing`."""
  values = pd.Series(values).astype(object)
  values = values.where(values.notna() & ~values.isin(list(missing)))
  return pd.Categorical(values)


def joined_labels(obs_names):
  """The labels column of the labels file, by obs name."""
  source = ad.read_h5ad(par["input_labels"], backed="r")
  column = obs_column(source.obs, par["labels_column"], where=f"obs of '{par['input_labels']}'")
  if source.obs_names.duplicated().any():
    raise ValueError(f"The labels file has duplicated obs names: {list(source.obs_names[source.obs_names.duplicated()][:5])}")
  matches = obs_names.isin(source.obs_names)
  print(f">> {matches.sum()} of {len(obs_names)} observations have a label in the labels file", flush=True)
  if not matches.any():
    raise ValueError("No obs name of the input matches one of the labels file")
  return column.astype(object).reindex(obs_names).to_numpy()


def make_obs(adata):
  """The annotations of the observations: the cell types, the spatial domains and the columns to keep."""
  obs = pd.DataFrame(index=adata.obs_names.astype(str))
  cell_types = None
  if par["cell_type_column"] is not None:
    cell_types = obs_column(adata.obs, par["cell_type_column"]).to_numpy()
  elif par["input_labels"] is not None:
    cell_types = joined_labels(adata.obs_names)
  if cell_types is not None:
    obs["cell_type"] = labels(cell_types, par["cell_type_missing"] or [])
    print(f">> Cell types: {obs['cell_type'].value_counts(dropna=False).to_dict()}", flush=True)
  if par["spatial_domain_column"] is not None:
    obs["spatial_domain"] = labels(obs_column(adata.obs, par["spatial_domain_column"]).to_numpy())
    print(f">> Spatial domains: {obs['spatial_domain'].value_counts(dropna=False).to_dict()}", flush=True)
  for column in par["obs_columns"] or []:
    values = obs_column(adata.obs, column)
    if isinstance(values.dtype, pd.CategoricalDtype):
      values = values.cat.remove_unused_categories()
    obs[column] = values.values
  return obs


def make_var(adata):
  """The gene names and, when the file has them, the gene ids, which then are the index."""
  feature_name = adata.var_names.astype(str).to_numpy()
  if GENE_IDS in adata.var:
    feature_id = adata.var[GENE_IDS].astype(str).to_numpy()
    var = pd.DataFrame({"feature_id": feature_id, "feature_name": feature_name}, index=feature_id)
  else:
    var = pd.DataFrame({"feature_name": feature_name}, index=feature_name)
  if var.index.duplicated().any():
    raise ValueError(f"The file has duplicated genes: {sorted(var.index[var.index.duplicated()])[:5]}")
  return var


def filter_table(table):
  """Apply the observation and gene filters one after the other, as `scanpy.pp.filter_cells` and `filter_genes` do."""
  shape = table.shape
  for function, key, kwarg in [
    (sc.pp.filter_cells, "spot_filter_min_counts", "min_counts"),
    (sc.pp.filter_cells, "spot_filter_min_genes", "min_genes"),
    (sc.pp.filter_genes, "gene_filter_min_counts", "min_counts"),
    (sc.pp.filter_genes, "gene_filter_min_spots", "min_cells"),
  ]:
    if par[key]:
      keep, _ = function(table, **{kwarg: par[key]}, inplace=False)
      table = table[keep] if function is sc.pp.filter_cells else table[:, keep]
      if table.n_obs == 0:
        raise ValueError(f"The filters remove every observation ({key} = {par[key]})")
      if table.n_vars == 0:
        raise ValueError(f"The filters remove every gene ({key} = {par[key]})")
  print(f">> Removed {shape[0] - table.n_obs} observations and {shape[1] - table.n_vars} genes", flush=True)
  if par["remove_mitochondrial"]:
    mitochondrial = table.var["feature_name"].str.startswith(("MT-", "mt-")).to_numpy()
    print(f">> Removing {mitochondrial.sum()} mitochondrial genes", flush=True)
    table = table[:, ~mitochondrial]
    if table.n_vars == 0:
      raise ValueError("The filters remove every gene (remove_mitochondrial)")
  return table.copy()


def make_table(adata):
  if adata.obs_names.duplicated().any():
    raise ValueError(f"The file has duplicated obs names: {list(adata.obs_names[adata.obs_names.duplicated()][:5])}")
  table = ad.AnnData(X=read_counts(adata), obs=make_obs(adata), var=make_var(adata))
  table.obsm["spatial"] = read_coordinates(adata)
  table = filter_table(table)

  # the counts in layers
  table.layers["counts"] = table.X
  table.X = None
  spatial = table.obsm["spatial"]
  print(
    f">> {table.n_obs} observations and {table.n_vars} genes; x from {spatial[:, 0].min()} to {spatial[:, 0].max()}, "
    f"y from {spatial[:, 1].min()} to {spatial[:, 1].max()}",
    flush=True,
  )

  spatialdata_utils.add_obs_constants(table, par)
  unit = par["observation_unit"]
  return spatialdata_utils.annotate(table, REGIONS[unit], instance_key=INSTANCE_KEYS[unit])


def make_images(adata):
  """The high-resolution tissue image of `uns['spatial']`, in the full-resolution pixels of the coordinates."""
  libraries = adata.uns.get("spatial", {})
  if not libraries:
    return {}
  if len(libraries) != 1:
    raise ValueError(f"uns['spatial'] has {len(libraries)} libraries ({', '.join(libraries)}), expected one")
  library, spatial = next(iter(libraries.items()))
  hires = spatial.get("images", {}).get("hires")
  scale = spatial.get("scalefactors", {}).get("tissue_hires_scalef")
  if hires is None or scale is None:
    raise ValueError(f"uns['spatial']['{library}'] has no high-resolution image with its scale factor")
  hires = np.asarray(hires)
  if hires.ndim != 3:
    raise ValueError(f"The high-resolution image has shape {hires.shape}, expected (y, x, channels)")
  name = IMAGE_NAMES[par["stain"]]
  print(
    f">> Keeping the high-resolution image of '{library}' ({hires.shape[1]} x {hires.shape[0]} pixels, "
    f"{hires.dtype}) as '{name}', at {scale} pixels per full-resolution pixel",
    flush=True,
  )
  image = Image2DModel.parse(
    hires.transpose(2, 0, 1),
    dims=("c", "y", "x"),
    transformations={"global": Scale([scale, scale], axes=("y", "x")).inverse()},
  )
  return {name: image}


check_arguments()

print(f">> Reading '{par['input']}'", flush=True)
adata = ad.read_h5ad(par["input"])
print(adata, flush=True)
adata = select_observations(adata)

print(">> Making the table", flush=True)
table = make_table(adata)

# a circle around every observation of the table, in its order, in the units of the coordinates
region = REGIONS[par["observation_unit"]]
print(f">> Making the {region}, of radius {par['radius']}", flush=True)
shapes = spatialdata_utils.circles(table.obsm["spatial"], table.obs_names, par["radius"])

sdata = sd.SpatialData(images=make_images(adata), shapes={region: shapes}, tables={TABLE: table})
sdata.attrs = spatialdata_utils.dataset_attrs(
  par,
  micrometers_per_unit=par["micrometers_per_unit"],
  cell_type_source=par["cell_type_source"],
  spatial_domain_source=par["spatial_domain_source"],
)

spatialdata_utils.check_store(sdata, "The store is inconsistent:")

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, Path(par["output"]))

print(">> Done", flush=True)
