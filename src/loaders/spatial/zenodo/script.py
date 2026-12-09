import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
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
  "stain": None,
  "observation_unit": "cell",
  "radius": 0.0165,
  "micrometers_per_unit": None,
  "cell_type_column": "celltype_mapped_refined",
  "cell_type_missing": ["Low quality"],
  "input_labels": None,
  "labels_column": None,
  "spatial_domain_column": None,
  "obs_columns": None,
  "annotation_columns": None,
  "annotation_columns_source": None,
  "annotation_columns_method": None,
  "annotation_columns_source_description": None,
  "counts_source": "author",
  "counts_source_description": "The authors decoded the transcripts and counted them per segmented cell.",
  "positions_source": "author",
  "positions_source_description": "The centroids of the cells that the authors segmented.",
  "cell_type_source": "author",
  "cell_type_method": "both",
  "cell_type_source_description": "The authors mapped the cells onto an atlas and refined the labels by hand.",
  "spatial_domain_source": None,
  "spatial_domain_method": None,
  "spatial_domain_source_description": None,
  "he_image_source": None,
  "he_image_source_description": None,
  "image_source": None,
  "image_source_description": None,
  "dataset_id": "zenodo/seqfish/mouse_organogenesis_z2",
  "dataset_name": "seqFISH - Mouse Organogenesis (z2)",
  "dataset_url": "https://zenodo.org/records/12785822",
  "dataset_reference": None,
  "dataset_summary": "Single-cell spatial expression of mouse organogenesis.",
  "dataset_description": "Sagittal sections from mouse embryo at the 8-12 ss was profiled by seqFISH.",
  "dataset_license": "NOASSERTION",
  "dataset_license_url": None,
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_applicable",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "not_reported",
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
import dataset_metadata
import source_keys
import spatialdata_utils
from dataset_metadata import CONSTANT_COLUMNS
from spatial_ground_truth import ITEMS, TABLE

REGIONS = {"cell": "cell_circles", "spot": "spots"}
INSTANCE_KEYS = {"cell": "cell_id", "spot": "spot_id"}
# the item and the element of the tissue image of each stain
IMAGES = {"he": "he_image", "if": "image"}
RGB = ["r", "g", "b"]
# the var column in which scanpy's readers of 10x data keep the gene ids
GENE_IDS = "gene_ids"
CELL_TYPE = "cell_type"
AUTHOR_CELL_TYPE = "author_cell_type"
SPATIAL_DOMAIN = "spatial_domain"
# `--counts_layer` for the counts in `.raw.X`
RAW = "raw"
# the obs columns the loader writes itself, which a kept source column must not replace
RESERVED = [CELL_TYPE, AUTHOR_CELL_TYPE, SPATIAL_DOMAIN, "region", *INSTANCE_KEYS.values(), *CONSTANT_COLUMNS]
# the clusterings that analyses compute, which the source files keep next to the annotations
CLUSTERINGS = ["leiden", "louvain"]

# the items that every dataset of this loader has: who made them only shows in the files' history, so it is given
ALWAYS = ["counts", "positions"]
# the items that an h5ad file of this loader never has: no transcripts, no outlines, no batch labels
ABSENT_ITEMS = ["transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "batch"]

# What the loader does with the keys of the files, per slot (and `.raw`, as the slot `raw` with the key `X`); the keys
# it keeps depend on the arguments (see `kept`), and a key that a dataset keeps is not dropped. Every key of the 23 files
# that `scripts/create_resources/zenodo.py` reads, and of the labels file of the Slide-seqV2 hippocampus puck, is
# here or kept, as `audit_spatial_sources.py` of the branch spatial-launch listed them on 2026-12-08; a file with
# another key stops the loader.
ANALYSIS = "of an analysis of the data, which the processing of the dataset does again"
HVG = f"a statistic of the selection of highly variable genes {ANALYSIS}"
QC = f"a quality-control statistic {ANALYSIS}"
COLOURS = "the colours of a column in plots, which say nothing about the observations"
PARAMETERS = f"the parameters of a step {ANALYSIS}"
CELL_TYPES = "cell types of the authors' files, kept with --cell_type_column or --annotation_columns"
UNS_ANALYSIS = {
  "hvg": PARAMETERS, "leiden": PARAMETERS, "log1p": PARAMETERS, "neighbors": PARAMETERS, "pca": PARAMETERS,
  "spatial_neighbors": PARAMETERS, "umap": PARAMETERS,
  "moranI": f"the spatial autocorrelation of each gene {ANALYSIS}",
  "leiden_colors": COLOURS,
}
EMBEDDINGS = {"X_pca": f"an embedding {ANALYSIS}", "X_umap": f"an embedding {ANALYSIS}"}
GRAPHS = {
  key: f"a neighbour graph {ANALYSIS}"
  for key in ["connectivities", "distances", "spatial_connectivities", "spatial_distances"]
}
DROPPED = {
  "obs": {
    "leiden": f"a computed clustering {ANALYSIS}",
    # Visium
    "in_tissue": "whether Space Ranger called the spot under the tissue, which the loader checks is so for every spot",
    "array_row": "the row of the spot on the Visium grid, kept with --obs_columns",
    "array_col": "the column of the spot on the Visium grid, kept with --obs_columns",
    # MERFISH
    "name": "the name of the cell, which the loader checks is its obs name",
    "global.x": "the x coordinate of the cell, which obsm['spatial'] holds as well",
    "global.y": "the y coordinate of the cell, which obsm['spatial'] holds as well",
    "adjusted.x": "the x coordinate of the cell in another frame of the authors; obsm['spatial'] is kept",
    "adjusted.y": "the y coordinate of the cell in another frame of the authors; obsm['spatial'] is kept",
    "fov.x": "the x coordinate of the cell within its field of view; obsm['spatial'] is kept",
    "fov.y": "the y coordinate of the cell within its field of view; obsm['spatial'] is kept",
    "cluster_L1": CELL_TYPES,
    "cluster_L2": CELL_TYPES,
    "cluster_L3": CELL_TYPES,
    "n_counts": "the total counts of each observation, which the loader checks against the counts",
    # seqFISH
    "Area": "the area of the segmented cell, in units that the file does not record",
    "celltype_mapped_refined": CELL_TYPES,
    # Stereo-seq
    "annotation": "the tissue of each bin, kept with --spatial_domain_column",
    "time_point": "one value for the whole file, the time point of the embryo, which its description gives",
  },
  "var": {
    "feature_types": "the type of each feature, which the loader checks is 'Gene Expression' for every one",
    "genome": "the reference genome, one value for the whole file, which the dataset metadata records",
    **{key: HVG for key in ["highly_variable", "means", "dispersions", "dispersions_norm"]},
  },
  "uns": {
    "spatial": (
      "the images and scale factors of Space Ranger per library; the high-resolution image is kept with --stain, "
      "and a file with an image needs it"
    ),
    "celltype_mapped_refined_colors": COLOURS,
    **UNS_ANALYSIS,
  },
  "obsm": {
    "spatial": "the coordinates, kept unless --coordinate_key names another key",
    **EMBEDDINGS,
  },
  "varm": {"PCs": f"the loadings of an embedding {ANALYSIS}"},
  "obsp": GRAPHS,
  "varp": {},
  "layers": {
    "counts": "whole numbers from 0 to 6 in the Stereo-seq files, the same as X, which are not the raw counts",
    "raw_counts": "the raw counts of the Stereo-seq files, kept with --counts_layer raw_counts",
  },
  "raw": {"X": "a copy of X in the seqFISH file, kept with --counts_layer raw"},
}
# the keys of the labels file (`--input_labels`) that the loader leaves out: it only takes the labels column. The one
# labels file is the squidpy version of the Slide-seqV2 hippocampus puck, a re-analysis of the beads.
REANALYSIS = "of the re-analysis of the labels file"
LABELS_DROPPED = {
  "obs": {
    "barcode": "the barcode of the bead, which is its obs name",
    "x": "a coordinate of the bead; the coordinates come from the input",
    "y": "a coordinate of the bead; the coordinates come from the input",
    "leiden": f"a computed clustering {REANALYSIS}",
    **{
      key: f"a quality-control statistic {REANALYSIS}"
      for key in [
        "n_genes_by_counts", "log1p_n_genes_by_counts", "total_counts", "log1p_total_counts",
        "pct_counts_in_top_50_genes", "pct_counts_in_top_100_genes", "pct_counts_in_top_200_genes",
        "pct_counts_in_top_500_genes", "total_counts_MT", "log1p_total_counts_MT", "pct_counts_MT", "n_counts",
      ]
    },
  },
  "var": {
    key: f"a statistic of the genes {REANALYSIS}"
    for key in [
      "MT", "n_cells_by_counts", "mean_counts", "log1p_mean_counts", "pct_dropout_by_counts", "total_counts",
      "log1p_total_counts", "n_cells", "highly_variable", "highly_variable_rank", "means", "variances",
      "variances_norm", "dispersions", "dispersions_norm",
    ]
  },
  "uns": {
    **{key: f"the parameters of a step {REANALYSIS}" for key in UNS_ANALYSIS if key not in ["moranI", "leiden_colors"]},
    "moranI": f"the spatial autocorrelation of each gene {REANALYSIS}",
    "leiden_colors": COLOURS,
    "cluster_colors": COLOURS,
  },
  "obsm": {
    "spatial": "the coordinates of the beads; the coordinates come from the input",
    "X_pca": f"an embedding {REANALYSIS}",
    "X_umap": f"an embedding {REANALYSIS}",
    "deconvolution_results": f"the estimated cell type proportions of each bead {REANALYSIS}",
  },
  "varm": {"PCs": f"the loadings of an embedding {REANALYSIS}"},
  "obsp": {key: f"a neighbour graph {REANALYSIS}" for key in GRAPHS},
  "varp": {},
  "layers": {},
  "raw": {"X": f"normalised values {REANALYSIS}; the counts come from the input"},
}
# the obs columns with the total counts of each observation, which the row sums of the counts must equal
TOTALS = ["n_counts", "total_counts"]
# the feature type of genes in a file that scanpy read from the output of Space Ranger
GENE_EXPRESSION = "Gene Expression"


def provenance(item):
  return dataset_metadata.provenance_keys(item, ITEMS[item])


def has_cell_types():
  return par["cell_type_column"] is not None or par["input_labels"] is not None


def obs_columns():
  """The columns of the file that are kept under their own names: `--obs_columns` and the `--annotation_columns`."""
  return list(dict.fromkeys([*(par["obs_columns"] or []), *(par["annotation_columns"] or [])]))


def label_columns():
  """The columns of the file and of the labels file that hold labels or are kept."""
  return [par[key] for key in ["cell_type_column", "labels_column", "spatial_domain_column"] if par[key]] + obs_columns()


def argument_problems():
  """What is wrong with the arguments, all at once, before anything is read."""
  problems = dataset_metadata.check_arguments(par, ITEMS)
  if par["radius"] <= 0:
    problems.append(f"--radius must be positive, got {par['radius']}")
  if par["micrometers_per_unit"] is not None and par["micrometers_per_unit"] <= 0:
    problems.append(f"--micrometers_per_unit must be positive, got {par['micrometers_per_unit']}")

  # the items of every dataset, the items of none, and those that an argument says whether a dataset has
  for item in ALWAYS:
    problems += [f"--{key} is required: every dataset has {ITEMS[item].what}" for key in provenance(item) if par.get(key) is None]
  for item in ABSENT_ITEMS:
    problems += [
      f"--{key} is set, but an h5ad file of this loader has no {ITEMS[item].what}"
      for key in provenance(item) if par.get(key) is not None
    ]
  gated = {
    CELL_TYPE: (has_cell_types(), "--cell_type_column or --input_labels"),
    SPATIAL_DOMAIN: (par["spatial_domain_column"] is not None, "--spatial_domain_column"),
    **{item: (par["stain"] == stain, f"--stain {stain}") for stain, item in IMAGES.items()},
  }
  for item, (given, by) in gated.items():
    for key in provenance(item):
      if given and par.get(key) is None:
        problems.append(f"--{key} is required with {by}")
      if not given and par.get(key) is not None:
        problems.append(f"--{key} is given without {by}")

  if par["cell_type_column"] is not None and par["input_labels"] is not None:
    problems.append("--cell_type_column and --input_labels are both given; the cell types come from one of them")
  if (par["input_labels"] is None) != (par["labels_column"] is None):
    problems.append("--input_labels and --labels_column are only given together")
  if par["cell_type_missing"] and not has_cell_types():
    problems.append("--cell_type_missing is given without --cell_type_column or --input_labels")
  reserved = [column for column in obs_columns() if column in RESERVED]
  if reserved:
    problems.append(f"--obs_columns or --annotation_columns {reserved} would replace columns the loader writes")
  computed = [column for column in label_columns() if column in CLUSTERINGS]
  if computed:
    problems.append(
      f"--cell_type_column, --labels_column, --spatial_domain_column, --obs_columns or --annotation_columns names "
      f"{', '.join(dict.fromkeys(computed))}: computed clusterings are not kept"
    )
  return problems


def kept(adata):
  """Where the loader stores each key of the file that it keeps, given the arguments."""
  obs = {}
  if par["cell_type_column"] is not None:
    author = f", with the values of the file in obs['{AUTHOR_CELL_TYPE}']" if par["cell_type_missing"] else ""
    obs[par["cell_type_column"]] = f"obs['{CELL_TYPE}']{author}"
  if par["spatial_domain_column"] is not None:
    obs[par["spatial_domain_column"]] = f"obs['{SPATIAL_DOMAIN}']"
  obs |= {column: f"obs['{column}']" for column in obs_columns()}
  layers = {} if par["counts_layer"] in [None, RAW] else {par["counts_layer"]: "layers['counts']"}
  image = f"the high-resolution image, as {IMAGES[par['stain']]}" if par["stain"] else None
  return {
    "obs": obs,
    "var": {GENE_IDS: "var['feature_id'], and the index of var"},
    "uns": {"spatial": image} if image else {},
    "obsm": {par["coordinate_key"]: f"obsm['spatial'], and the centres of {REGIONS[par['observation_unit']]}"},
    "layers": layers,
    "raw": {"X": "layers['counts']"} if par["counts_layer"] == RAW else {},
  }


def account_for_keys(adata, keep, dropped, what):
  """Fail on a key of `adata` that the loader neither keeps nor drops; a key that a dataset keeps is not dropped."""
  dropped = {slot: {key: reason for key, reason in reasons.items() if key not in keep.get(slot, {})} for slot, reasons in dropped.items()}
  found = source_keys.keys(adata) | ({"raw": ["X"]} if adata.raw is not None else {})
  print(f">> The keys of {what}: {found}", flush=True)
  source_keys.check(found, keep, dropped)


def check_source(adata):
  """Check what the reasons of `DROPPED` say the loader checks."""
  if "in_tissue" in adata.obs and not (adata.obs["in_tissue"] == 1).all():
    raise ValueError(
      f"obs['in_tissue'] is not 1 for {spatialdata_utils.count(int((adata.obs['in_tissue'] != 1).sum()), 'spot')}: "
      "the file has spots outside the tissue"
    )
  if "feature_types" in adata.var and not (adata.var["feature_types"] == GENE_EXPRESSION).all():
    types = sorted(set(adata.var["feature_types"].astype(str)) - {GENE_EXPRESSION})
    raise ValueError(f"var['feature_types'] has features that are not genes: {types}")
  if "name" in adata.obs and not (adata.obs["name"].astype(str).to_numpy() == adata.obs_names.to_numpy()).all():
    raise ValueError("obs['name'] differs from the obs names")


def column(obs, name, where="obs"):
  if name not in obs:
    raise ValueError(f"{where} has no column '{name}'; it has {list(obs.columns)}")
  return obs[name]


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
  """The counts, as a sparse matrix of integers, and the genes they are of; fail when they are not counts."""
  layer, var = par["counts_layer"], adata.var
  if layer is None:
    matrix, where = adata.X, "X"
  elif layer == RAW:
    if adata.raw is None:
      raise ValueError("--counts_layer is 'raw', but the file has no .raw")
    matrix, where, var = adata.raw.X, ".raw.X", adata.raw.var
  elif layer in adata.layers:
    matrix, where = adata.layers[layer], f"layers['{layer}']"
  else:
    raise ValueError(f"The file has no layer '{layer}'; it has {list(adata.layers)}")
  if matrix is None:
    raise ValueError(f"The file has no {where}")
  counts = sp.csr_matrix(matrix)
  values = counts.data
  if not np.issubdtype(values.dtype, np.integer):
    if not np.isfinite(values).all():
      raise ValueError(f"The counts in {where} have missing or infinite values")
    fractional = values[values != np.round(values)]
    if len(fractional) > 0:
      raise ValueError(
        f"The counts in {where} are not whole numbers, e.g. {fractional[:5]}: they look normalised or transformed; "
        "--counts_layer says where the raw counts are"
      )
  if (values < 0).any():
    raise ValueError(f"The counts in {where} have negative values")
  if counts.nnz > 0 and values.max() > np.iinfo(np.int32).max:
    raise ValueError(f"The counts in {where} do not fit in 32-bit integers")
  print(f">> Counts from {where} ({values.dtype}), between {values.min(initial=0)} and {values.max(initial=0)}", flush=True)
  # the totals of the file were computed from its raw counts: whole numbers that are not those, such as rounded
  # transformed values, do not add up to them
  sums = np.asarray(counts.sum(axis=1), dtype=float).ravel()
  for name in [name for name in TOTALS if name in adata.obs]:
    totals = adata.obs[name].to_numpy(dtype=float)
    differ = ~np.isclose(sums, totals, rtol=1e-5, atol=0.5)
    if differ.any():
      raise ValueError(
        f"The row sums of the counts in {where} differ from obs['{name}'] for "
        f"{spatialdata_utils.count(int(differ.sum()), 'observation')}, e.g. {sums[differ][:3]} and {totals[differ][:3]}: "
        "they are not the counts of the file"
      )
    print(f">> The row sums of the counts in {where} equal obs['{name}']", flush=True)
  counts = counts.astype(np.int32)
  counts.eliminate_zeros()
  if counts.nnz == 0:
    raise ValueError(f"The counts in {where} are all zero")
  return counts, var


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
  print(f">> Reading the labels in '{par['input_labels']}'", flush=True)
  source = ad.read_h5ad(par["input_labels"])
  account_for_keys(source, {"obs": {par["labels_column"]: f"obs['{CELL_TYPE}']"}}, LABELS_DROPPED, "the labels file")
  obs = source.obs
  values = column(obs, par["labels_column"], where=f"obs of '{par['input_labels']}'")
  if obs.index.duplicated().any():
    raise ValueError(f"The labels file has duplicated obs names: {list(obs.index[obs.index.duplicated()][:5])}")
  matches = obs_names.isin(obs.index)
  print(f">> {matches.sum()} of {len(obs_names)} observations have a label in the labels file", flush=True)
  if not matches.any():
    raise ValueError("No obs name of the input matches one of the labels file")
  return values.astype(object).reindex(obs_names).to_numpy()


def make_obs(adata):
  """The annotations of the observations: the cell types, the spatial domains and the columns to keep."""
  obs = pd.DataFrame(index=adata.obs_names.astype(str))
  cell_types = None
  if par["cell_type_column"] is not None:
    cell_types = column(adata.obs, par["cell_type_column"]).to_numpy()
  elif par["input_labels"] is not None:
    cell_types = joined_labels(adata.obs_names)
  if cell_types is not None:
    obs[CELL_TYPE] = labels(cell_types, par["cell_type_missing"] or [])
    print(f">> Cell types: {obs[CELL_TYPE].value_counts(dropna=False).to_dict()}", flush=True)
    # the loader changed the values of the file, which are kept
    if par["cell_type_missing"]:
      obs[AUTHOR_CELL_TYPE] = labels(cell_types)
  if par["spatial_domain_column"] is not None:
    obs[SPATIAL_DOMAIN] = labels(column(adata.obs, par["spatial_domain_column"]).to_numpy())
    print(f">> Spatial domains: {obs[SPATIAL_DOMAIN].value_counts(dropna=False).to_dict()}", flush=True)
  for name in obs_columns():
    values = column(adata.obs, name)
    if isinstance(values.dtype, pd.CategoricalDtype):
      values = values.cat.remove_unused_categories()
    obs[name] = values.values
  return obs


def make_var(names, source):
  """The gene names and, when the file has them, the gene ids, which then are the index."""
  feature_name = names.astype(str).to_numpy()
  if GENE_IDS in source:
    feature_id = source[GENE_IDS].astype(str).to_numpy()
    var = pd.DataFrame({"feature_id": feature_id, "feature_name": feature_name}, index=feature_id)
  else:
    var = pd.DataFrame({"feature_name": feature_name}, index=feature_name)
  if var.index.duplicated().any():
    raise ValueError(f"The file has duplicated genes: {sorted(var.index[var.index.duplicated()])[:5]}")
  return var


def make_table(adata):
  if adata.obs_names.duplicated().any():
    raise ValueError(f"The file has duplicated obs names: {list(adata.obs_names[adata.obs_names.duplicated()][:5])}")
  counts, var = read_counts(adata)
  table = ad.AnnData(X=counts, obs=make_obs(adata), var=make_var(var.index, var))
  table.obsm["spatial"] = read_coordinates(adata)
  table = spatialdata_utils.filter_table(table, par, "observation")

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


def find_image(adata):
  """The library of `uns['spatial']` with its high-resolution image and scale factor, or None without an image."""
  libraries = adata.uns.get("spatial", {})
  with_images = {name: library for name, library in libraries.items() if "hires" in library.get("images", {})}
  if not with_images:
    return None
  if len(with_images) != 1:
    raise ValueError(f"uns['spatial'] has {len(with_images)} libraries with an image ({', '.join(with_images)}), expected one")
  return next(iter(with_images.items()))


def make_images(adata):
  """The high-resolution tissue image of `uns['spatial']`, in the full-resolution pixels of the coordinates."""
  found = find_image(adata)
  if found is None:
    if par["stain"] is not None:
      raise ValueError(f"--stain is {par['stain']}, but the file has no image in uns['spatial'][<library>]['images']['hires']")
    return {}
  library, spatial = found
  if par["stain"] is None:
    raise ValueError(
      f"The file has a tissue image in uns['spatial']['{library}']: --stain says what it shows, and the arguments of "
      "its item who made it"
    )
  scale = spatial.get("scalefactors", {}).get("tissue_hires_scalef")
  if scale is None:
    raise ValueError(f"uns['spatial']['{library}'] has no tissue_hires_scalef for its high-resolution image")
  hires = np.asarray(spatial["images"]["hires"])
  if hires.ndim != 3:
    raise ValueError(f"The high-resolution image has shape {hires.shape}, expected (y, x, channels)")
  name = IMAGES[par["stain"]]
  print(
    f">> Keeping the high-resolution image of '{library}' ({hires.shape[1]} x {hires.shape[0]} pixels, "
    f"{hires.dtype}) as '{name}', at {scale} pixels per full-resolution pixel",
    flush=True,
  )
  # three channels are red, green and blue, named as the Visium reader names them; other channels keep their numbers
  image = Image2DModel.parse(
    hires.transpose(2, 0, 1),
    dims=("c", "y", "x"),
    c_coords=RGB if hires.shape[2] == len(RGB) else None,
    transformations={"global": Scale([scale, scale], axes=("y", "x")).inverse()},
  )
  return {name: image}


spatialdata_utils.raise_problems(argument_problems(), "The arguments are invalid:")

print(f">> Reading '{par['input']}'", flush=True)
adata = ad.read_h5ad(par["input"])
print(adata, flush=True)
account_for_keys(adata, kept(adata), DROPPED, "the file")
check_source(adata)
adata = select_observations(adata)

print(">> Making the table", flush=True)
table = make_table(adata)
images = make_images(adata)

# a circle around every observation of the table, in its order, in the units of the coordinates
region = REGIONS[par["observation_unit"]]
print(f">> Making the {region}, of radius {par['radius']}", flush=True)
shapes = spatialdata_utils.circles(table.obsm["spatial"], table.obs_names, par["radius"])

sdata = sd.SpatialData(images=images, shapes={region: shapes}, tables={TABLE: table})
spatialdata_utils.set_dataset_attrs(sdata, par, micrometers_per_unit=par["micrometers_per_unit"])
spatialdata_utils.check_store(sdata, "The store is inconsistent:")

print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, Path(par["output"]))

print(">> Done", flush=True)
