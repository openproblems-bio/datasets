# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "lamindb[aws,bionty]==2.12.2",
#   "anndata==0.13.2",
#   "mudata==0.4.1",
#   "spatialdata==0.8.0",
#   "zarr==3.4.2",
#   "pyyaml",
# ]
# ///
"""Annotate LaminDB artifacts with everything the OpenProblems website shows about a dataset.

Run it after anything that published datasets to LaminDB, be it a Nextflow run or a script:

    uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --run <run uid>
    uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --key-prefix scrnaseq/
    uv run scripts/lamin/annotate_artifacts.py --instance openproblems/data-dev --artifact <uid> --spec src/api/file_raw.yaml

Validation stays in OpenProblems (`validate_dataset`); this records the result in LaminDB, so
the hub page and the website can be rendered from the instance alone:

* a schema generated from the `src/api` file format, with every slot (`obs`, `var`, `uns`,
  `layers`, `obsm`, ...), so the structure of the file is documented next to the data
* ontology terms of the `*_ontology_term_id` columns, linked through bionty
* the `dataset_*` metadata and processing parameters as feature values
* the actual structure of the store (slot, name, dtype, shape) and cell counts per category
* references from the bibliography, with their DOI, and the modality
* the `repr()` of the AnnData, MuData or SpatialData object, built from the metadata of the store
* for a SpatialData store, what ground truth it carries (`src/utils/spatial_ground_truth.py`)

For an AnnData or SpatialData store, only metadata, `obs`, `var`, `uns` and the store's attrs
are read, straight from where the artifact is stored, so this works for datasets of any size.
lamindb loads a MuData store into memory to validate it. Annotating is idempotent: artifacts
that already have the schema of their file format are skipped, and those annotated before the
`repr` feature existed only get that.

Each file format has its own reader for the structure and summary of a store: `anndata_zarr`,
`mudata_zarr` and `spatialdata_zarr` exist, data frames and JSON/YAML get one later.
"""

import argparse
import re
import sys
import unicodedata
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import bionty as bt
import lamindb as ln
import mudata
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml
import zarr
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[2]
BIB_PATH = REPO_ROOT / "common/library.bib"
PROJECT = "openproblems-bio/datasets"

sys.path.insert(0, str(REPO_ROOT / "src/utils"))
import spatial_ground_truth  # noqa: E402
from spatial_ground_truth import TABLE  # noqa: E402

# file format of each file, by the last part of its key
SPECS = {
  "raw.anndata.zarr": "src/api/file_raw.yaml",
  "normalized.anndata.zarr": "src/api/file_normalized.yaml",
  "hvg.anndata.zarr": "src/api/file_hvg.yaml",
  "pca.anndata.zarr": "src/api/file_pca.yaml",
  "dataset.anndata.zarr": "src/api/file_common_dataset.yaml",
  "raw.mudata.zarr": "src/api/file_multimodal_raw.yaml",
  "dataset.mudata.zarr": "src/api/file_multimodal_dataset.yaml",
  "raw.spatialdata.zarr": "src/api/file_spatial_raw.yaml",
  "dataset.spatialdata.zarr": "src/api/file_spatial_dataset.yaml",
}

# modalities, by the first part of a key
MODALITIES = ["scrnaseq", "multimodal", "spatial"]

# spec types to lamindb dtypes
DTYPES = {
  "string": str,
  "categorical": str,
  "integer": int,
  "long": int,
  "double": float,
  "float": float,
  "boolean": bool,
  "object": dict,
  "dataframe": dict,
  "anndata": dict,
}

# obs columns validated against an ontology, as in the CELLxGENE schema
ONTOLOGY_COLUMNS = {
  "assay_ontology_term_id": "cat[bionty.ExperimentalFactor.ontology_id]",
  "cell_type_ontology_term_id": "cat[bionty.CellType.ontology_id]",
  "development_stage_ontology_term_id": "cat[bionty.DevelopmentalStage.ontology_id]",
  # CELLxGENE uses PATO:0000461 ("normal") next to MONDO diseases
  "disease_ontology_term_id": "cat[bionty.Disease.ontology_id|bionty.Phenotype.ontology_id]",
  "organism_ontology_term_id": "cat[bionty.Organism.ontology_id]",
  "self_reported_ethnicity_ontology_term_id": "cat[bionty.Ethnicity.ontology_id]",
  "sex_ontology_term_id": "cat[bionty.Phenotype.ontology_id]",
  "tissue_ontology_term_id": "cat[bionty.Tissue.ontology_id]",
  "tissue_general_ontology_term_id": "cat[bionty.Tissue.ontology_id]",
}

# registries in which to create the placeholder terms CELLxGENE uses ("unknown", "na")
PLACEHOLDER_REGISTRIES = {
  "cell_type_ontology_term_id": bt.CellType,
  "development_stage_ontology_term_id": bt.DevelopmentalStage,
  "self_reported_ethnicity_ontology_term_id": bt.Ethnicity,
  "sex_ontology_term_id": bt.Phenotype,
}

# obs columns of which the number of cells per category is stored
COUNT_COLUMNS = [
  "assay", "cell_type", "development_stage", "disease", "donor_id", "organism",
  "self_reported_ethnicity", "sex", "tissue", "tissue_general", "batch", "spatial_domain",
]

CURATED_SLOTS = ["obs", "var", "uns"]
ANNDATA_SLOTS = ["X", "obs", "var", "layers", "obsm", "obsp", "varm", "varp", "uns"]
# slots of the MuData object itself; its var is the concatenation of the modalities' var
MUDATA_SLOTS = ["obs", "obsm", "obsp", "uns"]
# slots of a SpatialData itself: its attrs, the elements of each category and its coordinate
# systems; its tables have the slots of an AnnData
SPATIAL_ELEMENTS = ["images", "labels", "points", "shapes"]
ELEMENT_CATEGORIES = [*SPATIAL_ELEMENTS, "tables"]
SPATIALDATA_SLOTS = ["attrs", *ELEMENT_CATEGORIES, "coordinate_systems"]
SPATIALDATA_CURATED_SLOTS = ["attrs", f"tables:{TABLE}:obs", f"tables:{TABLE}:var"]
# the attrs of a SpatialData hold what uns holds in an AnnData, so they share its features
FEATURE_TYPES = {"attrs": "uns"}
OTYPES = {"anndata_zarr": "AnnData", "mudata_zarr": "MuData", "spatialdata_zarr": "SpatialData"}
ROOT_TYPE = "OpenProblems"


def load_spec(path):
  """Read a `src/api` file spec, resolving `__merge__` like viash does."""
  path = Path(path)
  spec = yaml.safe_load(path.read_text())
  parent = spec.pop("__merge__", None)
  if parent is None:
    return spec
  return _merge(load_spec((path.parent / parent).resolve()), spec)


def _merge(a, b):
  if isinstance(a, dict) and isinstance(b, dict):
    return {**a, **{k: _merge(a[k], v) if k in a else v for k, v in b.items()}}
  if isinstance(a, list) and isinstance(b, list):
    return a + b
  return b


# --- registries ----------------------------------------------------------------------------

def _get_or_create(registry, **fields):
  record = registry.filter(**fields).one_or_none()
  return record if record is not None else registry(**fields).save()


def _feature_type(name):
  """Features are grouped per slot, since e.g. `dataset_id` means something else in obs and uns."""
  root = _get_or_create(ln.Feature, name=ROOT_TYPE, is_type=True)
  return _get_or_create(ln.Feature, name=name, is_type=True, type=root)


def _feature(name, dtype, type_name, description=None):
  ftype = _feature_type(type_name)
  feature = ln.Feature.filter(name=name, type=ftype).one_or_none()
  if feature is None:
    feature = ln.Feature(name=name, dtype=dtype, type=ftype, description=description).save()
  return feature


def _spec_feature(item, slot):
  name = item["name"]
  type_name = FEATURE_TYPES.get(slot, slot)
  if type_name == "obs" and name in ONTOLOGY_COLUMNS:
    dtype = ONTOLOGY_COLUMNS[name]
  elif type_name == "uns" and item.get("multiple"):
    dtype = list[DTYPES[item["type"]]]
  else:
    dtype = DTYPES[item["type"]]
  feature = _feature(name, dtype, type_name, (item.get("description") or "").strip() or None)
  return feature if item.get("required", True) else feature.with_config(optional=True)


def slot_items(fmt):
  """The slots of a format with their items, keyed `<slot>` or, for a MuData modality, `<modality>:<slot>`.

  A SpatialData has `attrs`, a slot per element category listing its elements, and
  `coordinate_systems`; the columns of a points or shapes element are `<category>:<element>`, and
  the slots of a table `tables:<table>:<slot>`.
  """
  if fmt["type"] == "spatialdata_zarr":
    slots = _slot_items(fmt, SPATIALDATA_SLOTS)
    for category in ["points", "shapes"]:
      for element in fmt.get(category) or []:
        key = f"{category}:{element['name']}"
        slots.update(_slot_items({key: element.get("columns")}, [key]))
    for table in fmt.get("tables") or []:
      slots.update(_slot_items(table, ANNDATA_SLOTS, prefix=f"tables:{table['name']}:"))
    return slots
  if fmt["type"] != "mudata_zarr":
    return _slot_items(fmt, ANNDATA_SLOTS)
  slots = _slot_items(fmt, MUDATA_SLOTS)
  for modality, mod_fmt in (fmt.get("mod") or {}).items():
    slots.update(_slot_items(mod_fmt, ANNDATA_SLOTS, prefix=f"{modality}:"))
  return slots


def _slot_items(fmt, slot_names, prefix=""):
  return {
    f"{prefix}{slot}": (slot, items)
    for slot, items in fmt.items()
    if slot in slot_names and isinstance(items, list) and items
  }


def slot_schema_name(slot, items):
  """Name a slot schema after its contents.

  LaminDB identifies a schema by its features, not its name, so formats and modalities with
  the same slot share one schema, which a name like `Raw dataset: obs` would misdescribe.
  """
  names = sorted(item["name"] for item in items)
  return f"{slot}: {', '.join(names)}" if len(names) <= 4 else f"{slot}: {len(names)} features"


def _schema_name(spec, spec_path):
  return spec.get("label") or Path(spec_path).stem


def spec_schemas(spec_path):
  """Turn a file spec into a LaminDB schema with every slot (`<modality>:<slot>` for a MuData modality)."""
  spec = load_spec(spec_path)
  fmt = spec["info"]["format"]
  slots = {
    key: ln.Schema(
      name=slot_schema_name(slot, items),
      features=[_spec_feature(item, slot) for item in items],
      otype="DataFrame" if slot in ("obs", "var") else None,
    ).save()
    for key, (slot, items) in slot_items(fmt).items()
  }
  full = ln.Schema(
    name=_schema_name(spec, spec_path),
    otype=OTYPES[fmt["type"]],
    slots=slots,
    description=(spec.get("summary") or "").strip() or None,
  ).save()
  return spec, full


def curated_slot_names(format_type, modalities=None):
  """The slots lamindb can curate; of a MuData, only those of the modalities a dataset has."""
  if format_type == "spatialdata_zarr":
    return SPATIALDATA_CURATED_SLOTS
  return CURATED_SLOTS + [f"{m}:{slot}" for m in (modalities or []) for slot in CURATED_SLOTS]


def curated_schema(full, format_type, modalities=None):
  """The slots of a format's schema that lamindb can curate."""
  names = curated_slot_names(format_type, modalities)
  slots = {key: schema for key, schema in full.slots.items() if key in names}
  suffix = f": {', '.join(modalities)}" if modalities else ""
  return ln.Schema(name=f"{full.name} (curated slots{suffix})", otype=full.otype, slots=slots).save()


# --- reading a store -----------------------------------------------------------------------

def _open_group(path, use_consolidated=None):
  """Open a zarr store where it is stored, without downloading it."""
  if getattr(path, "protocol", "") in ("", "file", "local"):
    return zarr.open_group(str(path), mode="r", use_consolidated=use_consolidated)
  store = zarr.storage.FsspecStore.from_upath(path, read_only=True)
  return zarr.open_group(store, mode="r", use_consolidated=use_consolidated)


def _open_store(artifact):
  """Open the zarr store of an artifact where it is stored, without downloading it."""
  return _open_group(artifact.path)


def _describe_element(node):
  """Type, dtype and shape of an element in an anndata zarr store, from its metadata only."""
  if isinstance(node, zarr.Array):
    return {"type": node.attrs.get("encoding-type", "array"), "dtype": str(node.dtype), "shape": list(node.shape)}
  encoding = node.attrs.get("encoding-type")
  if encoding in ("csr_matrix", "csc_matrix"):
    return {"type": encoding, "dtype": str(node["data"].dtype), "shape": list(node.attrs["shape"])}
  if encoding == "categorical":
    return {
      "type": "categorical",
      "dtype": str(node["categories"].dtype),
      "shape": list(node["codes"].shape),
      "n_categories": node["categories"].shape[0],
    }
  if encoding and encoding.startswith("nullable-"):
    return {"type": encoding, "dtype": str(node["values"].dtype), "shape": list(node["values"].shape)}
  if encoding == "dataframe":
    # the index is an array, or a group for nullable strings and categoricals
    n_rows = _describe_element(node[node.attrs["_index"]])["shape"][0]
    return {"type": "dataframe", "shape": [n_rows, len(node.attrs["column-order"])]}
  return {"type": encoding or "dict", "keys": sorted(node.keys())}


def _anndata_structure(root, spec, slots=ANNDATA_SLOTS):
  """Per slot, the name, type, dtype and shape of each element, with the description from the spec."""
  fmt = spec["info"]["format"]
  structure = {}
  for slot in slots:
    if slot not in root:
      continue
    descriptions = {item["name"]: (item.get("description") or "").strip() for item in fmt.get(slot, []) or [] if isinstance(item, dict)}
    if slot == "X":
      structure["X"] = [{"name": "X", **_describe_element(root["X"])}]
      continue
    group = root[slot]
    names = group.attrs["column-order"] if slot in ("obs", "var") else sorted(group.keys())
    structure[slot] = [
      {"name": name, **_describe_element(group[name]), "description": descriptions.get(name)}
      for name in names
    ]
  return structure


def _anndata_summary(root, structure):
  """Dataset-level numbers and counts that are shown next to the data."""
  obs = ad.io.read_elem(root["obs"])
  var = ad.io.read_elem(root["var"])
  uns = ad.io.read_elem(root["uns"]) if "uns" in root else {}
  summary = {"n_vars": int(var.shape[0])}
  for column, feature in [("donor_id", "n_donors"), ("batch", "n_batches")]:
    if column in obs:
      summary[feature] = int(obs[column].nunique())
  if "hvg" in var:
    summary["n_hvg"] = int(var["hvg"].sum())
  obsm = {item["name"]: item for item in structure.get("obsm", [])}
  if "X_pca" in obsm:
    summary["n_pca_components"] = int(obsm["X_pca"]["shape"][1])
  knn_params = uns.get("knn", {}).get("params", {})
  if "n_neighbors" in knn_params:
    summary["knn_n_neighbors"] = int(knn_params["n_neighbors"])
  summary["obs_counts"] = {
    column: {str(k): int(v) for k, v in obs[column].value_counts().items()}
    for column in COUNT_COLUMNS
    if column in obs
  }
  return obs, summary, uns


def _mudata_structure(root, spec):
  """The structure of the MuData object itself, and of each modality."""
  mod_fmts = spec["info"]["format"].get("mod") or {}
  structure = _anndata_structure(root, spec, slots=MUDATA_SLOTS)
  structure["mod"] = {
    modality: _anndata_structure(root["mod"][modality], {"info": {"format": mod_fmts.get(modality) or {}}})
    for modality in root["mod"].attrs.get("mod-order", sorted(root["mod"].keys()))
  }
  return structure


def _mudata_summary(root, structure):
  """Dataset-level numbers from the global obs, and per modality its size and processing."""
  obs = ad.io.read_elem(root["obs"])
  uns = ad.io.read_elem(root["uns"]) if "uns" in root else {}
  modalities = {}
  for modality, mod_structure in structure["mod"].items():
    var = ad.io.read_elem(root["mod"][modality]["var"])
    mod_uns = ad.io.read_elem(root["mod"][modality]["uns"]) if "uns" in root["mod"][modality] else {}
    info = {"n_vars": int(var.shape[0])}
    if "hvg" in var:
      info["n_hvg"] = int(var["hvg"].sum())
    obsm = {item["name"]: item for item in mod_structure.get("obsm", [])}
    if "X_svd" in obsm:
      info["n_svd_components"] = int(obsm["X_svd"]["shape"][1])
    if "normalization_id" in mod_uns:
      info["normalization_id"] = str(mod_uns["normalization_id"])
    modalities[modality] = info
  summary = {"n_vars": sum(info["n_vars"] for info in modalities.values()), "modalities": modalities}
  for column, feature in [("donor_id", "n_donors"), ("batch", "n_batches")]:
    if column in obs:
      summary[feature] = int(obs[column].nunique())
  summary["obs_counts"] = {
    column: {str(k): int(v) for k, v in obs[column].value_counts().items()}
    for column in COUNT_COLUMNS
    if column in obs
  }
  return obs, summary, uns


def _skeleton_frame(group):
  """A data frame with the index and columns of a stored one, and no values."""
  index = pd.Index(ad.io.read_elem(group[group.attrs["_index"]]))
  columns = list(group.attrs["column-order"])
  return pd.DataFrame(np.zeros((len(index), len(columns)), dtype=bool), index=index, columns=columns)


def _members(group):
  """The members of a group in the order zarr lists them when the store has consolidated metadata.

  Without it, zarr lists them in the order their metadata arrives, so they are sorted the way
  zarr sorts them when it consolidates a store.
  """
  if group.metadata.consolidated_metadata is not None:
    return list(group)
  return sorted(group, key=lambda name: unicodedata.normalize("NFKC", name).casefold())


def _skeleton_slots(group, n_obs, n_vars):
  """Every key of the mappings in a store, each holding an empty array of the right shape."""
  empty = {
    "obsm": np.zeros((n_obs, 0)),
    "varm": np.zeros((n_vars, 0)),
    "obsp": sparse.csr_matrix((n_obs, n_obs)),
    "varp": sparse.csr_matrix((n_vars, n_vars)),
    "layers": sparse.csr_matrix((n_obs, n_vars)),
    "uns": {},
  }
  return {slot: dict.fromkeys(_members(group[slot]), value) for slot, value in empty.items() if slot in group}


def _anndata_skeleton(group):
  """The AnnData in a store, with its shape and keys but without its data."""
  obs = _skeleton_frame(group["obs"])
  var = _skeleton_frame(group["var"])
  slots = _skeleton_slots(group, len(obs), len(var))
  # mudata writes a modality without X as an element of encoding type `null`
  has_X = "X" in group and group["X"].attrs.get("encoding-type") != "null"
  X = sparse.csr_matrix((len(obs), len(var))) if has_X else None
  return ad.AnnData(X=X, obs=obs, var=var, **slots)


def _anndata_repr(root):
  """What `repr(anndata.read_zarr(...))` prints for a store, without reading its data."""
  return repr(_anndata_skeleton(root))


def _mudata_repr(root):
  """What `repr(mudata.read_zarr(...))` prints for a store, without reading its data.

  MuData aligns the global obs and var with those of the modalities, so the skeletons have
  their actual indices.
  """
  mods = {modality: _anndata_skeleton(root["mod"][modality]) for modality in _members(root["mod"])}
  order = root["mod"].attrs.get("mod-order")
  if order is not None and all(modality in mods for modality in order):
    mods = {modality: mods[modality] for modality in order}
  obs = _skeleton_frame(root["obs"])
  var = _skeleton_frame(root["var"])
  slots = _skeleton_slots(root, len(obs), len(var))
  # which rows of a modality each global row is, for obs and var names that aren't unique
  maps = {slot: ad.io.read_elem(root[slot]) for slot in ["obsmap", "varmap"] if slot in root}
  return repr(mudata.MuData(mods, obs=obs, var=var, axis=root.attrs.get("axis", 0), **slots, **maps))


def _anndata_modalities(root):
  return None


def _mudata_modalities(root):
  return list(root["mod"].attrs.get("mod-order", sorted(root["mod"].keys())))


@dataclass
class SpatialStore:
  """A SpatialData store: its zarr metadata, and its path for the parquet files of the points and shapes."""

  root: zarr.Group
  path: Path
  _parquet: dict = field(default_factory=dict)

  def parquet(self, category, name):
    """Columns and number of rows of a points or shapes element, from the footers of its parquet files."""
    if (category, name) not in self._parquet:
      path = self.path / category / name / f"{category}.parquet"
      # dask writes points as a directory of parts, geopandas writes shapes as one file
      files = sorted((file for file in path.iterdir() if file.name.endswith(".parquet")), key=lambda file: file.name) if path.is_dir() else [path]
      footers = []
      for file in files:
        with file.open("rb") as f:
          footers.append(pq.read_metadata(f))
      schema = footers[0].schema.to_arrow_schema()
      index = [column for column in (schema.pandas_metadata or {}).get("index_columns", []) if isinstance(column, str)]
      self._parquet[category, name] = {
        "n_rows": sum(footer.num_rows for footer in footers),
        "columns": [{"name": column.name, "dtype": str(column.type)} for column in schema if column.name not in index],
      }
    return self._parquet[category, name]


def open_spatialdata(path, use_consolidated=None):
  return SpatialStore(_open_group(path, use_consolidated), path)


def _open_spatialdata_artifact(artifact):
  return open_spatialdata(artifact.path)


def _elements(root, category):
  return _members(root[category]) if category in root else []


def _multiscales(group):
  # NGFF 0.5 (zarr v3) nests its metadata under `ome`
  attrs = group.attrs.asdict()
  return attrs.get("ome", attrs)["multiscales"][0]


def _coordinate_systems(group, category):
  """The coordinate systems an element has a transformation to, from its metadata."""
  if category in ("images", "labels"):
    transformations = _multiscales(group)["coordinateTransformations"]
  else:
    transformations = group.attrs["coordinateTransformations"]
  return list(dict.fromkeys(transformation["output"]["name"] for transformation in transformations))


def _raster(group):
  """Axes, dtype and the shape of each scale of an image or labels element."""
  multiscales = _multiscales(group)
  scales = [group[dataset["path"]] for dataset in multiscales["datasets"]]
  dims = "".join(axis["name"] for axis in multiscales["axes"])
  return dims, str(scales[0].dtype), [tuple(scale.shape) for scale in scales]


def _spatialdata_attrs(root):
  """The attrs of the store, without the version that SpatialData keeps in them."""
  return {key: value for key, value in root.attrs.asdict().items() if key != "spatialdata_attrs"}


def _n_annotations(obs, column):
  if column not in obs.attrs["column-order"]:
    return 0
  return spatial_ground_truth.count_annotations(pd.Series(ad.io.read_elem(obs[column])).dropna())


def _spatialdata_inventory(store):
  """What `spatialdata_utils.inventory` lists for a store, from its metadata and the footers of its parquet files."""
  root = store.root
  elements = {category: _elements(root, category) for category in ELEMENT_CATEGORIES}
  table = root["tables"][TABLE]
  region = ad.io.read_elem(table["uns"]["spatialdata_attrs"])["region"]
  return {
    "attrs": _spatialdata_attrs(root),
    "images": elements["images"],
    "labels": elements["labels"],
    "points": {name: [column["name"] for column in store.parquet("points", name)["columns"]] for name in elements["points"]},
    "shapes": elements["shapes"],
    "table": {
      "obs_columns": list(table["obs"].attrs["column-order"]),
      "regions": [region] if isinstance(region, str) else [str(name) for name in region],
      "n_cell_types": _n_annotations(table["obs"], "cell_type"),
      "n_spatial_domains": _n_annotations(table["obs"], "spatial_domain"),
      "n_obs": _describe_element(table["obs"])["shape"][0],
    },
    "coordinate_systems": {
      name: _coordinate_systems(root[category][name], category)
      for category in SPATIAL_ELEMENTS
      for name in elements[category]
    },
  }


def _spatialdata_structure(store, spec):
  """Per category, each element with its shape and coordinate systems, and the structure of each table."""
  fmt = spec["info"]["format"]
  root = store.root
  structure = {}
  for category in SPATIAL_ELEMENTS:
    descriptions = {item["name"]: (item.get("description") or "").strip() for item in fmt.get(category) or []}
    items = []
    for name in _elements(root, category):
      group = root[category][name]
      if category in ("images", "labels"):
        dims, dtype, shapes = _raster(group)
        item = {"type": "DataTree" if len(shapes) > 1 else "DataArray", "dims": dims, "dtype": dtype, "shapes": [list(shape) for shape in shapes]}
      else:
        parquet = store.parquet(category, name)
        item = {"type": category, "n_rows": parquet["n_rows"], "columns": parquet["columns"]}
      items.append({"name": name, **item, "coordinate_systems": _coordinate_systems(group, category), "description": descriptions.get(name)})
    if items:
      structure[category] = items
  table_fmts = {table["name"]: table for table in fmt.get("tables") or []}
  structure["tables"] = {
    name: _anndata_structure(root["tables"][name], {"info": {"format": table_fmts.get(name) or {}}})
    for name in _elements(root, "tables")
  }
  return structure


def _spatialdata_summary(store, structure):
  """The summary of the table, the ground truth the dataset carries, its number of transcripts
  and the size of its images; the attrs hold the dataset metadata."""
  obs, summary, _ = _anndata_summary(store.root["tables"][TABLE], structure["tables"][TABLE])
  inventory = _spatialdata_inventory(store)
  summary.update(spatial_ground_truth.flags(inventory))
  if "transcripts" in inventory["points"]:
    summary["n_transcripts"] = store.parquet("points", "transcripts")["n_rows"]
  if "images" in structure:
    summary["image_shapes"] = {item["name"]: item["shapes"][0] for item in structure["images"]}
  return obs, summary, inventory["attrs"]


def _natural_keys(name):
  """Sort key of SpatialData, which puts `image10` after `image9`."""
  return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", name)]


def _element_repr(store, category, name):
  group = store.root[category][name]
  if category in ("images", "labels"):
    dims, _, shapes = _raster(group)
    if len(shapes) == 1:
      return f"DataArray[{dims}] {shapes[0]}"
    return f"DataTree[{dims}] {', '.join(map(str, shapes))}"
  if category == "tables":
    return f"AnnData ({_describe_element(group['obs'])['shape'][0]}, {_describe_element(group['var'])['shape'][0]})"
  parquet = store.parquet(category, name)
  shape = f"({parquet['n_rows']}, {len(parquet['columns'])})"
  if category == "points":
    return f"DataFrame with shape: {shape} ({len(group.attrs['axes'])}D points)"
  return f"GeoDataFrame shape: {shape} (2D shapes)"


def _spatialdata_repr(store):
  """What `repr(spatialdata.read_zarr(...))` prints for a store, without its path and without reading its data."""
  root = store.root
  elements = {category: sorted(_elements(root, category), key=_natural_keys) for category in ELEMENT_CATEGORIES}
  categories = [category for category in ELEMENT_CATEGORIES if elements[category]]
  lines = ["SpatialData object"]
  for i, category in enumerate(categories):
    last = i == len(categories) - 1
    lines.append(f"{'└──' if last else '├──'} {category.capitalize()}")
    for j, name in enumerate(elements[category]):
      branch = "└──" if j == len(elements[category]) - 1 else "├──"
      lines.append(f"{'  ' if last else '│ '}    {branch} {name!r}: {_element_repr(store, category, name)}")

  # the elements in each coordinate system, by category
  systems = {}
  for category in SPATIAL_ELEMENTS:
    for name in elements[category]:
      for system in _coordinate_systems(root[category][name], category):
        systems.setdefault(system, []).append(f"{name} ({category.capitalize()})")
  descriptions = [
    f"    ▸ {system!r}, with elements:\n        {', '.join(systems[system])}"
    for system in sorted(systems, key=_natural_keys)
  ]
  return "\n".join(lines) + "\nwith coordinate systems:\n" + "\n".join(descriptions)


def _spatialdata_modalities(store):
  return None


def _anndata_curator(store, schema, artifact):
  # the curator opens an artifact in remote storage instead of loading it
  return ln.curators.AnnDataCurator(artifact, schema)


def _mudata_curator(store, schema, artifact):
  # lamindb loads a MuData artifact into memory to curate it, rather than streaming it
  return ln.curators.MuDataCurator(artifact, schema)


def _spatialdata_curator(store, schema, artifact):
  """A curator of the attrs and the table's obs and var, tied to the artifact.

  Given an artifact, lamindb loads the whole store into memory, images and transcripts
  included. The curator gets a SpatialData with only these instead, read from the store, and
  is tied to the artifact the way lamindb ties a curator of a data frame it scanned with polars.
  """
  # only SpatialData stores need it, so the scripts that annotate other formats can do without
  import spatialdata as sd

  group = store.root["tables"][TABLE]
  table = ad.AnnData(obs=ad.io.read_elem(group["obs"]), var=ad.io.read_elem(group["var"]), uns=ad.io.read_elem(group["uns"]))
  with warnings.catch_warnings():
    # the element the table annotates is left out on purpose
    warnings.filterwarnings("ignore", message="The table is annotating")
    sdata = sd.SpatialData(tables={TABLE: table}, attrs=_spatialdata_attrs(store.root))
  curator = ln.curators.SpatialDataCurator(sdata, schema)
  curator._artifact = artifact
  return curator


# how to read each file format; `metadata_slot` holds the dataset metadata, `obs_slot` the obs
# with ontology terms
FORMATS = {
  "anndata_zarr": {
    "open": _open_store,
    "structure": _anndata_structure,
    "summary": _anndata_summary,
    "repr": _anndata_repr,
    "modalities": _anndata_modalities,
    "curator": _anndata_curator,
    "metadata_slot": "uns",
    "obs_slot": "obs",
  },
  "mudata_zarr": {
    "open": _open_store,
    "structure": _mudata_structure,
    "summary": _mudata_summary,
    "repr": _mudata_repr,
    "modalities": _mudata_modalities,
    "curator": _mudata_curator,
    "metadata_slot": "uns",
    "obs_slot": "obs",
  },
  "spatialdata_zarr": {
    "open": _open_spatialdata_artifact,
    "structure": _spatialdata_structure,
    "summary": _spatialdata_summary,
    "repr": _spatialdata_repr,
    "modalities": _spatialdata_modalities,
    "curator": _spatialdata_curator,
    "metadata_slot": "attrs",
    "obs_slot": f"tables:{TABLE}:obs",
  },
}


# --- annotating ----------------------------------------------------------------------------

def _register_organisms(ontology_ids):
  """Register the species itself for each organism term.

  Ensembl lists mouse strains under the same NCBI Taxonomy term as mouse, so bionty can't
  pick a record, and lamindb then loops forever saving the duplicates.
  """
  for ontology_id in ontology_ids:
    if bt.Organism.filter(ontology_id=ontology_id).exists():
      continue
    records = bt.Organism.from_source(ontology_id=ontology_id)
    if isinstance(records, list):
      records = min(records, key=lambda record: len(record.name))
    records.save()


def _register_missing_terms(registry, column, values, obs):
  """Register terms that are not in the default ontology of a registry.

  Mouse development stages are in MmusDv rather than the default HsapDv, so other sources
  are tried first. What's left are CELLxGENE placeholders ("unknown", "na"), which get the
  label of the matching obs column as name.
  """
  label_column = column.removesuffix("_ontology_term_id")
  labels = dict(zip(obs[column].astype(str), obs[label_column].astype(str))) if label_column in obs else {}
  sources = bt.Source.filter(entity=f"bionty.{registry.__name__}").order_by("-currently_used")
  for value in values:
    record = None
    for source in sources:
      try:
        record = registry.from_source(ontology_id=value, source=source, mute=True)
      except Exception:
        record = None
      if record is not None and not isinstance(record, list):
        break
      record = None
    if record is None:
      record = registry(name=labels.get(value, value), ontology_id=value, description="CELLxGENE placeholder term")
    record.save()


def _curate(artifact, store, curated_schema, fmt, obs):
  """Validate obs/var/uns (or attrs) with lamindb and link the ontology terms."""
  if "organism_ontology_term_id" in obs:
    _register_organisms(obs["organism_ontology_term_id"].unique())
  curator = fmt["curator"](store, curated_schema, artifact)
  try:
    curator.validate()
  except ln.errors.ValidationError:
    for column, values in curator.slots[fmt["obs_slot"]].cat.non_validated.items():
      registry = PLACEHOLDER_REGISTRIES.get(column)
      if registry is None:
        raise
      _register_missing_terms(registry, column, values, obs)
    curator.validate()
  curator.save_artifact()


def _bib_entry(bib_text, key):
  match = re.search(r"@\w+\s*\{\s*" + re.escape(key) + r"\s*,(.*?)\n\}", bib_text, flags=re.S)
  if match is None:
    return None
  fields = {}
  for field, value in re.findall(r"(\w+)\s*=\s*\{((?:[^{}]|\{[^{}]*\})*)\}", match.group(1)):
    fields[field.lower()] = re.sub(r"[{}]", "", " ".join(value.split()))
  return fields


def _link_references(artifact, keys, bib_path):
  bib_text = Path(bib_path).read_text()
  for key in keys:
    entry = _bib_entry(bib_text, key)
    if entry is None:
      print(f"  reference '{key}' not found in {bib_path}")
      continue
    doi = entry.get("doi")
    reference = ln.Reference.filter(doi=doi).one_or_none() if doi else None
    if reference is None:
      reference = ln.Reference.filter(abbr=key).one_or_none()
    if reference is None:
      reference = ln.Reference(
        name=entry.get("title", key),
        abbr=key,
        doi=doi,
        url=entry.get("url") or (f"https://doi.org/{doi}" if doi else None),
      ).save()
    artifact.references.add(reference)


def annotation_step(annotated, has_repr, force=False):
  """What an artifact needs: `"annotate"`, only its `"repr"`, or nothing (`None`).

  Artifacts annotated before the `repr` feature existed only get that.
  """
  if force or not annotated:
    return "annotate"
  return None if has_repr else "repr"


def _has_repr(artifact):
  return "repr" in artifact.features.get_values()


def annotate_artifact(artifact, spec_path, modality=None, bib_path=BIB_PATH, force=False):
  """Record what OpenProblems knows about a dataset artifact in LaminDB.

  Returns what was done, see `annotation_step`: an artifact that already has the schema of
  its file format is skipped, or only gets its `repr`, unless `force` is set.
  """
  spec, full_schema = spec_schemas(spec_path)
  format_type = spec["info"]["format"]["type"]
  fmt = FORMATS[format_type]
  step = annotation_step(artifact.schema_id == full_schema.id, _has_repr(artifact), force)
  if step is None:
    return None

  # what printing the dataset shows, built from its metadata
  store = fmt["open"](artifact)
  repr_values = {_feature("repr", str, "dataset", "The repr() of the dataset object"): fmt["repr"](store)}
  if step == "repr":
    artifact.features.add_values(repr_values)
    return step

  structure = fmt["structure"](store, spec)
  obs, summary, metadata = fmt["summary"](store, structure)

  # validate the slots lamindb can curate, and link their ontology terms
  _curate(artifact, store, curated_schema(full_schema, format_type, fmt["modalities"](store)), fmt, obs)

  # the metadata in uns (or attrs), the summary and the structure as feature values
  slot = fmt["metadata_slot"]
  metadata_features = {feature.name: feature for feature in full_schema.slots[slot].members} if slot in full_schema.slots else {}
  values = dict(repr_values)
  for name, value in metadata.items():
    if name not in metadata_features:
      continue
    if hasattr(value, "tolist"):
      value = value.tolist()
    if isinstance(value, (str, int, float, bool, list)):
      values[metadata_features[name]] = value
  for name, value in {**summary, "structure": structure}.items():
    if value is not None:
      values[_feature(name, _value_dtype(value), "dataset")] = value
  if force:
    _remove_values(artifact, values)
  artifact.features.add_values(values)

  # modality, for grouping datasets on the website
  if modality is not None:
    modality_type = _get_or_create(ln.ULabel, name="Modality", is_type=True)
    artifact.ulabels.add(_get_or_create(ln.ULabel, name=modality, type=modality_type))

  # references, with their DOI
  references = metadata.get("dataset_reference")
  if references is not None:
    _link_references(artifact, [references] if isinstance(references, str) else list(references), bib_path)

  # document every slot of the file format, not only the curated ones; this comes last, as
  # an artifact with the schema of its file format counts as annotated
  artifact.schema = full_schema
  artifact.n_observations = int(obs.shape[0])
  artifact.description = _description(artifact.description, metadata.get("dataset_summary"))
  artifact.save()
  return step


def _value_dtype(value):
  # bool first, as a bool is also an int
  return next(dtype for dtype in [bool, int, float, str, dict] if isinstance(value, dtype))


# descriptions that nf-lamin gives a published dataset (src/config/lamin_denbi.config)
GENERIC_DESCRIPTIONS = {
  "Raw scRNA-seq dataset",
  "Common scRNA-seq dataset",
  "Raw multimodal dataset",
  "Common multimodal dataset",
  "Raw spatial dataset",
  "Common spatial dataset",
}


def _description(current, summary):
  """The summary of the dataset as description, unless the artifact has a specific one."""
  generic = current is None or current in GENERIC_DESCRIPTIONS or current.startswith("Output artifact")
  return summary if generic and summary else current


def _remove_values(artifact, values):
  """Remove values of an earlier annotation, so they are replaced rather than added to."""
  existing = artifact.features.get_values()
  for feature in values:
    if feature.name not in existing:
      continue
    try:
      artifact.features.remove_values(feature)
    except ValueError:
      # lamindb doesn't remove values of features in the artifact's schema
      pass


# --- command line --------------------------------------------------------------------------

def spec_for(artifact):
  """The file format of an artifact, from the last part of its key."""
  spec = SPECS.get(artifact.key.rsplit("/", 1)[-1]) if artifact.key else None
  return REPO_ROOT / spec if spec else None


def modality_for(artifact):
  """The modality of an artifact, from the first part of its key."""
  first = artifact.key.split("/", 1)[0] if artifact.key else None
  return first if first in MODALITIES else None


def _has_format_schema(artifact, spec_path):
  """Whether an artifact has a schema named after its file format, for `--dry-run`, which creates no schemas."""
  return artifact.schema is not None and artifact.schema.name == _schema_name(load_spec(spec_path), spec_path)


DRY_RUN_STEPS = {"annotate": "to annotate", "repr": "repr only", None: "already annotated"}
DONE_STEPS = {"annotate": "annotated", "repr": "added repr", None: "already annotated"}


def select_artifacts(run=None, key_prefix=None, uids=None):
  if run is not None:
    return list(ln.Artifact.filter(run__uid=run))
  if key_prefix is not None:
    return list(ln.Artifact.filter(key__startswith=key_prefix, is_latest=True))
  return [ln.Artifact.get(uid) for uid in uids]


def main():
  parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  parser.add_argument("--instance", required=True, help="LaminDB instance, e.g. openproblems/data-dev")
  which = parser.add_mutually_exclusive_group(required=True)
  which.add_argument("--run", help="annotate the artifacts created by this run (uid)")
  which.add_argument("--key-prefix", help="annotate the latest artifacts with keys starting with this prefix")
  which.add_argument("--artifact", nargs="+", help="annotate these artifacts (uids)")
  parser.add_argument("--spec", help="file format to use instead of the one derived from the key")
  parser.add_argument("--modality", choices=MODALITIES, help="modality to use instead of the one derived from the key")
  parser.add_argument("--force", action="store_true", help="annotate artifacts that are already annotated")
  parser.add_argument("--dry-run", action="store_true", help="only list what would be annotated")
  args = parser.parse_args()

  # connect explicitly: an instance without local settings silently falls back to the default
  ln.connect(args.instance)
  if ln.setup.settings.instance.slug != args.instance:
    raise RuntimeError(f"Connected to '{ln.setup.settings.instance.slug}' instead of '{args.instance}'")

  artifacts = select_artifacts(run=args.run, key_prefix=args.key_prefix, uids=args.artifact)
  todo = []
  for artifact in artifacts:
    spec = Path(args.spec).resolve() if args.spec else spec_for(artifact)
    modality = args.modality or modality_for(artifact)
    if spec is None:
      print(f"skip {artifact.uid} {artifact.key}: no file format for this key")
      continue
    todo.append((artifact, spec, modality))
    line = f"{artifact.uid} {artifact.key}: {spec.relative_to(REPO_ROOT)}, modality {modality}"
    if args.dry_run:
      step = annotation_step(_has_format_schema(artifact, spec), _has_repr(artifact), args.force)
      line += f", {DRY_RUN_STEPS[step]}"
    print(line)
  if args.dry_run or not todo:
    return

  ln.track("rduBFeXpb7eO", project=PROJECT)
  for artifact, spec, modality in todo:
    step = annotate_artifact(artifact, spec, modality=modality, force=args.force)
    print(f"{artifact.uid}: {DONE_STEPS[step]}")
  ln.finish()


if __name__ == "__main__":
  main()
