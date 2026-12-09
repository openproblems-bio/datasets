"""Helpers for the components that read or write multimodal MuData stores."""

from pathlib import Path

import mudata as md

# modality labels used by the sources, and the name of that modality in a MuData store
MODALITIES = {"GEX": "rna", "ADT": "prot", "ATAC": "atac"}


def to_mudata(mods, par):
  """Combine AnnData objects that measure the same cells into the MuData object of a loader with arguments `par`.

  Columns of `obs` that are identical in every modality describe the cell rather than the measurement, so they are
  moved to the global `obs`. The global `uns` is the dataset store (see `dataset_metadata.dataset_store`), and the
  keys of the dataset metadata are removed from the `uns` of the modalities, where they would contradict it.
  """
  # imported here, so that the components that only use `is_mudata` do not need `dataset_metadata.py`
  import dataset_metadata

  names = list(mods)
  first = mods[names[0]].obs
  for name in names[1:]:
    if not mods[name].obs_names.equals(first.index):
      raise ValueError(f"Modalities have different cells: '{names[0]}' and '{name}'")

  shared = [
    col for col in first.columns
    if all(col in mods[name].obs and mods[name].obs[col].equals(first[col]) for name in names[1:])
  ]
  obs = first[shared].copy()
  store = dataset_metadata.dataset_store(par, obs)
  reserved = {
    *store, *dataset_metadata.FIELDS,
    *map(dataset_metadata.constant_key, dataset_metadata.CONSTANT_COLUMNS),
  }
  for adata in mods.values():
    adata.obs = adata.obs.drop(columns=shared)
    for key in reserved:
      adata.uns.pop(key, None)

  mdata = md.MuData(mods)
  mdata.obs = obs
  mdata.uns = store
  return mdata


def is_mudata(path):
  """Whether `path` is a MuData zarr store rather than an AnnData one."""
  return (Path(path) / "mod").is_dir()
