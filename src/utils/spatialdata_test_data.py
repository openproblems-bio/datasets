"""Small synthetic SpatialData stores in the format of `file_spatial_raw.yaml`, for tests.

Each passes as a dataset: `imaging`, `spots` and `cells` have ground truth, `vendor_only` and `unannotated` have none.
The functions at the end help the tests of the components to write and compare stores.
"""

from pathlib import Path

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import shapely
import spatialdata as sd
from spatialdata.models import Image2DModel, Labels2DModel, PointsModel, ShapesModel
from spatialdata.transformations import Scale

from spatialdata_utils import add_obs_constants, annotate, circles, set_dataset_attrs, update_attrs, write

SEED = 0
MICROMETERS_PER_UNIT = 0.2125

PAR = {
  "dataset_id": "synthetic",
  "dataset_name": "Synthetic",
  "dataset_summary": "A synthetic dataset for tests.",
  "dataset_description": "A synthetic dataset for tests.",
  "dataset_url": "https://example.org/synthetic",
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_reported",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "unfiltered",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}

CELL_TYPES = {"neuron": "CL:0000540", "astrocyte": "CL:0000127", "microglial cell": "CL:0000129"}


AUTHOR = "Made up for tests, as if by the authors."
VENDOR = "Made up for tests, as if by the software of a vendor."


def _sources(par, **sources):
  """`par` with the arguments that say where each item comes from: (source, method) by item, the method None for an
  item that is not an annotation."""
  for item, (source, method) in sources.items():
    par = {**par, f"{item}_source": source, f"{item}_source_description": AUTHOR if source == "author" else VENDOR}
    if method is not None:
      par[f"{item}_method"] = method
  return par


def _table(n_obs, n_vars, obs_names, coords, rng, assay, assay_ontology_term_id):
  table = ad.AnnData(
    obs=pd.DataFrame(index=obs_names),
    var=pd.DataFrame({"feature_name": [f"Gene{i}" for i in range(n_vars)]}, index=[f"g{i}" for i in range(n_vars)]),
    layers={"counts": sp.csr_matrix(rng.poisson(0.5, size=(n_obs, n_vars)).astype(np.int32))},
    obsm={"spatial": coords},
  )
  add_obs_constants(table, {**PAR, "assay": assay, "assay_ontology_term_id": assay_ontology_term_id})
  return table


def _add_cell_types(table, rng):
  cell_type = rng.choice(list(CELL_TYPES), size=table.n_obs)
  table.obs["cell_type"] = pd.Categorical(cell_type)
  table.obs["cell_type_ontology_term_id"] = pd.Categorical([CELL_TYPES[name] for name in cell_type])


def _grid(size, spacing, rng):
  """Jittered centres on a square grid covering a `size` x `size` field."""
  steps = np.arange(spacing / 2, size, spacing)
  xx, yy = np.meshgrid(steps, steps)
  centres = np.column_stack([xx.ravel(), yy.ravel()])
  return centres + rng.uniform(-spacing / 8, spacing / 8, size=centres.shape)


def _disks(centres, radius, size):
  """A label image with a disk of `radius` around each centre, labelled 1, 2, ..."""
  yy, xx = np.mgrid[:size, :size]
  labels = np.zeros((size, size), dtype=np.uint32)
  for label, (x, y) in enumerate(centres, start=1):
    labels[(xx - x) ** 2 + (yy - y) ** 2 <= radius**2] = label
  return labels


def imaging():
  """An imaging-based store: morphology image, segmentation masks and boundaries, transcripts and cell types that
  the authors assigned by hand. As in Xenium, everything but the cell types is the vendor's, made by algorithms."""
  rng = np.random.default_rng(SEED)
  size, n_vars, n_transcripts = 512, 248, 20000
  genes = [f"Gene{i}" for i in range(n_vars)]
  centres = _grid(size, 24, rng)
  ids = np.arange(1, len(centres) + 1)
  cell_labels = _disks(centres, 10, size)
  nucleus_labels = _disks(centres, 5, size)

  image = (nucleus_labels > 0) * 2000 + rng.integers(0, 200, size=(size, size))

  # as in Xenium, the polygons and transcripts are in micrometers and scaled to the pixels of global
  to_global = {"global": Scale([1 / MICROMETERS_PER_UNIT] * 2, axes=("x", "y"))}
  polygons = gpd.GeoSeries([shapely.Point(x, y).buffer(10) for x, y in centres], index=pd.Index(ids.astype(str)))
  boundaries = gpd.GeoDataFrame(geometry=polygons.scale(MICROMETERS_PER_UNIT, MICROMETERS_PER_UNIT, origin=(0, 0)))

  # transcripts are assigned to the cell they fall in, the others are not assigned
  xy = rng.uniform(0, size, size=(n_transcripts, 2))
  cell = cell_labels[xy[:, 1].astype(int), xy[:, 0].astype(int)]
  transcripts = pd.DataFrame({
    "x": xy[:, 0] * MICROMETERS_PER_UNIT,
    "y": xy[:, 1] * MICROMETERS_PER_UNIT,
    "feature_name": pd.Categorical.from_codes(rng.integers(0, n_vars, n_transcripts), genes),
    "cell_id": pd.array(np.where(cell > 0, cell.astype(str), None), dtype="string"),
  })

  table = _table(len(ids), n_vars, ids.astype(str), centres, rng, "10x Xenium", "EFO:0022615")
  table.obs["instance_id"] = ids
  _add_cell_types(table, rng)

  image = Image2DModel.parse(image[None].astype(np.uint16), dims=("c", "y", "x"), c_coords=["DAPI"], scale_factors=[2, 2])
  transcripts = PointsModel.parse(
    transcripts, coordinates={"x": "x", "y": "y"}, feature_key="feature_name", transformations=to_global
  )

  sdata = sd.SpatialData(
    images={"image": image},
    labels={
      "cell_labels": Labels2DModel.parse(cell_labels, dims=("y", "x"), scale_factors=[2, 2]),
      "nucleus_labels": Labels2DModel.parse(nucleus_labels, dims=("y", "x"), scale_factors=[2, 2]),
    },
    points={"transcripts": transcripts},
    shapes={"cell_boundaries": ShapesModel.parse(boundaries, transformations=to_global)},
    tables={"table": annotate(table, "cell_labels")},
  )
  vendor, algorithmic = ("vendor", None), ("vendor", "algorithmic")
  par = _sources(
    PAR,
    image=vendor,
    transcripts=vendor,
    nucleus_segmentation=algorithmic,
    cell_segmentation=algorithmic,
    transcript_assignment=algorithmic,
    counts=vendor,
    cell_type=("author", "manual"),
  )
  set_dataset_attrs(sdata, par, micrometers_per_unit=MICROMETERS_PER_UNIT)
  return sdata


def spots():
  """A spot-based store: an H&E image and spots with spatial domains that the authors drew."""
  rng = np.random.default_rng(SEED)
  size, n_vars = 400, 100
  centres = _grid(size, 20, rng)
  names = [f"spot{i}" for i in range(len(centres))]

  he_image = rng.integers(0, 256, size=(3, size, size), dtype=np.uint8)
  table = _table(len(names), n_vars, names, centres, rng, "Visium Spatial Gene Expression", "EFO:0010961")
  # three layers, from top to bottom
  layer = np.minimum(centres[:, 1] * 3 // size, 2).astype(int) + 1
  table.obs["spatial_domain"] = pd.Categorical([f"layer {i}" for i in layer])

  sdata = sd.SpatialData(
    images={"he_image": Image2DModel.parse(he_image, dims=("c", "y", "x"), c_coords=["r", "g", "b"])},
    shapes={"spots": circles(centres, names, radius=5.0)},
    tables={"table": annotate(table, "spots")},
  )
  par = _sources(
    PAR, he_image=("author", None), positions=("vendor", None), counts=("vendor", None),
    spatial_domain=("author", "manual"),
  )
  set_dataset_attrs(sdata, par)
  return sdata


def cells():
  """A store of cell centroids with cell types that the authors assigned by hand."""
  rng = np.random.default_rng(SEED)
  size, n_vars = 1000, 50
  centres = _grid(size, 45, rng)
  names = [f"cell{i}" for i in range(len(centres))]

  table = _table(
    len(names), n_vars, names, centres, rng, "spatial transcriptomics by high-throughput sequencing", "EFO:0030005"
  )
  _add_cell_types(table, rng)

  sdata = sd.SpatialData(
    shapes={"cell_circles": circles(centres, names, radius=5.0)},
    tables={"table": annotate(table, "cell_circles")},
  )
  par = _sources(PAR, positions=("author", None), counts=("author", None), cell_type=("author", "manual"))
  set_dataset_attrs(sdata, par)
  return sdata


def vendor_only():
  """The imaging store without cell types: it only has what is the vendor's."""
  sdata = imaging()
  table = sdata.tables["table"]
  table.obs = table.obs.drop(columns=["cell_type", "cell_type_ontology_term_id"])
  update_attrs(sdata)
  return sdata


def unannotated():
  """The spots store without spatial domains: it has no annotations at all."""
  sdata = spots()
  table = sdata.tables["table"]
  table.obs = table.obs.drop(columns="spatial_domain")
  update_attrs(sdata)
  return sdata


ELEMENT_TYPES = ["images", "labels", "points", "shapes", "tables"]


def write_store(sdata, directory, name):
  """Write `sdata` as `<name>.spatialdata.zarr` in `directory`, return its path."""
  path = Path(directory) / f"{name}.spatialdata.zarr"
  write(sdata, path)
  return path


def element_names(sdata):
  """The names of the elements of `sdata`, by type."""
  return {kind: sorted(getattr(sdata, kind)) for kind in ELEMENT_TYPES}


def files(path):
  """The content of every file of the store at `path`, by relative path."""
  return {str(file.relative_to(path)): file.read_bytes() for file in sorted(path.rglob("*")) if file.is_file()}


def garble(path):
  """Overwrite the data of the images, labels, points and shapes of a store, keeping their metadata."""
  for kind in ["images", "labels", "points", "shapes"]:
    for file in (path / kind).rglob("*"):
      if file.is_file() and file.name != "zarr.json":
        file.write_bytes(b"not the data")
