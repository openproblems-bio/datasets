"""Tests for annotate_artifacts.py that don't need a LaminDB instance.

    uv run --with pytest --with "lamindb[aws,bionty]==2.12.2" --with anndata==0.13.2 \
      --with mudata==0.4.1 --with pyyaml pytest scripts/lamin/test_annotate_artifacts.py
"""

import sys
from pathlib import Path

import bionty as bt
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import annotate_artifacts  # noqa: E402

# the NeurIPS 2021 paper has no DOI, so a dataset refers to it by its BibTeX entry
NEURIPS2021_URL = (
  "https://datasets-benchmarks-proceedings.neurips.cc/paper_files/paper/2021/file/"
  "158f3069a435b314a80bdcb024f8e422-Paper-round2.pdf"
)
NEURIPS2021 = (
  '@inproceedings{luecken2021neurips, author = {Luecken, Malte and M\\"{u}ller, Michaela and Bloom, Jonathan M}, '
  "title = {A sandbox for prediction and integration of {DNA}, {RNA}, and proteins in single cells}, "
  f"url = {{{NEURIPS2021_URL}}}, year = {{2021}}}}"
)


def test_import_without_mudata():
  # the test resource scripts of AnnData datasets import this module without mudata installed
  import subprocess

  code = "import sys; sys.modules['mudata'] = None; import annotate_artifacts"
  subprocess.run([sys.executable, "-c", code], cwd=Path(__file__).parent, check=True)


def test_describe_dataframe_with_nullable_string_index(tmp_path):
  # with pandas 3, anndata writes string indexes as nullable string arrays (a group), as
  # the OP3 loader does
  import anndata as ad
  import numpy as np
  import pandas as pd
  import zarr

  obs = pd.DataFrame({"a": [1, 2, 3], "b": ["x", "y", "z"]}, index=pd.Index(["c1", "c2", None], dtype="string"))
  with ad.settings.override(allow_write_nullable_strings=True):
    ad.AnnData(X=np.zeros((3, 2)), obs=obs).write_zarr(tmp_path / "test.zarr")
  root = zarr.open_group(tmp_path / "test.zarr", mode="r")
  assert isinstance(root["obs"][root["obs"].attrs["_index"]], zarr.Group)

  assert annotate_artifacts._describe_element(root["obs"]) == {"type": "dataframe", "shape": [3, 2]}


@pytest.mark.parametrize("current", [
  None,
  # set by the output rules in src/config/lamin_denbi.config
  "Raw scRNA-seq dataset",
  "Common multimodal dataset",
  "Raw spatial dataset",
  # nf-lamin's default
  "Output artifact for run 12",
])
def test_generic_description_becomes_summary(current):
  assert annotate_artifacts._description(current, "A summary") == "A summary"


def test_specific_description_is_kept():
  assert annotate_artifacts._description("Immune Cell Atlas, three donors", "A summary") == "Immune Cell Atlas, three donors"
  assert annotate_artifacts._description(None, None) is None


def test_slot_schema_name():
  items = [{"name": "normalized"}, {"name": "counts"}]
  assert annotate_artifacts.slot_schema_name("layers", items) == "layers: counts, normalized"
  items = [{"name": f"column_{i}"} for i in range(5)]
  assert annotate_artifacts.slot_schema_name("obs", items) == "obs: 5 features"


def test_stale_slots():
  wanted = {"obs": "a", "uns": "b"}
  assert annotate_artifacts.stale_slots(wanted, {"obs": "a", "uns": "b"}) == {}
  # lamindb kept the uns slot of an existing schema of the same name
  assert annotate_artifacts.stale_slots(wanted, {"obs": "a", "uns": "old"}) == {"uns": "old"}
  assert annotate_artifacts.stale_slots(wanted, {"obs": "a"}) == {"uns": None}
  assert annotate_artifacts.stale_slots(wanted, {"obs": "a", "uns": "b", "var": "c"}) == {"var": "c"}


def _content(slots, keys=None):
  # what lamindb hashes a composite schema by: its slot keys and their features, not the names
  return frozenset(
    (key, slot, frozenset((i["name"], i["type"], i.get("multiple", False), i.get("required", True)) for i in items))
    for key, (slot, items) in slots.items()
    if keys is None or key in keys
  )


def test_formats_have_distinct_composite_schemas():
  # a composite schema is named after its format, so two formats with the same slots would
  # share one schema, renamed to whichever format was annotated last
  repo = Path(__file__).parents[2]
  full, curated = {}, {}
  for path in annotate_artifacts.SPECS.values():
    fmt = annotate_artifacts.load_spec(repo / path)["info"]["format"]
    slots = annotate_artifacts.slot_items(fmt)
    full.setdefault(_content(slots), []).append(path)
    for modalities in [["rna", "prot"], ["rna", "atac"]] if fmt["type"] == "mudata_zarr" else [None]:
      keys = annotate_artifacts.curated_slot_names(fmt["type"], modalities)
      curated.setdefault(_content(slots, keys), []).append((path, modalities))
  assert [paths for paths in full.values() if len(paths) > 1] == []
  assert [paths for paths in curated.values() if len(paths) > 1] == []


def _anndata(n_obs=6, n_vars=4, slots=True):
  import anndata as ad
  import numpy as np
  import pandas as pd
  from scipy import sparse

  rng = np.random.default_rng(0)
  obs = pd.DataFrame(
    {
      "cell_type": pd.Categorical(rng.choice(["B", "T"], n_obs)),
      "donor_id": [f"d{i % 2}" for i in range(n_obs)],
      "size_factors": rng.random(n_obs),
    },
    index=[f"cell{i}" for i in range(n_obs)],
  )
  var = pd.DataFrame(
    {"feature_name": [f"g{i}" for i in range(n_vars)], "hvg": [True, False] * (n_vars // 2)},
    index=[f"gene{i}" for i in range(n_vars)],
  )
  counts = sparse.random(n_obs, n_vars, density=0.5, format="csr", random_state=0)
  # no X either without slots, as anndata 0.13 lists X in layers as `None (.X)`
  adata = ad.AnnData(X=counts.copy() if slots else None, obs=obs, var=var)
  if slots:
    adata.layers["counts"] = counts
    adata.layers["normalized"] = counts.toarray()
    adata.obsm["X_pca"] = rng.random((n_obs, 3))
    adata.obsm["X_umap"] = rng.random((n_obs, 2))
    # mixed case, which zarr sorts by casefold rather than by code point
    adata.obsm["spatial"] = rng.random((n_obs, 2))
    adata.obsp["knn_connectivities"] = sparse.random(n_obs, n_obs, density=0.3, format="csr", random_state=0)
    adata.varm["pca_loadings"] = rng.random((n_vars, 3))
    adata.uns["dataset_id"] = "test"
    adata.uns["dataset_reference"] = ["10.1038/s41587-023-01881-x", NEURIPS2021]
    adata.uns["dataset_license"] = "CC-BY-4.0"
    adata.uns["knn"] = {"params": {"n_neighbors": 15}}
    adata.uns["pca_variance"] = np.arange(3.0)
    adata.uns["n_cells"] = 6
    adata.uns["Organism"] = "human"
  return adata


def _write(data, path):
  # zarr lists the members of a group in the order their metadata arrives, so the library only
  # prints keys in a stable order for a store with consolidated metadata; the readers under
  # test open the store with and without it
  import zarr

  data.write_zarr(path)
  zarr.consolidate_metadata(path)


@pytest.mark.parametrize("consolidated", [True, False])
def test_anndata_repr_matches_library(tmp_path, consolidated):
  import anndata as ad
  import zarr

  _write(_anndata(), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "layers: 'counts', 'normalized', None (.X)" in expected
  assert "obsm: 'spatial', 'X_pca', 'X_umap'" in expected

  root = zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._anndata_repr(root) == expected


def test_anndata_repr_follows_consolidated_order(tmp_path):
  # a store consolidated by another tool can list its members in another order
  import json

  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  meta = json.loads((path / "zarr.json").read_text())
  members = meta["consolidated_metadata"]["metadata"]
  meta["consolidated_metadata"]["metadata"] = dict(reversed(members.items()))
  (path / "zarr.json").write_text(json.dumps(meta))
  expected = repr(ad.read_zarr(path))
  assert "obsm: 'X_umap', 'X_pca', 'spatial'" in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r")) == expected


def test_anndata_repr_without_optional_slots(tmp_path):
  import anndata as ad
  import zarr

  _write(_anndata(slots=False), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "obsm" not in expected and "uns" not in expected and "layers" not in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=False)) == expected


@pytest.mark.parametrize("consolidated", [True, False])
def test_mudata_repr_matches_library(tmp_path, consolidated):
  import mudata
  import numpy as np
  import zarr

  rna = _anndata()
  # mudata writes a missing X as an element with encoding type `null`
  rna.X = None
  prot = _anndata(n_vars=2, slots=False)
  prot.var_names = ["CD4", "CD8"]
  prot.X = np.ones((prot.n_obs, 2))
  prot.obsm["X_svd"] = np.zeros((prot.n_obs, 2))
  prot.obsm["gene_activity"] = np.zeros((prot.n_obs, 2))
  mdata = mudata.MuData({"rna": rna, "prot": prot})
  mdata.obs["batch"] = ["b1", "b2"] * 3
  mdata.obs["donor_id"] = rna.obs["donor_id"]
  mdata.uns["dataset_id"] = "test"
  mdata.uns["dataset_organism"] = "homo_sapiens"
  mdata.uns["dataset_source_id"] = ["geo:GSE194122"]
  _write(mdata, tmp_path / "test.mudata.zarr")
  expected = repr(mudata.read_zarr(tmp_path / "test.mudata.zarr"))
  assert "2 modalities" in expected and "batch" in expected
  assert "obsm:\t'gene_activity', 'X_svd'" in expected

  root = zarr.open_group(tmp_path / "test.mudata.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._mudata_repr(root) == expected


def test_repr_does_not_read_data(tmp_path):
  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  expected = repr(ad.read_zarr(path))
  # corrupt every chunk of X and the layers; missing chunks would silently read as fill values
  for slot in ["X", "layers"]:
    for chunk in (path / slot).rglob("*"):
      if chunk.is_file() and chunk.name != "zarr.json":
        chunk.write_bytes(b"not a chunk")
  with pytest.raises(Exception):
    ad.read_zarr(path)

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r", use_consolidated=False)) == expected


@pytest.mark.parametrize("annotated, has_repr, force, step", [
  (False, False, False, "annotate"),
  (False, True, False, "annotate"),
  # annotated before the repr feature existed
  (True, False, False, "repr"),
  (True, True, False, None),
  (True, True, True, "annotate"),
  (True, False, True, "annotate"),
])
def test_annotation_step(annotated, has_repr, force, step):
  assert annotate_artifacts.annotation_step(annotated, has_repr, force) == step


def test_formats_have_repr():
  assert annotate_artifacts.FORMATS["anndata_zarr"]["repr"] is annotate_artifacts._anndata_repr
  assert annotate_artifacts.FORMATS["mudata_zarr"]["repr"] is annotate_artifacts._mudata_repr
  assert annotate_artifacts.FORMATS["spatialdata_zarr"]["repr"] is annotate_artifacts._spatialdata_repr


def test_placeholder_registries_cover_cellxgene_unknowns():
  # CELLxGENE schema 5 allows "unknown" in these columns (and "na" for ethnicity), so they
  # need a placeholder term to validate; the Census release of 2025-11-08 has unknown cell types
  assert annotate_artifacts.PLACEHOLDER_REGISTRIES == {
    "cell_type_ontology_term_id": bt.CellType,
    "development_stage_ontology_term_id": bt.DevelopmentalStage,
    "self_reported_ethnicity_ontology_term_id": bt.Ethnicity,
    "sex_ontology_term_id": bt.Phenotype,
  }


@pytest.mark.parametrize("name, type_name", [
  ("dataset_license", "License"),
  ("dataset_data_access", "Data access"),
  ("dataset_cell_filtering", "Cell filtering"),
  ("dataset_schema_version", "Schema version"),
  ("counts_source", "Item source"),
  ("cell_type_source", "Item source"),
  ("cell_type_method", "Annotation method"),
  ("cell_segmentation_method", "Annotation method"),
  # an annotation column, whose name depends on the dataset
  ("author_cell_type_source", "Item source"),
  ("dataset_reference", None),
  ("dataset_source_id", None),
  ("dataset_source_version", None),
  ("cell_type_source_description", None),
  ("dataset_organism", None),
  ("dataset_tissue_ontology_term_id", None),
])
def test_vocabulary(name, type_name):
  vocab = annotate_artifacts.vocabulary(name)
  assert (vocab and vocab.type_name) == type_name


def test_fixed_vocabularies_follow_dataset_metadata():
  from dataset_metadata import FIELDS, METHODS, SOURCES

  vocabulary = annotate_artifacts.vocabulary
  assert list(vocabulary("dataset_data_access").labels) == list(FIELDS["dataset_data_access"].values)
  assert list(vocabulary("dataset_cell_filtering").labels) == list(FIELDS["dataset_cell_filtering"].values)
  assert vocabulary("batch_source").labels == SOURCES
  assert vocabulary("cell_type_method").labels == METHODS
  # licences without an SPDX identifier and older schema versions add labels
  assert vocabulary("dataset_license").labels is None
  assert vocabulary("dataset_schema_version").labels is None
  # every field with a fixed set of values is a label
  assert all(vocabulary(key) for key, field in FIELDS.items() if field.values)


@pytest.mark.parametrize("spec", ["src/api/file_scrnaseq_raw.yaml", "src/api/file_multimodal_raw.yaml"])
def test_uns_dtypes(spec):
  repo = Path(__file__).parents[2]
  items = {item["name"]: item for item in annotate_artifacts.load_spec(repo / spec)["info"]["format"]["uns"]}

  def dtype(name):
    return annotate_artifacts.uns_dtype(items[name], label_type=lambda vocab: vocab.type_name)

  assert dtype("dataset_license") == "License"
  assert dtype("dataset_data_access") == "Data access"
  assert dtype("dataset_cell_filtering") == "Cell filtering"
  assert dtype("dataset_schema_version") == "Schema version"
  assert dtype("counts_source") == "Item source"
  assert dtype("cell_type_method") == "Annotation method"
  assert dtype("dataset_reference") == list[str]
  assert dtype("dataset_source_id") == list[str]
  assert dtype("annotation_columns") == list[str]
  for name in ["dataset_url", "dataset_license_url", "dataset_source_version", "dataset_genome_reference",
               "dataset_gene_annotation", "dataset_gene_panel", "counts_source_description"]:
    assert dtype(name) is str
  # text rather than an ontology term, as they can be `mixed`
  for name in ["dataset_organism", "dataset_organism_ontology_term_id", "dataset_assay_ontology_term_id",
               "dataset_tissue_ontology_term_id"]:
    assert dtype(name) is str


def test_check_label():
  vocabulary = annotate_artifacts.vocabulary
  annotate_artifacts.check_label(vocabulary("cell_type_method"), "manual", "uns['cell_type_method']")
  annotate_artifacts.check_label(vocabulary("dataset_license"), "LicenseRef-10x-Genomics", "uns['dataset_license']")
  with pytest.raises(ValueError, match=r"uns\['counts_source'\] is 'authors', expected one of author, vendor"):
    annotate_artifacts.check_label(vocabulary("counts_source"), "authors", "uns['counts_source']")
  with pytest.raises(ValueError, match="expected one of open, controlled, not_applicable"):
    annotate_artifacts.check_label(vocabulary("dataset_data_access"), "public", "uns['dataset_data_access']")


def test_check_not_mixed():
  import pandas as pd

  obs = pd.DataFrame({
    "organism": pd.Categorical(["Homo sapiens", "Mus musculus"]),
    "organism_ontology_term_id": ["NCBITaxon:9606", "NCBITaxon:10090"],
    "cell_type": ["mixed", "T cell"],
  })
  annotate_artifacts.check_not_mixed(obs)
  obs["tissue_ontology_term_id"] = pd.Categorical(["mixed", "UBERON:0002048"])
  with pytest.raises(ValueError, match=r"obs\['tissue_ontology_term_id'\] has the value 'mixed'"):
    annotate_artifacts.check_not_mixed(obs)


def test_uns_values():
  import numpy as np

  uns = {
    "dataset_reference": np.array(["10.1038/s41587-023-01881-x", NEURIPS2021]),
    "dataset_source_id": ["geo:GSE194122"],
    "dataset_organism": "mixed",
    "dataset_license": "CC-BY-4.0",
    "knn": {"params": {}},
    "author_cell_type_source": "author",
  }
  names = {"dataset_reference", "dataset_source_id", "dataset_organism", "dataset_license", "knn"}
  assert annotate_artifacts.uns_values(uns, names) == {
    "dataset_reference": ["10.1038/s41587-023-01881-x", NEURIPS2021],
    "dataset_source_id": ["geo:GSE194122"],
    "dataset_organism": "mixed",
    "dataset_license": "CC-BY-4.0",
  }


def test_annotation_provenance():
  import numpy as np

  uns = {
    "annotation_columns": np.array(["author_cell_type", "cell_type_coarse"]),
    "author_cell_type_source": "author",
    "author_cell_type_method": "manual",
    "author_cell_type_source_description": "Annotated by the authors from marker genes.",
    "cell_type_coarse_source": "loader",
    "cell_type_coarse_method": "algorithmic",
    "cell_type_coarse_source_description": "Mapped from author_cell_type by the loader.",
    "cell_type_source": "author",
  }
  provenance = annotate_artifacts.annotation_provenance(uns)
  assert provenance == {
    "author_cell_type": {
      "source": "author", "method": "manual", "source_description": "Annotated by the authors from marker genes.",
    },
    "cell_type_coarse": {
      "source": "loader", "method": "algorithmic", "source_description": "Mapped from author_cell_type by the loader.",
    },
  }
  assert annotate_artifacts.annotation_labels(provenance) == {
    "source": ["author", "loader"], "method": ["algorithmic", "manual"],
  }
  assert annotate_artifacts.annotation_provenance({"dataset_id": "test"}) == {}
  assert annotate_artifacts.annotation_labels({}) == {}


def test_annotation_labels_reject_unknown_values():
  provenance = {"author_cell_type": {"source": "author", "method": "by hand"}}
  with pytest.raises(ValueError, match=r"uns\['author_cell_type_method'\] is 'by hand'"):
    annotate_artifacts.annotation_labels(provenance)


@pytest.mark.parametrize("values, dois, entries", [
  (["10.1038/s41587-023-01881-x"], ["10.1038/s41587-023-01881-x"], []),
  (NEURIPS2021, [], [NEURIPS2021]),
  (
    ["10.1038/s41587-023-01881-x", NEURIPS2021, "10.1101/2023.04.01.535228"],
    ["10.1038/s41587-023-01881-x", "10.1101/2023.04.01.535228"],
    [NEURIPS2021],
  ),
  # a DOI as a URL is no DOI value, so it is read as a BibTeX entry and reported as not being one
  (["https://doi.org/10.1038/s41587-023-01881-x"], [], ["https://doi.org/10.1038/s41587-023-01881-x"]),
])
def test_split_references(values, dois, entries):
  assert annotate_artifacts.split_references(values) == (dois, entries)


def test_split_references_from_numpy():
  import numpy as np

  values = np.array(["10.1038/s41587-023-01881-x", NEURIPS2021])
  assert annotate_artifacts.split_references(values) == (["10.1038/s41587-023-01881-x"], [NEURIPS2021])


def test_doi_reference_fields():
  assert annotate_artifacts.doi_reference_fields("10.1038/s41587-023-01881-x") == {
    "name": "10.1038/s41587-023-01881-x",
    "doi": "10.1038/s41587-023-01881-x",
    "url": "https://doi.org/10.1038/s41587-023-01881-x",
  }


def test_bib_reference_fields():
  assert annotate_artifacts.bib_reference_fields(NEURIPS2021) == {
    "name": "A sandbox for prediction and integration of DNA, RNA, and proteins in single cells",
    "abbr": "luecken2021neurips",
    "doi": None,
    "url": NEURIPS2021_URL,
  }
  entry = "@article{key2020,\n\ttitle = {A {T}itle},\n\tdoi = {10.1000/xyz123}\n}"
  assert annotate_artifacts.bib_reference_fields(entry) == {
    "name": "A Title", "abbr": "key2020", "doi": "10.1000/xyz123", "url": "https://doi.org/10.1000/xyz123",
  }


@pytest.mark.parametrize("value", [
  # a dataset of before v0.2.1 refers to a publication without a DOI by the key of its entry in `common/library.bib`
  "luecken2021neurips",
  "https://doi.org/10.1038/s41587-023-01881-x",
  NEURIPS2021[:-1],
])
def test_bib_reference_fields_of_no_entry(value):
  assert annotate_artifacts.bib_reference_fields(value) is None


# --- SpatialData ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).parents[2]
SYNTHETIC_STORES = ["imaging", "spots", "cells", "vendor_only", "unannotated"]
# the test resource, when it has been built
RESOURCE_STORES = [
  f"resources_test/common/vannan2025_lung_xenium/{file}.spatialdata.zarr" for file in ["raw", "dataset"]
]


def test_spatialdata_slots():
  fmt = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_dataset.yaml")["info"]["format"]
  slots = annotate_artifacts.slot_items(fmt)
  assert list(slots)[:7] == ["attrs", "images", "labels", "points", "shapes", "tables", "coordinate_systems"]
  assert "points:transcripts" in slots and "shapes:cell_boundaries" in slots
  curated = annotate_artifacts.curated_slot_names("spatialdata_zarr")
  assert curated == ["attrs", "tables:table:obs", "tables:table:var"]
  assert set(curated) <= set(slots)
  # the table's slots are AnnData slots, and the attrs hold what uns holds in an AnnData
  assert slots["tables:table:obs"][0] == "obs"
  assert annotate_artifacts.FEATURE_TYPES == {"attrs": "uns"}


def test_spatial_keys():
  class Artifact:
    key = "resources_test/datasets/vannan2025_lung_xenium/dataset.spatialdata.zarr"

  assert annotate_artifacts.spec_for(Artifact) == REPO_ROOT / "src/api/file_spatial_dataset.yaml"
  Artifact.key = "spatial/vannan2025_lung_xenium/raw.spatialdata.zarr"
  assert annotate_artifacts.spec_for(Artifact) == REPO_ROOT / "src/api/file_spatial_raw.yaml"
  assert annotate_artifacts.modality_for(Artifact) == "spatial"
  Artifact.key = "datasets/spatial/vannan2025_lung_xenium/raw.spatialdata.zarr"
  assert annotate_artifacts.spec_for(Artifact) == REPO_ROOT / "src/api/file_spatial_raw.yaml"
  assert annotate_artifacts.modality_for(Artifact) == "spatial"
  Artifact.key = "datasets/other/raw.spatialdata.zarr"
  assert annotate_artifacts.modality_for(Artifact) is None


@pytest.mark.parametrize("spec", ["src/api/file_spatial_raw.yaml", "src/api/file_spatial_dataset.yaml"])
def test_spatial_attrs_dtypes(spec):
  import spatial_ground_truth

  items = {item["name"]: item for item in annotate_artifacts.load_spec(REPO_ROOT / spec)["info"]["format"]["attrs"]}

  def dtype(name):
    return annotate_artifacts.uns_dtype(items[name], label_type=lambda vocab: vocab.type_name)

  assert dtype("ground_truth_level") == "Ground truth level"
  assert annotate_artifacts.vocabulary("ground_truth_level").labels == spatial_ground_truth.LEVELS
  # who made every item, and how for every annotation, is a label
  for name, item in spatial_ground_truth.ITEMS.items():
    assert dtype(f"{name}_source") == "Item source"
    assert dtype(f"{name}_source_description") is str
    if item.annotation:
      assert dtype(f"{name}_method") == "Annotation method"
  assert dtype("dataset_license") == "License"
  assert dtype("dataset_organism") is str
  assert dtype("micrometers_per_unit") is float


@pytest.fixture(scope="session")
def synthetic_stores(tmp_path_factory):
  import spatialdata_test_data

  root = tmp_path_factory.mktemp("spatialdata")
  for name in SYNTHETIC_STORES:
    spatialdata_test_data.write_store(getattr(spatialdata_test_data, name)(), root, name)
  return root


@pytest.fixture(params=SYNTHETIC_STORES + RESOURCE_STORES)
def spatial_store(request, synthetic_stores):
  if request.param in SYNTHETIC_STORES:
    return synthetic_stores / f"{request.param}.spatialdata.zarr"
  path = REPO_ROOT / request.param
  if not path.exists():
    pytest.skip(f"{request.param} is not built")
  return path


def _library_repr(path):
  # the first line names the store, which the annotation leaves out
  import spatialdata as sd

  first, rest = repr(sd.read_zarr(path)).split("\n", 1)
  assert first == f"SpatialData object, with associated Zarr store: {Path(path).resolve()}"
  return f"SpatialData object\n{rest}"


@pytest.mark.parametrize("consolidated", [True, False])
def test_spatialdata_inventory_matches_library(spatial_store, consolidated):
  import spatial_ground_truth
  import spatialdata as sd
  import spatialdata_utils

  expected = spatialdata_utils.inventory(sd.read_zarr(spatial_store))
  store = annotate_artifacts.open_spatialdata(spatial_store, use_consolidated=consolidated)
  inventory = annotate_artifacts.spatialdata_inventory(store)

  assert inventory == expected
  assert spatial_ground_truth.flags(inventory) == spatial_ground_truth.flags(expected)
  assert spatial_ground_truth.check(inventory) == []


def test_spatialdata_repr_matches_library(spatial_store):
  store = annotate_artifacts.open_spatialdata(spatial_store)
  assert annotate_artifacts._spatialdata_repr(store) == _library_repr(spatial_store)


def _corrupt_data(path):
  # the chunks of the rasters and of the table's matrices, and every row group of the parquet files; the footers of
  # the parquet files, at their end, stay
  for chunk in [*(path / "images").rglob("c/**/*"), *(path / "labels").rglob("c/**/*")]:
    if chunk.is_file():
      chunk.write_bytes(b"not a chunk")
  for slot in ["X", "layers", "obsm", "obsp"]:
    for chunk in (path / "tables" / "table" / slot).rglob("c/**/*"):
      if chunk.is_file():
        chunk.write_bytes(b"not a chunk")
  for file in [*(path / "points").rglob("*.parquet"), *(path / "shapes").rglob("*.parquet")]:
    if file.is_file():
      data = bytearray(file.read_bytes())
      data[4:len(data) // 2] = b"\0" * (len(data) // 2 - 4)
      file.write_bytes(bytes(data))


def test_spatialdata_annotation_does_not_read_data(synthetic_stores, tmp_path):
  import shutil

  path = tmp_path / "imaging.spatialdata.zarr"
  shutil.copytree(synthetic_stores / "imaging.spatialdata.zarr", path)
  expected_repr = _library_repr(path)
  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_raw.yaml")
  store = annotate_artifacts.open_spatialdata(path)
  expected = annotate_artifacts._spatialdata_summary(store, annotate_artifacts._spatialdata_structure(store, spec))[1]
  _corrupt_data(path)

  store = annotate_artifacts.open_spatialdata(path, use_consolidated=False)
  assert annotate_artifacts._spatialdata_repr(store) == expected_repr
  structure = annotate_artifacts._spatialdata_structure(store, spec)
  assert annotate_artifacts._spatialdata_summary(store, structure)[1] == expected


def test_spatialdata_summary(synthetic_stores):
  store = annotate_artifacts.open_spatialdata(synthetic_stores / "imaging.spatialdata.zarr")
  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_raw.yaml")
  structure = annotate_artifacts._spatialdata_structure(store, spec)
  obs, summary, attrs = annotate_artifacts._spatialdata_summary(store, structure)

  assert obs.shape[0] == 441
  assert attrs["dataset_schema_version"] == "2.1.0" and "spatialdata_attrs" not in attrs
  assert attrs["ground_truth_level"] == "moderate"
  assert summary["n_vars"] == 248
  assert summary["n_transcripts"] == 20000
  assert summary["image_shapes"] == {"image": [1, 512, 512]}
  assert summary["observation_unit"] == "cell"
  # the attrs have the level, as a label
  assert "ground_truth_level" not in summary
  # the flags say what the dataset has, whoever made it
  assert summary["has_transcripts"] is True and summary["has_transcript_assignment"] is True
  assert summary["has_cell_segmentation"] is True and summary["has_cell_types"] is True
  assert summary["has_morphology_image"] is True and summary["has_he_image"] is False
  assert summary["has_spatial_domains"] is False
  # the vendor's segmentation and assignment are algorithmic, so only the authors' cell types are ground truth
  assert summary["ground_truth"] == ["cell_type"]
  assert [item["name"] for item in structure["labels"]] == ["cell_labels", "nucleus_labels"]
  assert structure["points"][0]["n_rows"] == 20000
  assert structure["tables"]["table"]["layers"][0]["name"] == "counts"
  plain = {name: value for name, value in summary.items() if name not in annotate_artifacts.SUMMARY_VOCABULARIES}
  assert {annotate_artifacts.value_dtype(value) for value in plain.values()} <= {bool, int, str, dict}


def test_spatialdata_attrs_values(synthetic_stores):
  import spatial_ground_truth

  store = annotate_artifacts.open_spatialdata(synthetic_stores / "spots.spatialdata.zarr")
  attrs = annotate_artifacts._spatialdata_attrs(store.root)
  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_raw.yaml")
  names = {item["name"] for item in spec["info"]["format"]["attrs"]}
  values = annotate_artifacts.uns_values(attrs, names)

  assert values["spatial_domain_method"] == "manual" and values["he_image_source"] == "author"
  assert values["dataset_data_access"] == "not_applicable" and isinstance(values["dataset_organism"], str)
  for name, value in values.items():
    vocab = annotate_artifacts.vocabulary(name)
    if vocab is not None:
      annotate_artifacts.check_label(vocab, value, f"attrs['{name}']")
  assert values["ground_truth_level"] in spatial_ground_truth.LEVELS
  assert set(values) <= names


def test_spatial_value_dtype():
  assert annotate_artifacts.value_dtype(True) is bool
  assert annotate_artifacts.value_dtype(3) is int
  assert annotate_artifacts.value_dtype("cell") is str
  assert annotate_artifacts.value_dtype({"image": [1, 2, 3]}) is dict


def test_ground_truth_vocabulary(synthetic_stores):
  import spatial_ground_truth

  vocab = annotate_artifacts.SUMMARY_VOCABULARIES["ground_truth"]
  assert vocab.type_name == "Ground truth"
  assert list(vocab.labels) == [name for name, item in spatial_ground_truth.ITEMS.items() if item.annotation]
  assert "cell_type" in vocab.labels and "transcripts" not in vocab.labels
  with pytest.raises(ValueError, match="'transcripts', expected one of"):
    annotate_artifacts.check_label(vocab, "transcripts", "ground_truth")

  spec = annotate_artifacts.load_spec(REPO_ROOT / "src/api/file_spatial_raw.yaml")
  expected = {"imaging": ["cell_type"], "spots": ["spatial_domain"], "cells": ["cell_type"], "vendor_only": []}
  for name, ground_truth in expected.items():
    store = annotate_artifacts.open_spatialdata(synthetic_stores / f"{name}.spatialdata.zarr")
    structure = annotate_artifacts._spatialdata_structure(store, spec)
    summary = annotate_artifacts._spatialdata_summary(store, structure)[1]
    assert summary["ground_truth"] == ground_truth, name
    for label in summary["ground_truth"]:
      annotate_artifacts.check_label(vocab, label, "ground_truth")


def test_store_schema_version(tmp_path):
  import anndata as ad
  import numpy as np
  import zarr

  current = annotate_artifacts.dataset_metadata.SCHEMA_VERSION
  ad.AnnData(X=np.zeros((2, 2)), uns={"dataset_schema_version": current}).write_zarr(tmp_path / "v2.zarr")
  ad.AnnData(X=np.zeros((2, 2)), uns={"dataset_id": "old"}).write_zarr(tmp_path / "v1.zarr")
  assert annotate_artifacts.store_schema_version(tmp_path / "v2.zarr", "anndata_zarr") == current
  assert annotate_artifacts.store_schema_version(tmp_path / "v1.zarr", "anndata_zarr") is None
  zarr.open_group(tmp_path / "spatial.zarr", mode="w").attrs["dataset_schema_version"] = current
  assert annotate_artifacts.store_schema_version(tmp_path / "spatial.zarr", "spatialdata_zarr") == current
  zarr.open_group(tmp_path / "spatial_v1.zarr", mode="w")
  assert annotate_artifacts.store_schema_version(tmp_path / "spatial_v1.zarr", "spatialdata_zarr") is None


def test_version_problem(tmp_path):
  import anndata as ad
  import numpy as np

  ad.AnnData(X=np.zeros((2, 2)), uns={"dataset_id": "old"}).write_zarr(tmp_path / "v1.zarr")
  ad.AnnData(
    X=np.zeros((2, 2)), uns={"dataset_schema_version": annotate_artifacts.dataset_metadata.SCHEMA_VERSION}
  ).write_zarr(tmp_path / "v2.zarr")
  spec = REPO_ROOT / "src/api/file_scrnaseq_raw.yaml"

  class Artifact:
    path = tmp_path / "v1.zarr"

  assert "version 1" in annotate_artifacts.version_problem(Artifact, spec)
  Artifact.path = tmp_path / "v2.zarr"
  assert annotate_artifacts.version_problem(Artifact, spec) is None
  # a dataset of 2.0.0 is annotated too, one of a version that is not known is not
  for version, problem in [("2.0.0", None), ("3.0.0", "can't annotate: dataset metadata has version 3.0.0, not 2.0.0 or 2.1.0; rebuild it")]:
    ad.AnnData(X=np.zeros((2, 2)), uns={"dataset_schema_version": version}).write_zarr(tmp_path / f"{version}.zarr")
    Artifact.path = tmp_path / f"{version}.zarr"
    assert annotate_artifacts.version_problem(Artifact, spec) == problem


def test_annotate_all_goes_on_after_a_failure(capsys):
  artifacts = [type("Artifact", (), {"uid": uid}) for uid in ("a", "b", "c")]

  def annotate(artifact, spec, modality=None, force=False):
    if artifact.uid == "b":
      raise ValueError("column 'dataset_license' not in dataframe")
    return "annotate"

  failed = annotate_artifacts.annotate_all([(artifact, None, None) for artifact in artifacts], annotate=annotate)
  assert [artifact.uid for artifact, _ in failed] == ["b"]
  output = capsys.readouterr().out
  assert "a: annotated" in output and "c: annotated" in output and "b: failed: ValueError" in output
