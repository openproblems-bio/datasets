import copy
from types import SimpleNamespace

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest

import dataset_metadata as dm
import spatialdata_test_data
from dataset_metadata import (
  FIELDS,
  ITEMS,
  LICENSES,
  METHODS,
  MIXED,
  SCHEMA_VERSION,
  SOURCE_ID_PREFIXES,
  SOURCES,
  check,
  check_arguments,
  constants,
  dataset_store,
  distinct,
  drop_absent,
  ground_truth,
  inventory,
  present_items,
  provenance_descriptions,
  provenance_keys,
  read,
  summarise,
  update,
  update_constants,
)

DESCRIPTION = "Made by someone."
# a publication without a DOI
BIBTEX = (
  '@inproceedings{luecken2021neurips, author = {Luecken, Malte and M\\"{u}ller, Michaela}, pages = {}, '
  "title = {A sandbox for {DNA}, {RNA}, and proteins}, url = {https://example.org/paper.pdf}, year = {2021}}"
)
HUMAN = {"organism": ["Homo sapiens"], "organism_ontology_term_id": ["NCBITaxon:9606"]}
MOUSE = {"organism": ["Mus musculus"], "organism_ontology_term_id": ["NCBITaxon:10090"]}


def _dataset():
  """The inventory of a human dataset with cell types and batches, which has no problems."""
  return {
    "slot": "uns",
    "store": {
      "dataset_id": "x",
      "dataset_name": "X",
      "dataset_summary": "A dataset.",
      "dataset_description": "A dataset for tests.",
      "dataset_url": "https://example.org/x",
      "dataset_license": "CC-BY-4.0",
      "dataset_license_url": "https://example.org/x/licence",
      "dataset_data_access": "open",
      "dataset_genome_reference": "GRCh38",
      "dataset_gene_annotation": "GENCODE v32",
      "dataset_cell_filtering": "author_filtered",
      "dataset_schema_version": SCHEMA_VERSION,
      "dataset_organism": "Homo sapiens",
      "dataset_organism_ontology_term_id": "NCBITaxon:9606",
      "dataset_assay_ontology_term_id": "EFO:0009922",
      "dataset_tissue_ontology_term_id": MIXED,
      "counts_source": "vendor",
      "counts_source_description": DESCRIPTION,
      "batch_source": "author",
      "batch_source_description": DESCRIPTION,
      "cell_type_source": "author",
      "cell_type_method": "both",
      "cell_type_source_description": DESCRIPTION,
    },
    "obs_columns": [
      "organism", "organism_ontology_term_id", "assay_ontology_term_id", "tissue_ontology_term_id", "batch",
      "cell_type", "cell_type_ontology_term_id",
    ],
    "values": {
      **HUMAN,
      "assay_ontology_term_id": ["EFO:0009922"],
      "tissue_ontology_term_id": ["UBERON:0000178", "UBERON:0002371"],
      "batch": ["a", "b"],
      "cell_type": ["B cell", "T cell"],
      "cell_type_ontology_term_id": ["CL:0000084", "CL:0000236"],
    },
  }


def _with(**store):
  """`_dataset()` with these keys of its store set, or removed when None."""
  dataset = _dataset()
  for key, value in store.items():
    if value is None:
      dataset["store"].pop(key, None)
    else:
      dataset["store"][key] = value
  return dataset


def _without_column(dataset, *columns):
  for column in columns:
    dataset["obs_columns"].remove(column)
    dataset["values"].pop(column, None)
  return dataset


def test_a_complete_dataset_has_no_problems():
  assert check(_dataset()) == []


def test_check_does_not_change_the_inventory():
  dataset = _dataset()
  before = copy.deepcopy(dataset)
  check(dataset)
  assert dataset == before


# fields

@pytest.mark.parametrize("key", [key for key, field in FIELDS.items() if field.required])
def test_required_fields(key):
  assert f"uns['{key}'] is missing" in check(_with(**{key: None}))


# the link to the licence is only optional when no licence was found, see below
@pytest.mark.parametrize(
  "key", [key for key, field in FIELDS.items() if not field.required and key != "dataset_license_url"]
)
def test_optional_fields(key):
  assert not [message for message in check(_with(**{key: None})) if f"'{key}'" in message]


def test_every_field_says_whether_it_is_required_and_what_it_is():
  for key, field in FIELDS.items():
    assert isinstance(field.required, bool) and field.description.endswith("."), key
    for value in field.values:
      assert f"`{value}`" in field.description, (key, value)


def test_messages_name_the_store():
  dataset = _with(dataset_license=None)
  dataset["slot"] = "attrs"
  assert "attrs['dataset_license'] is missing" in check(dataset)


@pytest.mark.parametrize("value", ["", "  ", "​", 3, ["a"], {"a": 1}])
def test_text_fields(value):
  assert check(_with(dataset_name=value)) == [f"uns['dataset_name'] is {value!r}, expected text"]


@pytest.mark.parametrize(
  ("key", "value", "expected"),
  [
    ("dataset_url", "example.org", "a http(s) URL"),
    ("dataset_url", "https://example.org/a b", "a http(s) URL"),
    ("dataset_license_url", "ftp://example.org", "a http(s) URL"),
    ("dataset_license", "CC BY 4.0", "an SPDX identifier"),
    ("dataset_license", "CC-BY-4", "an SPDX identifier"),
    ("dataset_license", "LicenseRef-", "an SPDX identifier"),
    ("dataset_license", "unknown", "an SPDX identifier"),
    ("dataset_data_access", "public", "open or controlled or not_applicable"),
    ("dataset_cell_filtering", "filtered", "unfiltered or author_filtered or not_reported"),
    ("dataset_schema_version", "1.0.0", "2.0.0 or 2.1.0"),
  ],
)
def test_field_values(key, value, expected):
  messages = check(_with(**{key: value}))
  assert len(messages) == 1 and messages[0].startswith(f"uns['{key}'] is '{value}', expected {expected}"), messages


@pytest.mark.parametrize("licence", [*LICENSES, "LicenseRef-Allen-Institute-Terms-of-Use", "LicenseRef-10x.terms"])
def test_licences(licence):
  assert check(_with(dataset_license=licence)) == []


def test_a_licence_needs_a_link_unless_none_was_found():
  assert check(_with(dataset_license_url=None)) == [
    "uns['dataset_license_url'] is missing, but the licence is 'CC-BY-4.0'"
  ]
  assert check(_with(dataset_license="NOASSERTION", dataset_license_url=None)) == []
  assert check(_with(dataset_license="NOASSERTION")) == []
  # an invalid licence is reported once
  assert len(check(_with(dataset_license="CC BY", dataset_license_url=None))) == 1


@pytest.mark.parametrize("value", ["not_reported", "not_applicable", "GRCm39"])
def test_measurement_fields_take_text(value):
  assert check(_with(dataset_genome_reference=value, dataset_gene_annotation=value)) == []


@pytest.mark.parametrize(
  ("key", "valid", "invalid"),
  [
    ("dataset_reference", ["10.1038/s41587-023-01881-x", "10.1101/2021.01.01.425001"], "https://doi.org/10.1038/x"),
    # a publication without a DOI is given by its BibTeX entry, not by the key of an entry in a bibliography
    ("dataset_reference", ["10.1016/j.cell.2021.04.048", BIBTEX], "doi:10.1016/j.cell.2021.04.048"),
    ("dataset_reference", [BIBTEX], "luecken2021neurips"),
    ("dataset_reference", [BIBTEX], "Luecken et al. 2021"),
    ("dataset_source_id", ["geo:GSE194122", "cellxgene.collection:b52eb423-5d0d-4645-b217-e1c6d38b2e72"], "GSE194122"),
    ("dataset_source_id", ["zenodo.record:12785822", "doi:10.5281/zenodo.12785822"], "GEO:GSE194122"),
    ("dataset_source_id", ["insdc.sra:SRP000001"], "geo:"),
    ("dataset_source_id", ["dbgap:phs000424.v9.p2"], "geo:GSE 1"),
  ],
)
def test_lists(key, valid, invalid):
  assert check(_with(**{key: valid})) == []
  messages = check(_with(**{key: [*valid, invalid]}))
  assert len(messages) == 1 and messages[0].startswith(f"uns['{key}'] is '{invalid}', expected "), messages


@pytest.mark.parametrize("key", [key for key, field in FIELDS.items() if field.multiple])
@pytest.mark.parametrize("value", ["10.1038/x", [], ("a",)])
def test_lists_are_lists(key, value):
  assert f"uns['{key}'] is {value!r}, expected a list of one or more values" in check(_with(**{key: value}))


def test_lists_have_each_value_once():
  messages = check(_with(dataset_reference=["10.1038/x", "10.1038/x"]))
  assert messages == ["uns['dataset_reference'] has the same value more than once: ['10.1038/x', '10.1038/x']"]


@pytest.mark.parametrize("prefix", SOURCE_ID_PREFIXES)
def test_source_id_prefixes(prefix):
  assert check(_with(dataset_source_id=[f"{prefix}:A1"])) == []


@pytest.mark.parametrize("key", ["dataset_licence", "dataset_organ", "dataset_technology", "dataset_version"])
def test_unknown_dataset_fields(key):
  assert check(_with(**{key: "x"})) == [f"uns['{key}'] is not a field of the dataset metadata"]


def test_other_keys_of_the_store_are_ignored():
  assert check(_with(normalization_id="log_cp10k", knn={"k": 30}, micrometers_per_unit=0.2125)) == []


# access to human data

def test_human_data_says_how_it_can_be_accessed():
  assert check(_with(dataset_data_access="controlled")) == []
  assert check(_with(dataset_data_access="not_applicable")) == [
    "uns['dataset_data_access'] is 'not_applicable', but the dataset has human observations (NCBITaxon:9606), "
    "expected open or controlled"
  ]


def test_other_data_has_no_access_rule():
  dataset = _with(
    dataset_organism="Mus musculus", dataset_organism_ontology_term_id="NCBITaxon:10090",
    dataset_data_access="not_applicable",
  )
  dataset["values"] |= MOUSE
  assert check(dataset) == []
  dataset["store"]["dataset_data_access"] = "open"
  assert check(dataset) == [
    "uns['dataset_data_access'] is 'open', but the dataset has no human observations (NCBITaxon:9606), "
    "expected not_applicable"
  ]


def test_a_dataset_with_some_human_observations_is_human_data():
  dataset = _with(dataset_organism=MIXED, dataset_organism_ontology_term_id=MIXED)
  dataset["values"] |= {
    "organism": ["Homo sapiens", "Mus musculus"],
    "organism_ontology_term_id": ["NCBITaxon:10090", "NCBITaxon:9606"],
  }
  assert check(dataset) == []
  dataset["store"]["dataset_data_access"] = "not_applicable"
  assert len(check(dataset)) == 1


# organism, assay and tissue

@pytest.mark.parametrize(
  ("values", "expected"),
  [
    (["a"], "a"),
    (["a", "b"], MIXED),
    (["a", None], MIXED),
    ([None], None),
    ([], None),
  ],
)
def test_summarise(values, expected):
  assert summarise(values) == expected


def test_distinct():
  assert distinct(pd.Series(["b", "a", "b"])) == ["a", "b"]
  assert distinct(pd.Series(["b", None, "a"])) == ["a", "b", None]
  assert distinct(pd.Categorical(["b", np.nan, "b"], categories=["a", "b"])) == ["b", None]
  assert distinct(pd.Series([np.nan, None])) == [None]
  assert distinct(pd.Series([], dtype=str)) == []
  assert distinct(pd.Series([True, False])) == ["False", "True"]


def test_constants():
  obs = pd.DataFrame({
    "organism": pd.Categorical(["Homo sapiens"] * 3),
    "organism_ontology_term_id": ["NCBITaxon:9606"] * 3,
    "tissue_ontology_term_id": ["UBERON:0000178", "UBERON:0002371", "UBERON:0000178"],
    "assay": ["10x 3' v3", None, "10x 3' v3"],
    "cell_type": ["a", "b", "c"],
  })
  assert constants(obs) == {
    "dataset_organism": "Homo sapiens",
    "dataset_organism_ontology_term_id": "NCBITaxon:9606",
    "dataset_assay": MIXED,
    "dataset_tissue_ontology_term_id": MIXED,
  }
  with pytest.raises(ValueError, match="Column 'tissue' of the cell table has no values"):
    constants(obs.assign(tissue=None))


def test_the_dataset_level_value_follows_from_the_cell_table():
  assert check(_with(dataset_organism="Mus musculus")) == [
    "uns['dataset_organism'] is 'Mus musculus', expected 'Homo sapiens': column organism of the cell table has "
    "'Homo sapiens'"
  ]
  assert check(_with(dataset_tissue_ontology_term_id="UBERON:0000178")) == [
    "uns['dataset_tissue_ontology_term_id'] is 'UBERON:0000178', expected 'mixed': column tissue_ontology_term_id of "
    "the cell table has 'UBERON:0000178', 'UBERON:0002371'"
  ]
  assert check(_with(dataset_organism=["Homo sapiens"])) == [
    "uns['dataset_organism'] is ['Homo sapiens'], expected 'Homo sapiens': column organism of the cell table has "
    "'Homo sapiens'"
  ]


def test_the_dataset_level_value_exists_exactly_when_the_column_does():
  assert check(_with(dataset_organism=None)) == [
    "uns['dataset_organism'] is missing, expected 'Homo sapiens' as in column organism of the cell table"
  ]
  assert check(_with(dataset_tissue="blood")) == [
    "uns['dataset_tissue'] is set, but the cell table has no tissue column"
  ]


def test_observations_without_a_value_make_a_dataset_mixed():
  dataset = _dataset()
  dataset["values"]["assay_ontology_term_id"] = ["EFO:0009922", None]
  assert check(dataset) == [
    "uns['dataset_assay_ontology_term_id'] is 'EFO:0009922', expected 'mixed': column assay_ontology_term_id of the "
    "cell table has 'EFO:0009922', no value"
  ]
  dataset["store"]["dataset_assay_ontology_term_id"] = MIXED
  assert check(dataset) == []


def test_many_values_are_not_all_listed():
  dataset = _with(dataset_tissue_ontology_term_id="UBERON:1")
  dataset["values"]["tissue_ontology_term_id"] = [f"UBERON:{i}" for i in range(8)]
  (message,) = check(dataset)
  assert message.endswith("has 'UBERON:0', 'UBERON:1', 'UBERON:2', 'UBERON:3', 'UBERON:4' and 3 more")


def test_a_column_needs_values():
  dataset = _dataset()
  dataset["values"]["assay_ontology_term_id"] = [None]
  assert check(dataset) == ["column assay_ontology_term_id of the cell table has no values"]


def test_mixed_is_not_a_value_of_the_cell_table():
  dataset = _with(dataset_assay_ontology_term_id=MIXED)
  dataset["values"]["assay_ontology_term_id"] = ["EFO:0009922", MIXED]
  assert check(dataset) == [
    "column assay_ontology_term_id of the cell table has the value 'mixed', which only the dataset store uses"
  ]


@pytest.mark.parametrize("column", ["organism", "organism_ontology_term_id"])
def test_every_dataset_has_an_organism(column):
  dataset = _without_column(_with(**{f"dataset_{column}": None}), column)
  assert check(dataset) == [f"the cell table has no {column} column"]


# where the items come from

def test_items():
  assert list(ITEMS) == ["counts", "batch", "cell_type"]
  assert [name for name, item in ITEMS.items() if item.annotation] == ["cell_type"]
  assert provenance_keys("counts", ITEMS["counts"]) == ["counts_source", "counts_source_description"]
  assert provenance_keys("cell_type", ITEMS["cell_type"]) == [
    "cell_type_source", "cell_type_method", "cell_type_source_description",
  ]


def test_present_items():
  dataset = _dataset()
  assert present_items(dataset) == ["counts", "batch", "cell_type"]
  dataset["values"]["cell_type"] = ["unknown", None]
  dataset["values"]["cell_type_ontology_term_id"] = ["unknown"]
  dataset["values"]["batch"] = [None]
  assert present_items(dataset) == ["counts"]
  # an ontology term alone is a cell type annotation
  dataset["values"]["cell_type_ontology_term_id"] = ["CL:0000084", "unknown"]
  assert present_items(dataset) == ["counts", "cell_type"]
  assert present_items(_without_column(_dataset(), "batch", "cell_type", "cell_type_ontology_term_id")) == ["counts"]


@pytest.mark.parametrize(
  ("name", "what"), [("counts", "counts"), ("batch", "batch labels"), ("cell_type", "cell type annotations")]
)
def test_an_item_has_its_keys(name, what):
  for key in provenance_keys(name, ITEMS[name]):
    assert check(_with(**{key: None})) == [f"uns['{key}'] is missing for the {what}"]


def test_only_an_item_of_the_dataset_has_keys():
  dataset = _without_column(_dataset(), "batch", "cell_type", "cell_type_ontology_term_id")
  assert check(dataset) == [
    "uns['batch_source'] is set, but the dataset has no batch labels",
    "uns['batch_source_description'] is set, but the dataset has no batch labels",
    "uns['cell_type_source'] is set, but the dataset has no cell type annotations",
    "uns['cell_type_method'] is set, but the dataset has no cell type annotations",
    "uns['cell_type_source_description'] is set, but the dataset has no cell type annotations",
  ]
  for key in ["batch_source", "batch_source_description", *provenance_keys("cell_type", ITEMS["cell_type"])]:
    del dataset["store"][key]
  assert check(dataset) == []


@pytest.mark.parametrize("source", SOURCES)
def test_sources(source):
  assert check(_with(counts_source=source, batch_source=source)) == []


@pytest.mark.parametrize("source", ["authors", "derived", "", ["author"]])
def test_other_sources(source):
  assert check(_with(counts_source=source)) == [
    f"uns['counts_source'] is {source!r}, expected author or vendor or third_party or loader"
  ]


@pytest.mark.parametrize("method", METHODS)
def test_methods(method):
  assert check(_with(cell_type_method=method)) == []


@pytest.mark.parametrize("method", ["clustering", "", ["manual"]])
def test_other_methods(method):
  assert check(_with(cell_type_method=method)) == [
    f"uns['cell_type_method'] is {method!r}, expected manual or algorithmic or both or unknown"
  ]


def test_only_annotations_have_a_method():
  assert check(_with(counts_method="algorithmic")) == [
    "uns['counts_method'] is set, but only annotations have a method, not counts"
  ]


@pytest.mark.parametrize("method", ["manual", "both", "unknown"])
def test_a_loader_only_derives(method):
  assert check(_with(cell_type_source="loader", cell_type_method=method)) == [
    f"uns['cell_type_method'] is '{method}', but a loader only derives values (source 'loader'), expected algorithmic"
  ]
  assert check(_with(cell_type_source="loader", cell_type_method="algorithmic")) == []


@pytest.mark.parametrize("description", ["", " \n", "​", 3])
def test_a_source_has_a_description(description):
  assert check(_with(counts_source_description=description)) == [
    f"uns['counts_source_description'] is {description!r}, expected one or two sentences"
  ]


def test_ground_truth_is_made_or_verified_by_people():
  assert ground_truth(_dataset()) == ["cell types"]
  assert ground_truth(_with(cell_type_method="manual")) == ["cell types"]
  assert ground_truth(_with(cell_type_source="third_party")) == ["cell types"]
  assert ground_truth(_with(cell_type_method="algorithmic")) == []
  assert ground_truth(_with(cell_type_method="unknown")) == []
  assert ground_truth(_without_column(_dataset(), "cell_type", "cell_type_ontology_term_id")) == []


# annotation columns

def _annotated(*columns, **store):
  dataset = _with(annotation_columns=list(columns), **store)
  dataset["obs_columns"] += columns
  return dataset


def _triple(column, source="author", method="manual"):
  return {
    f"{column}_source": source, f"{column}_method": method, f"{column}_source_description": DESCRIPTION,
  }


def test_annotation_columns_have_a_source_and_a_method():
  assert check(_annotated("author_cell_type", **_triple("author_cell_type"))) == []
  assert check(_annotated("author_cell_type")) == [
    f"uns['{key}'] is missing for the `author_cell_type` annotations"
    for key in ["author_cell_type_source", "author_cell_type_method", "author_cell_type_source_description"]
  ]
  assert check(_annotated("lineage", **_triple("lineage", "loader", "manual"))) == [
    "uns['lineage_method'] is 'manual', but a loader only derives values (source 'loader'), expected algorithmic"
  ]


def test_annotation_columns_are_columns_of_the_cell_table():
  dataset = _with(annotation_columns=["lineage"], **_triple("lineage"))
  assert check(dataset) == ["uns['annotation_columns'] names 'lineage', which is not a column of the cell table"]


def test_annotation_columns_are_not_items():
  assert check(_annotated("cell_type")) == [
    "uns['annotation_columns'] names 'cell_type', which already is an item of a dataset"
  ]


def test_a_source_belongs_to_an_item_or_an_annotation_column():
  dataset = _with(**_triple("lineage"))
  dataset["obs_columns"].append("lineage")
  assert check(dataset) == [
    "uns['lineage_source'] is the source of 'lineage', which is not an item of a dataset or one of its "
    "annotation_columns",
    "uns['lineage_source_description'] is the source of 'lineage', which is not an item of a dataset or one of its "
    "annotation_columns",
  ]


def test_more_items():
  """A modality adds its own items, as the spatial datasets do."""
  items = {**ITEMS, "spatial_domain": dm.Item(
    "spatial domain annotations", lambda inventory: "spatial_domain" in inventory["obs_columns"],
    annotation=True, ground_truth="spatial domains",
  )}
  dataset = _with(spatial_domain_source="vendor", spatial_domain_method="manual",
                  spatial_domain_source_description=DESCRIPTION)
  assert len(check(dataset)) == 2 and len(check(dataset, items)) == 3
  dataset["obs_columns"].append("spatial_domain")
  assert check(dataset, items) == []
  assert ground_truth(dataset, items) == ["cell types", "spatial domains"]


# the descriptions of the specs

def test_provenance_descriptions():
  assert provenance_descriptions("cell_type", ITEMS["cell_type"]) == {
    "cell_type_source": (
      "Who made the cell type annotations: `author`, `vendor`, `third_party` or `loader`.\n"
      "Absent when the dataset has no cell type annotations."
    ),
    "cell_type_method": (
      "Method that produced the cell type annotations: `manual`, `algorithmic`, `both` or `unknown`.\n"
      "Absent when the dataset has no cell type annotations."
    ),
    "cell_type_source_description": (
      "Who made the cell type annotations, and how, in one or two sentences.\n"
      "Absent when the dataset has no cell type annotations."
    ),
  }
  counts = provenance_descriptions("counts", ITEMS["counts"], required=True)
  assert list(counts) == ["counts_source", "counts_source_description"]
  assert counts["counts_source_description"] == (
    "Who made the counts, and how: the pipeline and its version, in one or two sentences."
  )
  batch = provenance_descriptions("batch", ITEMS["batch"])
  assert batch["batch_source_description"].startswith("What a batch of this dataset is")


def test_constant_fields():
  assert dm.CONSTANT_COLUMNS == (
    "organism", "organism_ontology_term_id", "assay", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id",
  )
  assert dm.constant_key("tissue") == "dataset_tissue"
  assert "`mixed`" in dm.constant_description("tissue") and "`obs.tissue`" in dm.constant_description("tissue")
  assert not set(map(dm.constant_key, dm.CONSTANT_COLUMNS)) & set(FIELDS)


# reading and writing objects

PAR = {
  "dataset_id": "x",
  "dataset_name": "X",
  "dataset_summary": "A dataset.",
  "dataset_description": "A dataset for tests.",
  "dataset_url": "https://example.org/x",
  "dataset_reference": ["10.1038/s41587-023-01881-x"],
  "dataset_source_id": ["geo:GSE194122"],
  "dataset_license": "CC-BY-4.0",
  "dataset_license_url": "https://example.org/x/licence",
  "dataset_data_access": "open",
  "dataset_genome_reference": "GRCh38",
  "dataset_gene_annotation": "not_reported",
  "dataset_cell_filtering": "not_reported",
  "dataset_gene_panel": None,
  "counts_source": "author",
  "counts_source_description": DESCRIPTION,
  "cell_type_source": "author",
  "cell_type_method": "both",
  "cell_type_source_description": DESCRIPTION,
  "annotation_columns": ["author_cell_type"],
  "annotation_columns_source": ["author"],
  "annotation_columns_method": ["manual"],
  "annotation_columns_source_description": [DESCRIPTION],
  "output": "raw.anndata.zarr",
}


def _obs(n=6):
  return pd.DataFrame(
    {
      "organism": pd.Categorical(["Homo sapiens"] * n),
      "organism_ontology_term_id": pd.Categorical(["NCBITaxon:9606"] * n),
      "assay_ontology_term_id": pd.Categorical(["EFO:0009922"] * (n - 1) + ["EFO:0009899"]),
      "tissue_ontology_term_id": pd.Categorical(["UBERON:0000178"] * n),
      "cell_type": pd.Categorical(["B cell", "T cell"] * (n // 2)),
      "author_cell_type": ["B", "CD4 T"] * (n // 2),
    },
    index=[f"cell{i}" for i in range(n)],
  )


def _adata():
  obs = _obs()
  var = pd.DataFrame(index=["g1", "g2"])
  adata = ad.AnnData(obs=obs, var=var, layers={"counts": np.ones((len(obs), 2), dtype=int)})
  adata.uns = dataset_store(PAR, adata.obs)
  return adata


def test_dataset_store():
  store = dataset_store(PAR, _obs())
  assert store["dataset_schema_version"] == SCHEMA_VERSION
  assert store["dataset_organism"] == "Homo sapiens" and store["dataset_assay_ontology_term_id"] == MIXED
  assert store["author_cell_type_method"] == "manual" and store["author_cell_type_source_description"] == DESCRIPTION
  # unset arguments, and arguments that are not metadata, are left out
  assert not {"dataset_gene_panel", "batch_source", "output", "annotation_columns_source"} & set(store)
  assert check(inventory(store, _obs())) == []


def test_dataset_store_needs_a_source_per_annotation_column():
  with pytest.raises(ValueError, match="'annotation_columns_method' has 0 values, expected one for each of the 1"):
    dataset_store({**PAR, "annotation_columns_method": None}, _obs())
  store = dataset_store({key: value for key, value in PAR.items() if not key.startswith("annotation_columns")}, _obs())
  assert "annotation_columns" not in store


def test_inventory():
  store = {"dataset_reference": np.array(["10.1038/x"]), "n": np.int64(3), "knn": {"k": 30}}
  result = inventory(store, _obs(), "attrs")
  assert result == {
    "slot": "attrs",
    "store": {"dataset_reference": ["10.1038/x"], "n": 3, "knn": {"k": 30}},
    "obs_columns": [
      "organism", "organism_ontology_term_id", "assay_ontology_term_id", "tissue_ontology_term_id", "cell_type",
      "author_cell_type",
    ],
    "values": {
      "organism": ["Homo sapiens"],
      "organism_ontology_term_id": ["NCBITaxon:9606"],
      "assay_ontology_term_id": ["EFO:0009899", "EFO:0009922"],
      "tissue_ontology_term_id": ["UBERON:0000178"],
      "cell_type": ["B cell", "T cell"],
    },
  }


def test_anndata_survives_a_round_trip(tmp_path):
  adata = _adata()
  assert check(inventory(*read(adata))) == []
  adata.write_zarr(tmp_path / "raw.anndata.zarr")
  stored = ad.read_zarr(tmp_path / "raw.anndata.zarr")
  store, obs, slot = read(stored)
  assert slot == "uns" and not isinstance(store["dataset_reference"], list)
  assert check(inventory(store, obs, slot)) == []


def test_mudata_survives_a_round_trip(tmp_path):
  adata = _adata()
  rna = ad.AnnData(var=adata.var, obs=pd.DataFrame(index=adata.obs_names), layers=dict(adata.layers))
  mdata = md.MuData({"rna": rna})
  mdata.obs = adata.obs
  mdata.uns = dict(adata.uns)
  assert check(inventory(*read(mdata))) == []
  mdata.write_zarr(tmp_path / "raw.mudata.zarr")
  assert check(inventory(*read(md.read_zarr(tmp_path / "raw.mudata.zarr")))) == []


def test_update_constants():
  adata = _adata()
  assert adata.uns["dataset_assay_ontology_term_id"] == MIXED
  subset = adata[adata.obs["assay_ontology_term_id"] == "EFO:0009922"].copy()
  assert check(inventory(*read(subset))) == [
    "uns['dataset_assay_ontology_term_id'] is 'mixed', expected 'EFO:0009922': column assay_ontology_term_id of the "
    "cell table has 'EFO:0009922'"
  ]
  update_constants(subset)
  assert subset.uns["dataset_assay_ontology_term_id"] == "EFO:0009922"
  assert check(inventory(*read(subset))) == []
  # a key whose column is gone is removed
  del subset.obs["tissue_ontology_term_id"]
  update_constants(subset)
  assert "dataset_tissue_ontology_term_id" not in subset.uns


def test_read_spatialdata():
  sdata = spatialdata_test_data.imaging()
  store, obs, slot = read(sdata)
  assert slot == "attrs" and store is sdata.attrs and obs is sdata.tables["table"].obs
  update_constants(sdata)
  assert sdata.attrs["dataset_organism_ontology_term_id"] == "NCBITaxon:10090"
  assert inventory(store, obs, slot)["values"]["organism"] == ["Mus musculus"]


def test_read_takes_any_object_with_a_store_and_a_cell_table():
  obj = SimpleNamespace(uns={"dataset_id": "x"}, obs=_obs())
  assert read(obj) == (obj.uns, obj.obs, "uns")


def test_update_drops_the_sources_of_what_a_subset_lost():
  adata = _adata()
  adata.obs["cell_type"] = adata.obs["cell_type"].astype(object)
  adata.obs.loc[adata.obs["assay_ontology_term_id"] == "EFO:0009922", "cell_type"] = None
  subset = adata[adata.obs["assay_ontology_term_id"] == "EFO:0009922"].copy()
  assert {"cell_type_source", "cell_type_method", "cell_type_source_description"} <= set(subset.uns)
  update(subset)
  assert not {"cell_type_source", "cell_type_method", "cell_type_source_description"} & set(subset.uns)
  assert subset.uns["dataset_assay_ontology_term_id"] == "EFO:0009922" and "counts_source" in subset.uns
  assert check(inventory(*read(subset))) == []


def test_drop_absent_takes_the_items_of_a_modality():
  extra = {"image": dm.Item("morphology image (`image`)", lambda inventory: "image" in inventory["images"])}
  store = {"image_source": "vendor", "image_source_description": DESCRIPTION, "counts_source": "vendor"}
  drop_absent(store, {"images": ["image"], "values": {}}, {**ITEMS, **extra})
  assert set(store) == {"image_source", "image_source_description", "counts_source"}
  drop_absent(store, {"images": [], "values": {}}, {**ITEMS, **extra})
  assert set(store) == {"counts_source"}


# what a loader can check before it loads data

def test_check_arguments():
  assert check_arguments(PAR) == []
  # arguments that say nothing about an item the data may not have are fine
  optional = ["batch_source", "batch_source_description", "cell_type_source", "cell_type_method"]
  assert check_arguments({key: value for key, value in PAR.items() if key not in optional}) == [
    "par['cell_type_source'] is missing for the cell type annotations",
    "par['cell_type_method'] is missing for the cell type annotations",
  ]
  without_cell_types = [*optional, "cell_type_source_description"]
  assert check_arguments({key: value for key, value in PAR.items() if key not in without_cell_types}) == []


def test_check_arguments_reports_fields_and_sources():
  assert check_arguments({**PAR, "dataset_license": "CC-BY", "counts_source": "10x", "cell_type_method": "expert"}) == [
    "par['dataset_license'] is 'CC-BY', expected an SPDX identifier that `dataset_metadata.LICENSES` lists (such as "
    "CC-BY-4.0), LicenseRef-<name> for terms without one, or NOASSERTION when no licence was found",
    "par['counts_source'] is '10x', expected author or vendor or third_party or loader",
    "par['cell_type_method'] is 'expert', expected manual or algorithmic or both or unknown",
  ]
  assert check_arguments({**PAR, "dataset_url": None}) == ["par['dataset_url'] is missing"]


def test_check_arguments_checks_the_annotation_columns():
  assert check_arguments({**PAR, "annotation_columns_method": ["manual", "both"]}) == [
    "par['annotation_columns_method'] has 2 values, expected one for each of the 1 annotation_columns",
    "par['author_cell_type_method'] is missing for the `author_cell_type` annotations",
  ]
  assert check_arguments({**PAR, "annotation_columns_source": ["somebody"]}) == [
    "par['author_cell_type_source'] is 'somebody', expected author or vendor or third_party or loader"
  ]


def test_check_arguments_checks_the_disease():
  assert check_arguments({**PAR, "disease": "normal", "disease_ontology_term_id": "PATO:0000461"}) == []
  assert check_arguments({**PAR, "disease": "normal"}) == dm.disease_problems({"disease": "normal"}) != []


def test_disease_problems():
  disease = {"disease": "normal", "disease_ontology_term_id": "PATO:0000461"}
  assert dm.disease_problems(PAR) == []
  assert dm.disease_problems({**PAR, **disease}) == []
  assert dm.disease_problems({**PAR, "disease": None, "disease_ontology_term_id": None}) == []
  assert dm.disease_problems({**PAR, **disease, "disease_ontology_term_id": None}) == [
    "par['disease_ontology_term_id'] is missing, but par['disease'] is set: disease and disease_ontology_term_id are "
    "only given together"
  ]
  assert dm.disease_problems({**PAR, "disease_ontology_term_id": "PATO:0000461"}) == [
    "par['disease'] is missing, but par['disease_ontology_term_id'] is set: disease and disease_ontology_term_id are "
    "only given together"
  ]


def test_a_dataset_of_version_2_0_0_is_valid_unless_it_has_a_key():
  # 2.1.0 only changed how a reference without a DOI is given, so a dataset with DOIs alone is the same in both
  assert check(_with(dataset_schema_version="2.0.0")) == []
  assert check(_with(dataset_schema_version="2.0.0", dataset_reference=["10.1038/s41587-023-01881-x"])) == []
  messages = check(_with(dataset_schema_version="2.0.0", dataset_reference=["luecken2021neurips"]))
  assert len(messages) == 1 and messages[0].startswith("uns['dataset_reference'] is 'luecken2021neurips'"), messages
  messages = check(_with(dataset_schema_version="1.0.0"))
  assert messages == ["uns['dataset_schema_version'] is '1.0.0', expected 2.0.0 or 2.1.0"], messages


@pytest.mark.parametrize("value", ["10.1038/s41587-023-01881-x", "10.1101/2021.01.01.425001"])
def test_a_reference_is_a_doi(value):
  assert dm.is_doi(value) and dm.bibtex_entry(value) is None
  assert check(_with(dataset_reference=[value])) == []


@pytest.mark.parametrize(
  ("value", "entry"),
  [
    (BIBTEX, ("inproceedings", "luecken2021neurips", {
      "author": 'Luecken, Malte and M\\"uller, Michaela', "pages": "", "title": "A sandbox for DNA, RNA, and proteins",
      "url": "https://example.org/paper.pdf", "year": "2021",
    })),
    # values in quotes, a number and a month without delimiters, a comma after the last field
    ('@Article{ smith-2020:data , Title = "A {B}ig {\\"u} title", year = 2020, month = nov, }',
     ("article", "smith-2020:data", {"title": 'A Big \\"u title', "year": "2020", "month": "nov"})),
    ('@misc{10x2018pbmc, title = {say "hi" {now}}, note = ""}', ("misc", "10x2018pbmc", {"title": 'say "hi" now', "note": ""})),
  ],
)
def test_a_reference_is_a_bibtex_entry(value, entry):
  assert not dm.is_doi(value)
  assert dm.bibtex_entry(value) == entry
  assert check(_with(dataset_reference=[value])) == []


@pytest.mark.parametrize("value", [
  # the key of an entry, or its citation in words
  "luecken2021neurips",
  "Luecken et al. 2021",
  # not one complete entry: cut off, with text after it, two of them, without a key
  "@misc{key, title = {A title}",
  "@misc{key, title = {A title}} and more",
  "@misc{key, title = {A title}} @misc{other, title = {Another}}",
  "@misc{, title = {A title}}",
  " @misc{key, title = {A title}}",
  # braces and quotes that do not match, a comma that is missing, values that are joined
  "@misc{key, title = {A }title}}",
  '@misc{key, title = "A title}',
  '@misc{key, title = "A } title"}',
  "@misc{key, title = {A title} year = {2020}}",
  "@misc{key, title = jan # feb}",
  # not entries
  "@string{nov = {Nov.}}",
  "@comment{key, title = {A title}}",
])
def test_not_a_bibtex_entry(value):
  assert dm.bibtex_entry(value) is None
  messages = check(_with(dataset_reference=[value]))
  assert len(messages) == 1 and messages[0].startswith(f"uns['dataset_reference'] is '{value}', expected "), messages


@pytest.mark.parametrize("value", [
  # without a title
  "@misc{key, year = {2020}}",
  # a publication with a DOI is given by its DOI
  "@misc{key, title = {A title}, doi = {10.1038/s41587-023-01881-x}}",
  # Viash splits the values of an argument at semicolons, and gives them to a script on one line
  "@misc{key, title = {A title; and more}}",
  "@misc{key,\n  title = {A title}\n}",
])
def test_a_bibtex_entry_that_is_no_reference(value):
  assert dm.bibtex_entry(value) is not None
  messages = check(_with(dataset_reference=[value]))
  assert len(messages) == 1 and "its complete BibTeX entry with a title, on one line" in messages[0], messages
