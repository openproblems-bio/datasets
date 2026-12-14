"""Tests for helpers/audit.py, and of the audit file of every dataset that a launch script loads.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import copy
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
from helpers import audit  # noqa: E402
import process_datasets  # noqa: E402

ID = "cellxgene_census/dkd"
URL = "https://example.org/record"


def evidence(quote="The data is shared under CC BY 4.0.", url=URL):
  return [{"quote": quote, "url": url}]


def valid():
  return {
    "id": ID,
    "metadata": {
      "dataset_url": URL,
      "dataset_reference": ["10.1234/abcd"],
      "dataset_source_id": ["geo:GSE000000"],
      "dataset_license": "CC-BY-4.0",
      "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
      "dataset_data_access": "open",
      "dataset_genome_reference": "GRCh38",
      "dataset_gene_annotation": "not_reported",
      "dataset_cell_filtering": "author_filtered",
      "counts_source": "author",
      "counts_source_description": "The authors aligned the reads with Cell Ranger 3.1.0.",
      "batch_source": "loader",
      "batch_source_description": "Each donor is a batch.",
      "cell_type_source": "author",
      "cell_type_method": "both",
      "cell_type_source_description": "The authors clustered the cells and annotated the clusters by marker genes.",
    },
    "evidence": {
      key: evidence() for key in [
        "dataset_reference", "dataset_source_id", "dataset_license", "dataset_data_access",
        "dataset_genome_reference", "dataset_cell_filtering", "counts_source", "cell_type_source", "cell_type_method",
      ]
    },
    "annotation_candidates": [
      {"column": "author_cell_type_fine", "what": "Finer cell types", "source": "author", "method": "both",
       "evidence": evidence()},
    ],
    "sensitive_columns": [{"column": "DonorAge", "what": "Exact age of the donor in years"}],
    "suggested_obs": {
      "assay_ontology_term_id": {"value": "EFO:0009294", "label": "CITE-seq", "evidence": evidence()},
    },
    "notes": "Nothing to add.\n",
  }


def changed(change):
  result = copy.deepcopy(valid())
  change(result)
  return audit.problems(result, ID)


def test_valid():
  assert audit.problems(valid(), ID) == []


def test_minimal():
  result = valid()
  result["metadata"] = {
    "dataset_url": URL, "dataset_license": "NOASSERTION", "dataset_data_access": "not_applicable",
    "dataset_genome_reference": "not_reported", "dataset_gene_annotation": "not_applicable",
    "dataset_cell_filtering": "not_reported", "counts_source": "loader",
    "counts_source_description": "The loader counts the reads.",
  }
  result["evidence"] = {}
  for section in ["annotation_candidates", "sensitive_columns", "suggested_obs", "notes"]:
    del result[section]
  assert audit.problems(result, ID) == []
  del result["evidence"]
  assert audit.problems(result, ID) == []


def test_spatial_items():
  def spatial(result):
    result["metadata"] |= {
      "cell_segmentation_source": "vendor", "cell_segmentation_method": "algorithmic",
      "cell_segmentation_source_description": "Xenium Onboard Analysis segmented the cells.",
      "dataset_gene_panel": "Xenium Human Multi-Tissue and Cancer Panel",
    }
    result["evidence"] |= {key: evidence() for key in ["cell_segmentation_source", "cell_segmentation_method"]}
    result["evidence"]["dataset_gene_panel"] = evidence()
  assert changed(spatial) == []


def test_not_a_mapping():
  assert audit.problems(["id"], ID) == ["the audit is list, expected a mapping with " + ", ".join(audit.SECTIONS)]


def test_id():
  assert changed(lambda result: result.update(id="cellxgene_census/hlca")) == [
    f"id is 'cellxgene_census/hlca', expected '{ID}'"
  ]
  assert changed(lambda result: result.pop("id")) == [f"id is None, expected '{ID}'"]


def test_unknown_section():
  assert changed(lambda result: result.update(sources="?")) == [
    f"the audit has section 'sources', expected only {', '.join(audit.SECTIONS)}"
  ]


def test_metadata_not_a_mapping():
  problems = changed(lambda result: result.update(metadata=["dataset_url"]))
  assert problems[0] == "metadata is ['dataset_url'], expected a mapping of arguments"
  assert "metadata has no 'dataset_url'" in problems
  # the evidence is about keys that the metadata does not have
  assert "evidence has 'dataset_license', which is not a key of metadata" in problems


@pytest.mark.parametrize("key,belongs", [
  ("dataset_name", "the launch script"),
  ("dataset_summary", "the launch script"),
  ("dataset_description", "the launch script"),
  ("dataset_id", "the launch script"),
  ("annotation_columns", "the keep_as of the annotation_candidates that the dataset keeps"),
  ("annotation_columns_source", "the keep_as of the annotation_candidates that the dataset keeps"),
])
def test_launch_script_keys(key, belongs):
  assert f"metadata has '{key}', which belongs in {belongs}" in changed(
    lambda result: result["metadata"].update({key: "x"})
  )


@pytest.mark.parametrize("key", ["dataset_organism", "census_version", "image_method", "counts_method"])
def test_not_an_argument(key):
  assert changed(lambda result: result["metadata"].update({key: "x"})) == [
    f"metadata has '{key}', which is not an argument of a load workflow"
  ]


def test_metadata_keys():
  keys = audit.metadata_keys()
  assert {"dataset_url", "dataset_license", "counts_source", "cell_type_method", "spatial_domain_method"} <= keys
  assert {"image_source", "transcript_assignment_method", "positions_source_description"} <= keys
  assert not keys & {"dataset_name", "dataset_id", "annotation_columns", "image_method", "dataset_schema_version"}


@pytest.mark.parametrize("key", audit.REQUIRED)
def test_required(key):
  def drop(result):
    del result["metadata"][key]
    result["evidence"].pop(key, None)
  assert changed(drop) == [f"metadata has no '{key}'"]


def test_empty_value():
  def empty(result):
    result["metadata"]["dataset_url"] = None
    result["metadata"]["dataset_source_version"] = None
  assert changed(empty) == [
    "metadata['dataset_url'] is empty; leave out a key without a value",
    "metadata['dataset_source_version'] is empty; leave out a key without a value",
  ]


@pytest.mark.parametrize("key,value,message", [
  ("dataset_license", "CC BY 4.0", "metadata['dataset_license'] is 'CC BY 4.0', expected an SPDX identifier"),
  ("dataset_data_access", "public", "metadata['dataset_data_access'] is 'public', expected open or controlled"),
  ("dataset_cell_filtering", "filtered", "metadata['dataset_cell_filtering'] is 'filtered', expected unfiltered"),
  ("dataset_url", "www.example.org", "metadata['dataset_url'] is 'www.example.org', expected a http(s) URL"),
  ("dataset_reference", ["https://doi.org/10.1234/abcd"], "metadata['dataset_reference'] is 'https://doi.org/"),
  ("dataset_reference", "10.1234/abcd", "metadata['dataset_reference'] is '10.1234/abcd', expected a list"),
  ("dataset_source_id", ["GSE000000"], "metadata['dataset_source_id'] is 'GSE000000', expected <prefix>:<accession>"),
  ("dataset_source_version", "2025-11-08T00:00", None),
  ("counts_source", "authors", "metadata['counts_source'] is 'authors', expected author or vendor"),
  ("cell_type_method", "curated", "metadata['cell_type_method'] is 'curated', expected manual or"),
  ("counts_source_description", " ", "metadata['counts_source_description'] is ' ', expected one or two sentences"),
])
def test_values(key, value, message):
  problems = changed(lambda result: result["metadata"].update({key: value}))
  if message is None:
    assert problems == []
  else:
    assert len(problems) == 1 and problems[0].startswith(message), problems


def test_date_is_not_text():
  # YAML reads an unquoted date as a date, which the workflow would not get as the text of the release
  problems = changed(lambda result: result["metadata"].update(
    yaml.safe_load("dataset_source_version: 2025-11-08")
  ))
  assert problems == ["metadata['dataset_source_version'] is datetime.date(2025, 11, 8), expected text"]


def test_license_url_needed():
  assert changed(lambda result: result["metadata"].pop("dataset_license_url")) == [
    "metadata['dataset_license_url'] is missing, but the licence is 'CC-BY-4.0'"
  ]


def test_item_keys_together():
  assert changed(lambda result: result["metadata"].pop("cell_type_source_description")) == [
    "metadata['cell_type_source_description'] is missing for the cell type annotations"
  ]


def test_loader_only_derives():
  def loader(result):
    result["metadata"]["cell_type_source"] = "loader"
  assert changed(loader) == [
    "metadata['cell_type_method'] is 'both', but a loader only derives values (source 'loader'), expected algorithmic"
  ]


@pytest.mark.parametrize("key", [
  "dataset_reference", "dataset_source_id", "dataset_license", "dataset_data_access", "dataset_genome_reference",
  "dataset_cell_filtering", "counts_source", "cell_type_source", "cell_type_method",
])
def test_evidence_needed(key):
  problems = changed(lambda result: result["evidence"].pop(key))
  assert len(problems) == 1 and problems[0].startswith(f"metadata['{key}'] has no evidence"), problems


def test_gene_panel_needs_evidence():
  problems = changed(lambda result: result["metadata"].update(dataset_gene_panel="A panel"))
  assert problems == ["metadata['dataset_gene_panel'] has no evidence with a quote and a http(s) url"]


@pytest.mark.parametrize("key,value", [
  ("dataset_license", "NOASSERTION"),
  ("dataset_data_access", "not_applicable"),
  ("dataset_genome_reference", "not_reported"),
  ("dataset_genome_reference", "not_applicable"),
  ("dataset_gene_annotation", "not_applicable"),
  ("dataset_cell_filtering", "not_reported"),
  ("counts_source", "loader"),
  ("cell_type_method", "unknown"),
])
def test_evidence_exemptions(key, value):
  def exempt(result):
    result["metadata"][key] = value
    result["evidence"].pop(key, None)
  assert changed(exempt) == []


def test_custom_licence_needs_evidence():
  def custom(result):
    result["metadata"]["dataset_license"] = "LicenseRef-custom"
    del result["evidence"]["dataset_license"]
  assert changed(custom) == [
    "metadata['dataset_license'] has no evidence with a quote and a http(s) url, or NOASSERTION when no source says so"
  ]


@pytest.mark.parametrize("entries,message", [
  ([], "evidence.counts_source is [], expected a list of entries"),
  ({"quote": "q", "url": URL}, "evidence.counts_source is {"),
  (["a quote"], "evidence.counts_source[0] is 'a quote', expected a quote and a url"),
  ([{"quote": " \u200b", "url": URL}], f"evidence.counts_source[0].quote is {' \u200b'!r}, expected the sentence"),
  ([{"url": URL}], "evidence.counts_source[0].quote is None"),
  ([{"quote": "q", "url": "doi.org/10.1/x"}], "evidence.counts_source[0].url is 'doi.org/10.1/x', expected a http"),
  ([{"quote": "q", "url": URL, "page": 3}], "evidence.counts_source[0] has 'page', expected only quote and url"),
])
def test_evidence_entries(entries, message):
  problems = changed(lambda result: result["evidence"].update(counts_source=entries))
  assert problems[0].startswith(message), problems
  # without a valid entry, the claim has no evidence
  assert problems[-1].startswith("metadata['counts_source'] has no evidence")


def test_one_valid_entry_is_enough_for_the_claim():
  problems = changed(lambda result: result["evidence"]["counts_source"].append({"quote": "q"}))
  assert problems == ["evidence.counts_source[1].url is None, expected a http(s) URL"]


def test_evidence_only_for_metadata():
  assert changed(lambda result: result["evidence"].update(dataset_gene_panel=evidence())) == [
    "evidence has 'dataset_gene_panel', which is not a key of metadata"
  ]


def test_evidence_for_keys_without_a_rule():
  assert changed(lambda result: result["evidence"].update(dataset_url=evidence())) == []


def test_evidence_not_a_mapping():
  problems = changed(lambda result: result.update(evidence=[]))
  assert problems[0] == "evidence is [], expected a mapping from keys of metadata to lists of entries"


@pytest.mark.parametrize("change,message", [
  (lambda candidates: candidates.append("author_cell_type"), "annotation_candidates[1] is 'author_cell_type'"),
  (lambda candidates: candidates[0].pop("what"), "annotation_candidates[0].what is None, expected text"),
  (lambda candidates: candidates[0].update(source="authors"), "annotation_candidates[0].source is 'authors'"),
  (lambda candidates: candidates[0].update(method="curated"), "annotation_candidates[0].method is 'curated'"),
  (lambda candidates: candidates[0].update(level=2), "annotation_candidates[0] has 'level', expected only"),
  (lambda candidates: candidates[0].update(evidence=[{"quote": "q"}]), "annotation_candidates[0].evidence[0].url"),
])
def test_annotation_candidates(change, message):
  problems = changed(lambda result: change(result["annotation_candidates"]))
  assert len(problems) == 1 and problems[0].startswith(message), problems


def test_annotation_candidate_without_evidence():
  assert changed(lambda result: result["annotation_candidates"][0].pop("evidence")) == []


def keep(result, index=0, keep_as="cell_type_fine", **values):
  candidate = result["annotation_candidates"][index]
  candidate |= {"keep_as": keep_as, "source_description": "The authors refined the cell types by hand.", **values}


def second_candidate(result, **values):
  result["annotation_candidates"].append({
    "column": "leiden", "what": "Clusters", "source": "loader", "method": "algorithmic",
    "keep_as": "leiden", "source_description": "The loader clustered the cells with Leiden.", **values,
  })


def test_kept_candidate():
  assert changed(keep) == []
  assert changed(lambda result: keep(result) or second_candidate(result)) == []


def test_kept_candidate_by_loader_needs_no_evidence():
  assert changed(second_candidate) == []


def test_kept_candidate_needs_evidence():
  def no_evidence(result):
    keep(result)
    del result["annotation_candidates"][0]["evidence"]
  assert changed(no_evidence) == [
    "annotation_candidates[0] is kept (keep_as), but has no evidence with a quote and a http(s) url"
  ]
  def bad_evidence(result):
    keep(result, evidence=[{"quote": "q"}])
  assert changed(bad_evidence) == [
    "annotation_candidates[0].evidence[0].url is None, expected a http(s) URL",
    "annotation_candidates[0] is kept (keep_as), but has no evidence with a quote and a http(s) url",
  ]


def test_kept_candidate_needs_source_description():
  def no_description(result):
    keep(result)
    del result["annotation_candidates"][0]["source_description"]
  assert changed(no_description) == [
    "annotation_candidates[0].source_description is missing, but the dataset keeps it (keep_as)"
  ]


def test_kept_description_cannot_contain_the_separator():
  # a loader takes the descriptions as one list argument, which viash splits on `;;`; one `;` is fine
  assert changed(lambda result: keep(result, source_description="Clustered; then named by hand.")) == []
  assert changed(lambda result: keep(result, source_description="Clustered;; then named by hand.")) == [
    "annotation_candidates[0].source_description contains ';;', which separates the descriptions of the annotation "
    "columns when a loader takes them as an argument"
  ]


def test_source_description_without_keep_as():
  def described(result):
    result["annotation_candidates"][0]["source_description"] = "The authors refined the cell types by hand."
  assert changed(described) == []
  assert changed(lambda result: result["annotation_candidates"][0].update(source_description=" ")) == [
    "annotation_candidates[0].source_description is ' ', expected text"
  ]


@pytest.mark.parametrize("keep_as", ["", 3, None])
def test_keep_as_is_text(keep_as):
  assert changed(lambda result: keep(result, keep_as=keep_as)) == [
    f"annotation_candidates[0].keep_as is {keep_as!r}, expected text"
  ]


def test_keep_as_unique():
  assert changed(lambda result: keep(result, keep_as="leiden") or second_candidate(result)) == [
    "annotation_candidates[1].keep_as is 'leiden', which another candidate keeps already"
  ]


@pytest.mark.parametrize("item", ["cell_type", "batch", "spatial_domain"])
def test_keep_as_an_item(item):
  assert changed(lambda result: keep(result, keep_as=item)) == [
    f"annotation_candidates[0].keep_as is '{item}', which is an item of a dataset: its sources are {item}_* in metadata"
  ]


def test_kept_candidate_checked_as_argument():
  # a loader only derives values, so what it keeps is algorithmic: `check_arguments` says so, at the candidate
  assert changed(lambda result: second_candidate(result, method="manual")) == [
    "annotation_candidates[1].method is 'manual', but a loader only derives values (source 'loader'), expected "
    "algorithmic"
  ]


def test_kept_candidate_reported_once():
  assert changed(lambda result: keep(result, source="authors")) == [
    "annotation_candidates[0].source is 'authors', expected author or vendor or third_party or loader"
  ]


def test_read_kept_candidates(tmp_path, monkeypatch):
  result = valid()
  keep(result)
  second_candidate(result)
  result["annotation_candidates"].insert(1, {"column": "other", "what": "x", "source": "author", "method": "manual"})
  write(tmp_path, monkeypatch, yaml.safe_dump(result))
  assert audit.read(ID) == {
    **valid()["metadata"],
    "annotation_columns": ["cell_type_fine", "leiden"],
    "annotation_columns_source": ["author", "loader"],
    "annotation_columns_method": ["both", "algorithmic"],
    "annotation_columns_source_description": [
      "The authors refined the cell types by hand.", "The loader clustered the cells with Leiden.",
    ],
  }


def test_annotation_candidates_not_a_list():
  assert changed(lambda result: result.update(annotation_candidates={"column": "x"})) == [
    "annotation_candidates is {'column': 'x'}, expected a list"
  ]


@pytest.mark.parametrize("change,message", [
  (lambda columns: columns[0].pop("what"), "sensitive_columns[0].what is None, expected text"),
  (lambda columns: columns[0].update(action="drop"), "sensitive_columns[0] has 'action', expected only column, what"),
  (lambda columns: columns.append("DonorAge"), "sensitive_columns[1] is 'DonorAge', expected a mapping"),
])
def test_sensitive_columns(change, message):
  problems = changed(lambda result: change(result["sensitive_columns"]))
  assert len(problems) == 1 and problems[0].startswith(message), problems


@pytest.mark.parametrize("change,message", [
  (lambda obs: obs.update(cell_type_ontology_term_id=obs.pop("assay_ontology_term_id")),
   "suggested_obs has 'cell_type_ontology_term_id', expected one of organism"),
  (lambda obs: obs["assay_ontology_term_id"].pop("evidence"),
   "suggested_obs.assay_ontology_term_id.evidence is None"),
  (lambda obs: obs["assay_ontology_term_id"].update(value=""), "suggested_obs.assay_ontology_term_id.value is ''"),
  (lambda obs: obs.update(assay="CITE-seq"), "suggested_obs.assay is 'CITE-seq', expected a mapping"),
])
def test_suggested_obs(change, message):
  problems = changed(lambda result: change(result["suggested_obs"]))
  assert len(problems) == 1 and problems[0].startswith(message), problems


def test_suggested_obs_disease():
  def disease(obs):
    obs["disease"] = {"value": "normal", "evidence": evidence()}
    obs["disease_ontology_term_id"] = {"value": "PATO:0000461", "label": "normal", "evidence": evidence()}

  assert changed(lambda result: disease(result["suggested_obs"])) == []
  stage = {"value": "adult", "evidence": evidence()}
  assert changed(lambda result: result["suggested_obs"].update(development_stage=stage)) == [
    "suggested_obs has 'development_stage', expected one of organism, organism_ontology_term_id, assay, "
    "assay_ontology_term_id, tissue, tissue_ontology_term_id, disease, disease_ontology_term_id"
  ]


def test_suggested_obs_label_optional():
  assert changed(lambda result: result["suggested_obs"]["assay_ontology_term_id"].pop("label")) == []
  assert changed(lambda result: result.update(suggested_obs=[])) == [
    "suggested_obs is [], expected a mapping of columns of the cell table"
  ]


def test_notes():
  assert changed(lambda result: result.update(notes=["a"])) == ["notes is ['a'], expected text"]


LIBRARY = """@string{apr = {Apr.}}
@article{smith2020data,
  title = {Data},
}
@InProceedings{ doe2021,
  title = {More},
}
@comment{notakey,}
"""


@pytest.fixture
def library(tmp_path, monkeypatch):
  file = tmp_path / "library.bib"
  file.write_text(LIBRARY)
  monkeypatch.setattr(audit, "LIBRARY", file)
  return file


def test_bibtex_keys(library):
  assert audit.bibtex_keys(library) == {"smith2020data", "doe2021"}


def test_real_library_has_luecken2021neurips():
  assert "luecken2021neurips" in audit.bibtex_keys(audit.LIBRARY)


def test_reference_bibtex_key(library):
  def keys(result):
    result["metadata"]["dataset_reference"] = ["10.1234/abcd", "smith2020data", "doe2021"]
  assert changed(keys) == []


@pytest.mark.parametrize("key", ["apr", "notakey", "jones2019"])
def test_reference_unknown_key(library, key):
  assert changed(lambda result: result["metadata"].update(dataset_reference=["10.1234/abcd", key])) == [
    f"metadata['dataset_reference'] has '{key}', which is neither a DOI nor the key of an entry in common/library.bib"
  ]


def test_reference_without_library(tmp_path, monkeypatch):
  monkeypatch.setattr(audit, "LIBRARY", tmp_path / "library.bib")
  problems = changed(lambda result: result["metadata"].update(dataset_reference=["smith2020data"]))
  assert len(problems) == 1 and "the `common` submodule is not checked out" in problems[0], problems
  # DOIs alone do not need the library
  assert audit.problems(valid(), ID) == []


def test_path():
  assert audit.path(ID) == Path(__file__).parent.parent / "audits/cellxgene_census/dkd.yaml"


def write(tmp_path, monkeypatch, content):
  monkeypatch.setattr(audit, "AUDITS", tmp_path)
  file = tmp_path / f"{ID}.yaml"
  file.parent.mkdir(parents=True, exist_ok=True)
  file.write_text(content)
  return file


def test_read(tmp_path, monkeypatch):
  write(tmp_path, monkeypatch, yaml.safe_dump(valid()))
  assert audit.read(ID) == valid()["metadata"]


def test_read_missing(tmp_path, monkeypatch):
  monkeypatch.setattr(audit, "AUDITS", tmp_path)
  with pytest.raises(ValueError, match=f"'{ID}' has no audit file"):
    audit.read(ID)


def test_read_lists_every_problem(tmp_path, monkeypatch):
  result = valid()
  result["id"] = "other"
  del result["evidence"]["dataset_license"]
  write(tmp_path, monkeypatch, yaml.safe_dump(result))
  with pytest.raises(ValueError, match="has 2 problems") as error:
    audit.read(ID)
  assert "id is 'other'" in str(error.value) and "metadata['dataset_license'] has no evidence" in str(error.value)


def test_read_invalid_yaml(tmp_path, monkeypatch):
  write(tmp_path, monkeypatch, "id: [")
  with pytest.raises(ValueError, match="not valid YAML"):
    audit.read(ID)


# every load script in scripts/create_resources
LAUNCH_SCRIPTS = process_datasets.LOAD_SCRIPTS


@pytest.mark.parametrize("dataset_id", [dataset["id"] for module in LAUNCH_SCRIPTS for dataset in module.DATASETS])
def test_every_dataset_has_a_valid_audit(dataset_id):
  audit.read(dataset_id)
