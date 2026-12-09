"""Read and check the audit file of a dataset: what it records about itself, with the evidence for each claim.

`scripts/create_resources/audits/<dataset_id>.yaml` holds the metadata that a load workflow takes as arguments
(licence, identifiers of the source, how the data was measured, who made each item and how) and, for each claim, a
quoted sentence and the URL of the page it is on. `.claude/agents/dataset-auditor.md` is the brief for writing one;
`problems` checks one.

Imported as `helpers.audit` by the launch scripts, and as `audit` by scripts/create_test_resources/helpers.py, so it
imports nothing from the `helpers` package.
"""

import re
import sys
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]
AUDITS = Path(__file__).resolve().parents[1] / "audits"
# a reference without a DOI is the key of its entry here
LIBRARY = REPO_ROOT / "common/library.bib"
sys.path.insert(0, str(REPO_ROOT / "src/utils"))
import dataset_metadata  # noqa: E402
from dataset_metadata import FIELDS, METHODS, NO_LICENSE, NOT_APPLICABLE, NOT_REPORTED, SOURCES  # noqa: E402
from spatial_ground_truth import ITEMS  # noqa: E402

SECTIONS = ("id", "metadata", "evidence", "annotation_candidates", "sensitive_columns", "suggested_obs", "notes")
ARGUMENT_FILES = ("src/api/arguments_dataset_metadata.yaml", "src/api/arguments_dataset_sources.yaml")

# these describe the dataset in the words of OpenProblems, or name columns that the loader has to make: they stay in
# the launch script
LAUNCH_KEYS = ("dataset_id", "dataset_name", "dataset_summary", "dataset_description")
REQUIRED = (
  "dataset_url", "dataset_license", "dataset_data_access", "dataset_genome_reference", "dataset_gene_annotation",
  "dataset_cell_filtering", "counts_source", "counts_source_description",
)

# the keys that need evidence, and the values that say nothing was found or that there is nothing to find
NO_EVIDENCE = {
  "dataset_reference": (),
  "dataset_source_id": (),
  "dataset_license": (NO_LICENSE,),
  "dataset_data_access": (NOT_APPLICABLE,),
  "dataset_genome_reference": (NOT_REPORTED, NOT_APPLICABLE),
  "dataset_gene_annotation": (NOT_REPORTED, NOT_APPLICABLE),
  "dataset_cell_filtering": (NOT_REPORTED, NOT_APPLICABLE),
  "dataset_gene_panel": (),
  **{f"{name}_source": ("loader",) for name in ITEMS},
  **{f"{name}_method": ("unknown",) for name, item in ITEMS.items() if item.annotation},
}

# `keep_as` is the column of the cell table in which the loader keeps a candidate, which then is one of the
# `annotation_columns` of the dataset
CANDIDATE_KEYS = {
  "column": True, "what": True, "source": True, "method": True, "evidence": False, "keep_as": False,
  "source_description": False,
}
ANNOTATION_SUFFIXES = ("source", "method", "source_description")
SENSITIVE_KEYS = {"column": True, "what": True}
SUGGESTED_KEYS = {"value": True, "label": False, "evidence": True}
# the constant columns of the cell table that a launch entry gives: the organism, assay, tissue and disease
SUGGESTED_COLUMNS = (*dataset_metadata.CONSTANT_COLUMNS, *dataset_metadata.DISEASE_COLUMNS)
EVIDENCE_KEYS = ("quote", "url")


def path(dataset_id):
  """The audit file of a dataset; its id can contain slashes."""
  return AUDITS / f"{dataset_id}.yaml"


def metadata_keys():
  """The keys that `metadata` can have: the arguments of a load workflow about the dataset and the sources of its
  items, also those of a spatial dataset, without the ones that stay in the launch script."""
  names = {
    argument["name"].removeprefix("--")
    for file in ARGUMENT_FILES
    for argument in yaml.safe_load((REPO_ROOT / file).read_text())["arguments"]
  }
  names |= {argument["name"].removeprefix("--") for argument in dataset_metadata.source_arguments(ITEMS)}
  return {name for name in names if name not in LAUNCH_KEYS and not name.startswith("annotation_columns")}


# `@type{key,` starts an entry; `@string{...}`, `@preamble{...}` and `@comment{...}` are not entries
BIB_ENTRY = re.compile(r"^\s*@\s*([A-Za-z]+)\s*[{(]\s*([^,\s{}()]+)\s*,", re.MULTILINE)
NOT_ENTRIES = ("string", "preamble", "comment")


def bibtex_keys(file):
  """The keys of the entries of a BibTeX file."""
  return {key for kind, key in BIB_ENTRY.findall(file.read_text()) if kind.lower() not in NOT_ENTRIES}


def _reference_problems(metadata):
  """Problems with the references that are not DOIs: each must be the key of an entry in the library."""
  references = metadata.get("dataset_reference")
  keys = [
    value for value in (references if isinstance(references, list) else [])
    # a value of neither form is reported by `check_arguments`
    if isinstance(value, str) and not dataset_metadata.is_doi(value) and dataset_metadata.BIBTEX_KEY.fullmatch(value)
  ]
  if not keys:
    return []
  if not LIBRARY.exists():
    return [
      f"metadata['dataset_reference'] has the BibTeX keys {', '.join(keys)}, but {LIBRARY} is missing: the `common` "
      "submodule is not checked out (git submodule update --init)"
    ]
  known = bibtex_keys(LIBRARY)
  return [
    f"metadata['dataset_reference'] has '{key}', which is neither a DOI nor the key of an entry in common/library.bib"
    for key in keys if key not in known
  ]


def _text(value):
  return isinstance(value, str) and not dataset_metadata.is_blank(value)


def _evidence_problems(where, entries):
  """Problems with a list of evidence entries; the number of valid ones comes first."""
  if not isinstance(entries, list) or not entries:
    return 0, [f"{where} is {entries!r}, expected a list of entries with a quote and a url"]
  valid, messages = 0, []
  for index, entry in enumerate(entries):
    here = f"{where}[{index}]"
    if not isinstance(entry, dict):
      messages.append(f"{here} is {entry!r}, expected a quote and a url")
      continue
    problems = [
      f"{here} has '{key}', expected only {' and '.join(EVIDENCE_KEYS)}" for key in entry if key not in EVIDENCE_KEYS
    ]
    if not _text(entry.get("quote")):
      problems.append(f"{here}.quote is {entry.get('quote')!r}, expected the sentence quoted from the page")
    url = entry.get("url")
    if not isinstance(url, str) or FIELDS["dataset_url"].expected(url):
      problems.append(f"{here}.url is {url!r}, expected a http(s) URL")
    valid += not problems
    messages += problems
  return valid, messages


def _entries_problems(where, entries, keys):
  """Problems with a list of mappings that have the `keys` (whether each is required), given as text."""
  if not isinstance(entries, list):
    return [f"{where} is {entries!r}, expected a list"]
  messages = []
  for index, entry in enumerate(entries):
    messages += _mapping_problems(f"{where}[{index}]", entry, keys)
  return messages


def _mapping_problems(where, entry, keys):
  if not isinstance(entry, dict):
    return [f"{where} is {entry!r}, expected a mapping with {', '.join(keys)}"]
  messages = [f"{where} has '{key}', expected only {', '.join(keys)}" for key in entry if key not in keys]
  for key, required in keys.items():
    if key == "evidence":
      if key in entry or required:
        messages += _evidence_problems(f"{where}.evidence", entry.get(key))[1]
    elif key in entry or required:
      if not _text(entry.get(key)):
        messages.append(f"{where}.{key} is {entry.get(key)!r}, expected text")
  return messages


def kept_candidates(candidates):
  """The candidates that the dataset keeps, by their index: those with a `keep_as`, the first of each name."""
  kept, names = {}, set()
  for index, candidate in enumerate(candidates if isinstance(candidates, list) else []):
    if isinstance(candidate, dict) and _text(candidate.get("keep_as")) and candidate["keep_as"] not in names:
      names.add(candidate["keep_as"])
      kept[index] = candidate
  return kept


def annotation_arguments(candidates):
  """The `annotation_columns` arguments of the candidates that the dataset keeps, in their order; none when it keeps
  none."""
  kept = list(kept_candidates(candidates).values())
  if not kept:
    return {}
  return {
    "annotation_columns": [candidate["keep_as"] for candidate in kept],
    **{f"annotation_columns_{suffix}": [candidate.get(suffix) for candidate in kept] for suffix in ANNOTATION_SUFFIXES},
  }


def _candidate_problems(candidates):
  messages = _entries_problems("annotation_candidates", candidates, CANDIDATE_KEYS)
  names = set()
  for index, candidate in enumerate(candidates if isinstance(candidates, list) else []):
    if not isinstance(candidate, dict):
      continue
    where = f"annotation_candidates[{index}]"
    for key, values in [("source", SOURCES), ("method", METHODS)]:
      value = candidate.get(key)
      if _text(value) and value not in values:
        messages.append(f"{where}.{key} is '{value}', expected {' or '.join(values)}")
    name = candidate.get("keep_as")
    if not _text(name):
      continue
    if name in names:
      messages.append(f"{where}.keep_as is '{name}', which another candidate keeps already")
    names.add(name)
    if name in ITEMS:
      messages.append(
        f"{where}.keep_as is '{name}', which is an item of a dataset: its sources are {name}_* in metadata"
      )
    if "source_description" not in candidate:
      messages.append(f"{where}.source_description is missing, but the dataset keeps it (keep_as)")
    elif dataset_metadata.DESCRIPTION_SEPARATOR in str(candidate["source_description"]):
      messages.append(
        f"{where}.source_description contains '{dataset_metadata.DESCRIPTION_SEPARATOR}', which separates the "
        "descriptions of the annotation columns when a loader takes them as an argument"
      )
    valid = _evidence_problems("", candidate["evidence"])[0] if "evidence" in candidate else 0
    if candidate.get("source") != "loader" and not valid:
      messages.append(f"{where} is kept (keep_as), but has no evidence with a quote and a http(s) url")
  return messages

def _suggested_problems(suggested):
  if not isinstance(suggested, dict):
    return [f"suggested_obs is {suggested!r}, expected a mapping of columns of the cell table"]
  messages = []
  for column, entry in suggested.items():
    if column not in SUGGESTED_COLUMNS:
      messages.append(f"suggested_obs has '{column}', expected one of {', '.join(SUGGESTED_COLUMNS)}")
    messages += _mapping_problems(f"suggested_obs.{column}", entry, SUGGESTED_KEYS)
  return messages


def _metadata_problems(metadata, candidates):
  """Problems with the keys and the values of `metadata`, and of the provenance of the candidates that the dataset
  keeps; the form of the candidates is checked elsewhere, so only what that does not report."""
  allowed, messages = metadata_keys(), []
  for key in metadata:
    if key in LAUNCH_KEYS or str(key).startswith("annotation_columns"):
      where = (
        "the keep_as of the annotation_candidates that the dataset keeps" if str(key).startswith("annotation_columns")
        else "the launch script"
      )
      messages.append(f"metadata has '{key}', which belongs in {where}")
    elif key not in allowed:
      messages.append(f"metadata has '{key}', which is not an argument of a load workflow")
    elif metadata[key] is None or metadata[key] == []:
      messages.append(f"metadata['{key}'] is empty; leave out a key without a value")
  messages += [f"metadata has no '{key}'" for key in REQUIRED if key not in metadata]

  par = {key: value for key, value in metadata.items() if key in allowed}
  placeholders = {key: "placeholder" for key in LAUNCH_KEYS}
  # a kept candidate that is an item would overwrite the sources of the item; it is reported with the candidates
  kept = {
    index: candidate for index, candidate in kept_candidates(candidates).items() if candidate["keep_as"] not in ITEMS
  }
  annotations = annotation_arguments(list(kept.values()))
  # the location of each value of a candidate, longest suffix first, so that `_source` does not match
  # `_source_description`
  locations = [
    (f"par['{candidate['keep_as']}_{suffix}']", f"annotation_candidates[{index}].{suffix}")
    for index, candidate in kept.items()
    for suffix in sorted(ANNOTATION_SUFFIXES, key=len, reverse=True)
  ]
  # those are reported above or by the check of the form of the candidates, once
  missing = tuple(f"par['{key}'] is missing" for key in REQUIRED)
  reported = _candidate_problems(candidates) if kept else []
  for message in dataset_metadata.check_arguments({**placeholders, **par, **annotations}, ITEMS):
    if message.startswith(missing) or message.startswith("par['annotation_columns"):
      continue
    location = next((location for par_key, location in locations if message.startswith(par_key)), None)
    if location is None:
      messages.append(message.replace("par[", "metadata[", 1))
    elif not any(problem.startswith(location) for problem in reported):
      par_key = next(par_key for par_key, each in locations if each == location)
      messages.append(location + message.removeprefix(par_key))
  return messages


def _claim_problems(metadata, evidence):
  """Problems with the evidence: each claim has a valid entry, and every entry is about a claim."""
  messages, valid = [], {}
  for key, entries in evidence.items():
    if key not in metadata:
      messages.append(f"evidence has '{key}', which is not a key of metadata")
    valid[key], problems = _evidence_problems(f"evidence.{key}", entries)
    messages += problems
  for key, exempt in NO_EVIDENCE.items():
    value = metadata.get(key)
    if value is None or value == [] or (isinstance(value, str) and value in exempt):
      continue
    if not valid.get(key):
      shown = f", or {' or '.join(exempt)} when no source says so" if exempt else ""
      messages.append(f"metadata['{key}'] has no evidence with a quote and a http(s) url{shown}")
  return messages


def problems(audit, dataset_id):
  """Every problem of the parsed audit file of `dataset_id`, one message each."""
  if not isinstance(audit, dict):
    return [f"the audit is {type(audit).__name__}, expected a mapping with {', '.join(SECTIONS)}"]
  messages = [
    f"the audit has section '{key}', expected only {', '.join(SECTIONS)}" for key in audit if key not in SECTIONS
  ]
  if audit.get("id") != dataset_id:
    messages.append(f"id is {audit.get('id')!r}, expected '{dataset_id}'")

  metadata, evidence = audit.get("metadata"), audit.get("evidence", {})
  if not isinstance(metadata, dict):
    messages.append(f"metadata is {metadata!r}, expected a mapping of arguments")
    metadata = {}
  if not isinstance(evidence, dict):
    messages.append(f"evidence is {evidence!r}, expected a mapping from keys of metadata to lists of entries")
    evidence = {}
  messages += _metadata_problems(metadata, audit.get("annotation_candidates"))
  messages += _reference_problems(metadata)
  messages += _claim_problems(metadata, evidence)

  if "annotation_candidates" in audit:
    messages += _candidate_problems(audit["annotation_candidates"])
  if "sensitive_columns" in audit:
    messages += _entries_problems("sensitive_columns", audit["sensitive_columns"], SENSITIVE_KEYS)
  if "suggested_obs" in audit:
    messages += _suggested_problems(audit["suggested_obs"])
  if "notes" in audit and not isinstance(audit["notes"], str):
    messages.append(f"notes is {audit['notes']!r}, expected text")
  return messages


def read(dataset_id):
  """The arguments that the load workflow of `dataset_id` takes from its audit file: the `metadata`, and the
  `annotation_columns` arguments of the candidates that the dataset keeps. Raises a ValueError when the file is
  missing or has problems."""
  file = path(dataset_id)
  shown = file.relative_to(REPO_ROOT) if file.is_relative_to(REPO_ROOT) else file
  if not file.exists():
    raise ValueError(f"Dataset '{dataset_id}' has no audit file {shown}")
  try:
    audit = yaml.safe_load(file.read_text())
  except yaml.YAMLError as error:
    raise ValueError(f"The audit file {shown} is not valid YAML: {error}") from error
  messages = problems(audit, dataset_id)
  if messages:
    listed = "\n".join(f"  - {message}" for message in messages)
    raise ValueError(f"The audit file {shown} has {len(messages)} problems:\n{listed}")
  return {**audit["metadata"], **annotation_arguments(audit.get("annotation_candidates"))}
