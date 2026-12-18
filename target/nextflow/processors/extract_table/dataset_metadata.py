"""The metadata that every dataset records about itself, and the checks that it does.

The metadata is stored in the dataset store: the `uns` of an AnnData or MuData object, or the `attrs` of a
SpatialData store. It describes the cell table: the `obs` of an AnnData object, the global `obs` of a MuData
object, or the `obs` of the table of a SpatialData store. It consists of

- fields such as the licence, the identifiers of the source and how the data was measured (`FIELDS`),
- the organism, assay and tissue of the dataset: the one value of that column of the cell table, or `mixed`,
- where each item of the dataset comes from (`ITEMS`): who made it (`SOURCES`) and, for an annotation, how
  (`METHODS`).

`check` works on an inventory, a plain dict (see `inventory`), so it can also run on the metadata of a store
without loading its data. This module only uses the standard library.
"""

import re
from typing import Callable, NamedTuple

# 2.1.0: a reference without a DOI is its BibTeX entry; in 2.0.0 it was the key of its entry in a bibliography
SCHEMA_VERSION = "2.1.0"
# the versions a dataset can follow: one of 2.0.0 whose references are all DOIs is the same in 2.1.0, and one with a
# key is refused for that key
SCHEMA_VERSIONS = ("2.0.0", SCHEMA_VERSION)

# the value of a dataset-level field whose observations differ
MIXED = "mixed"
NOT_REPORTED = "not_reported"
NOT_APPLICABLE = "not_applicable"
NO_LICENSE = "NOASSERTION"
HUMAN = "NCBITaxon:9606"

# the table of a SpatialData store that holds the observations
TABLE = "table"

# the columns of the cell table that the dataset store summarises, as `dataset_<column>`
CONSTANTS = ("organism", "assay", "tissue")
CONSTANT_COLUMNS = tuple(column for name in CONSTANTS for column in (name, f"{name}_ontology_term_id"))
# the ones that every cell table has, so that every dataset store says what the organism is
REQUIRED_COLUMNS = ("organism", "organism_ontology_term_id")
# the disease of the observations and its ontology term id: a loader that takes them as arguments writes them as
# constant columns of the cell table, given together or not at all; the dataset store does not summarise them
DISEASE_COLUMNS = ("disease", "disease_ontology_term_id")
# the columns of the cell table whose values the inventory lists
VALUE_COLUMNS =(*CONSTANT_COLUMNS, "batch", "cell_type", "cell_type_ontology_term_id")

# who made an item
SOURCES = {
  "author": "the people who generated or published the dataset",
  "vendor": "the vendor of the platform: its instrument, its analysis pipeline or its curators",
  "third_party": "someone else, such as a later study or a portal that reprocessed or reannotated the data",
  "loader": "the OpenProblems loader, which only derives values from other items of the dataset",
}
# how an annotation was made: the terms of the Cell Annotation Schema, and `unknown`
METHODS = {
  "manual": "assigned or drawn by people",
  "algorithmic": "the output of an algorithm, which nobody verified",
  "both": "proposed by an algorithm and then curated or verified by people",
  "unknown": "not documented",
}
# an annotation is ground truth when people made or verified it
GROUND_TRUTH_METHODS = ("manual", "both")

# SPDX identifiers (https://spdx.org/licenses/) of the licences that data is published under; add more as needed
LICENSES = (
  "CC0-1.0", "CC-PDDC", "CC-PDM-1.0", "PDDL-1.0",
  "CC-BY-4.0", "CC-BY-3.0", "CC-BY-SA-4.0", "CC-BY-SA-3.0", "CC-BY-ND-4.0",
  "CC-BY-NC-4.0", "CC-BY-NC-3.0", "CC-BY-NC-SA-4.0", "CC-BY-NC-SA-3.0", "CC-BY-NC-ND-4.0",
  "ODC-By-1.0", "ODbL-1.0", "CDLA-Permissive-1.0", "CDLA-Permissive-2.0", "CDLA-Sharing-1.0", "O-UDA-1.0", "C-UDA-1.0",
  "MIT", "Apache-2.0", "BSD-2-Clause", "BSD-3-Clause", "GPL-3.0-only", "GPL-3.0-or-later",
)
LICENSE_REF = re.compile(r"LicenseRef-[A-Za-z0-9.-]+")

# Bioregistry prefixes (https://bioregistry.io) of the repositories that datasets are deposited in; add more as needed
SOURCE_ID_PREFIXES = (
  "geo", "arrayexpress", "biostudies", "bioproject", "biosample", "insdc.sra", "ena.embl", "ega.study", "ega.dataset",
  "dbgap", "cellxgene.collection", "zenodo.record", "synapse", "pride", "nemo", "dandi", "doi",
)

# not a label, in any case; loaders map the other markers of their source to missing
NOT_LABELS = ("", "na", "nan", "unknown")


def is_label(value):
  """Whether `value` is a label: not null, blank, 'NA', 'nan' or 'unknown', in any case and with any spaces around."""
  return value is not None and str(value).strip().lower() not in NOT_LABELS


def count_annotations(values):
  """Number of distinct labels in `values`; pass the unique values of a large column."""
  return len({value for value in values if is_label(value)})


def is_blank(text):
  """Whether `text` has no visible characters; a zero-width space, for example, is not printable."""
  return not any(character.isprintable() and not character.isspace() for character in text)


def _matches(pattern, expected):
  compiled = re.compile(pattern)
  return lambda value: None if compiled.fullmatch(value) else expected


_url = _matches(r"https?://\S+", "a http(s) URL")

DOI = re.compile(r"10\.\d{4,9}/\S+")

# `@type{key,` starts a BibTeX entry; `@string{...}`, `@preamble{...}` and `@comment{...}` are not entries
_BIBTEX_START = re.compile(r"@([A-Za-z]+)\s*\{\s*([^,\s{}]+)\s*,")
_BIBTEX_NOT_ENTRIES = ("string", "preamble", "comment")
_BIBTEX_FIELD = re.compile(r"\s*([A-Za-z][\w-]*)\s*=\s*")
# a value without delimiters: a number, or a month such as `nov`
_BIBTEX_BARE = re.compile(r"[A-Za-z0-9]+")
_BIBTEX_COMMA = re.compile(r"\s*,")
_BIBTEX_END = re.compile(r"\s*\}")


class BibtexEntry(NamedTuple):
  """A BibTeX entry. The value of a field has no delimiters or braces, and single spaces."""

  type: str
  key: str
  fields: dict[str, str]


def is_doi(value):
  """Whether a reference is a DOI; if not, it is the BibTeX entry of the publication."""
  return DOI.fullmatch(value) is not None


def _bibtex_value_end(text, start):
  """Where the value of a field that starts at `start` ends, or None when it does not. BibTeX counts every brace, also
  one after a backslash, and a quote only ends a value outside braces."""
  first = text[start:start + 1]
  if first not in ("{", '"'):
    bare = _BIBTEX_BARE.match(text, start)
    return bare.end() if bare else None
  last, depth = "}" if first == "{" else '"', 0
  for index in range(start, len(text)):
    depth += (text[index] == "{") - (text[index] == "}")
    if depth < 0:
      return None
    if depth == 0 and index > start and text[index] == last:
      return index + 1
  return None


def bibtex_entry(value):
  """The one complete BibTeX entry that `value` is, such as `@misc{key, title = {A title}, year = 2020}`, or None when
  it is anything else."""
  start = _BIBTEX_START.match(value)
  if start is None or start[1].lower() in _BIBTEX_NOT_ENTRIES:
    return None
  fields, index = {}, start.end()
  while (name := _BIBTEX_FIELD.match(value, index)) is not None:
    end = _bibtex_value_end(value, name.end())
    if end is None:
      return None
    raw = value[name.end():end]
    text = raw[1:-1] if raw[0] in ("{", '"') else raw
    fields[name[1].lower()] = " ".join(re.sub(r"[{}]", "", text).split())
    comma = _BIBTEX_COMMA.match(value, end)
    index = comma.end() if comma else end
    if comma is None:
      break
  if _BIBTEX_END.fullmatch(value, index) is None:
    return None
  return BibtexEntry(start[1].lower(), start[2], fields)


def _reference(value):
  if is_doi(value):
    return None
  entry = bibtex_entry(value)
  # Viash joins the values of an argument with semicolons and gives them to a script in a string literal of one line,
  # so an entry with either does not reach a loader in one piece
  if entry is not None and "title" in entry.fields and "doi" not in entry.fields and not re.search(r"[;\r\n]", value):
    return None
  return (
    "a DOI such as 10.1038/s41587-023-01881-x, without https://doi.org/ in front, or for a publication without a DOI "
    "its complete BibTeX entry with a title, on one line and without a semicolon, such as "
    "@misc{key, title = {A title}, year = {2020}}"
  )


def _license(value):
  if value == NO_LICENSE or value in LICENSES or LICENSE_REF.fullmatch(value):
    return None
  return (
    f"an SPDX identifier that `dataset_metadata.LICENSES` lists (such as CC-BY-4.0), LicenseRef-<name> for terms "
    f"without one, or {NO_LICENSE} when no licence was found"
  )


def _source_id(value):
  prefix, _, accession = value.partition(":")
  if prefix in SOURCE_ID_PREFIXES and accession and not any(character.isspace() for character in accession):
    return None
  return f"<prefix>:<accession> such as geo:GSE194122, with one of the prefixes {', '.join(SOURCE_ID_PREFIXES)}"


class Field(NamedTuple):
  """A field of the dataset store."""

  description: str
  required: bool = True
  multiple: bool = False  # whether it is a list of values
  values: tuple[str, ...] = ()  # the values it can have, when those are fixed
  expected: Callable[[str], str | None] | None = None  # what a value should have been, or None when it is valid
  argument: bool = True  # whether a loader takes it as an argument rather than derives it


FIELDS = {
  "dataset_id": Field(
    "A unique identifier for the dataset. This is different from the `obs.dataset_id` field, which is the identifier "
    "for the dataset from which the cell data is derived."
  ),
  "dataset_name": Field("A human-readable name for the dataset."),
  "dataset_summary": Field("Short description of the dataset."),
  "dataset_description": Field("Long description of the dataset."),
  "dataset_url": Field(
    "Link to the record of the original data: the page of the repository, portal or vendor it was downloaded from.",
    expected=_url,
  ),
  "dataset_reference": Field(
    "Publications that describe the dataset: the DOI of each, such as `10.1038/s41587-023-01881-x`, or its complete "
    "BibTeX entry on one line, such as `@misc{key, title = {A title}, year = {2020}}`, when it has no DOI.",
    required=False, multiple=True, expected=_reference,
  ),
  "dataset_source_id": Field(
    "Identifiers of the dataset in the repositories it was deposited in, as `<prefix>:<accession>` with a "
    "[Bioregistry](https://bioregistry.io) prefix, such as `geo:GSE194122`.",
    required=False, multiple=True, expected=_source_id,
  ),
  "dataset_source_version": Field(
    "Version or release of the source that was retrieved, such as the release of the CELLxGENE Census, when the "
    "source has versions.",
    required=False,
  ),
  "dataset_license": Field(
    "Licence of the original data, as its source states it: an [SPDX identifier](https://spdx.org/licenses/) such as "
    f"`CC-BY-4.0`, `LicenseRef-<name>` for terms without one, or `{NO_LICENSE}` when no licence was found.",
    expected=_license,
  ),
  "dataset_license_url": Field(
    f"Link to the statement of the licence. Required unless the licence is `{NO_LICENSE}`.",
    required=False, expected=_url,
  ),
  "dataset_data_access": Field(
    "How the original data of human donors can be accessed: `open` (anyone can download it), `controlled` (it takes "
    f"an application or a data use agreement) or `{NOT_APPLICABLE}` (the dataset has no human data).",
    values=("open", "controlled", NOT_APPLICABLE),
  ),
  "dataset_genome_reference": Field(
    f"Genome assembly that the reads or probes were aligned to, such as `GRCh38`; `{NOT_REPORTED}` when the source "
    f"does not say, `{NOT_APPLICABLE}` when nothing was aligned.",
  ),
  "dataset_gene_annotation": Field(
    f"Gene annotation that the counts are based on, such as `GENCODE v32`; `{NOT_REPORTED}` when the source does not "
    f"say, `{NOT_APPLICABLE}` when the features are not genes of an annotation.",
  ),
  "dataset_gene_panel": Field(
    "Name of the gene panel of a targeted assay, such as `Xenium Human Multi-Tissue and Cancer Panel`. Absent for a "
    "whole-transcriptome assay.",
    required=False,
  ),
  "dataset_cell_filtering": Field(
    "Whether observations were removed before the data was published: `unfiltered` (it has every cell or spot that "
    "the instrument or pipeline called), `author_filtered` (the authors removed observations, for example in "
    f"quality control) or `{NOT_REPORTED}`.",
    values=("unfiltered", "author_filtered", NOT_REPORTED),
  ),
  "dataset_schema_version": Field(
    f"Version of the dataset metadata that the dataset follows: `{SCHEMA_VERSION}`, or `2.0.0` for a dataset built "
    "before it whose references are all DOIs.",
    values=SCHEMA_VERSIONS, argument=False,
  ),
  "annotation_columns": Field(
    "Other columns of the cell table that hold annotations, such as a coarser cell type or the labels of the "
    "authors. Each has a `<column>_source`, `<column>_method` and `<column>_source_description`.",
    required=False, multiple=True,
  ),
}


def constant_key(column):
  """The key of the dataset store that summarises `column` of the cell table."""
  return f"dataset_{column}"


def constant_description(column):
  """What the spec says about the dataset-level value of `column`."""
  return (
    f"The `{column}` of every observation, or `{MIXED}` when the observations differ: then `obs.{column}` says which "
    f"each has. Present exactly when the cell table has `{column}`."
  )


class Item(NamedTuple):
  """An item of a dataset whose source the dataset store records, in the keys `provenance_keys` gives."""

  what: str  # what it is, to follow 'the' and 'no'
  present: Callable[[dict], bool]  # whether the dataset with this inventory has the item
  annotation: bool = False  # an interpretation of the data, which has a method, rather than a measurement or record
  ground_truth: str | None = None  # the kind of ground truth it is, when people made or verified it
  description: str | None = None  # what the description of its source says, when not who made it and how


def _labels(inventory, *columns):
  return [value for column in columns for value in inventory["values"].get(column, [])]


# the items that a dataset of any modality can have
ITEMS = {
  "counts": Item(
    "counts", lambda inventory: True,
    description="Who made the counts, and how: the pipeline and its version, in one or two sentences.",
  ),
  "batch": Item(
    "batch labels", lambda inventory: any(value is not None for value in _labels(inventory, "batch")),
    description=(
      "What a batch of this dataset is, such as a donor, a sample or a sequencing run, and who defined it, in one or "
      "two sentences."
    ),
  ),
  "cell_type": Item(
    "cell type annotations",
    lambda inventory: count_annotations(_labels(inventory, "cell_type", "cell_type_ontology_term_id")) > 0,
    annotation=True, ground_truth="cell types",
  ),
}


def annotation_column(column):
  """The item that a column of `annotation_columns` is."""
  return Item(f"`{column}` annotations", lambda inventory: True, annotation=True)


def provenance_keys(name, item):
  """The keys of the dataset store that say where an item comes from: who made it, how (annotations only), and a
  description of both."""
  return [f"{name}_source", *([f"{name}_method"] if item.annotation else []), f"{name}_source_description"]


def provenance_descriptions(name, item, required=False):
  """What the spec says about each key of `provenance_keys`. An item that not every dataset has is not `required`."""
  only = "" if required else f"\nAbsent when the dataset has no {item.what}."
  descriptions = {
    f"{name}_source": f"Who made the {item.what}: {_listed(SOURCES)}.",
    f"{name}_method": f"Method that produced the {item.what}: {_listed(METHODS)}.",
    f"{name}_source_description": item.description or f"Who made the {item.what}, and how, in one or two sentences.",
  }
  return {key: descriptions[key] + only for key in provenance_keys(name, item)}


def _listed(values):
  *first, last = [f"`{value}`" for value in values]
  return f"{', '.join(first)} or {last}"


def vocabulary_description():
  """What the description of a spec says about the values of `<item>_source` and `<item>_method`."""
  def definitions(key, values):
    return "\n".join([f"`<item>_{key}` is one of:", "", *(f"- `{value}`: {text}." for value, text in values.items())])

  return "\n\n".join([
    definitions("source", SOURCES),
    definitions("method", METHODS),
    f"An annotation is ground truth when its method is {_listed(GROUND_TRUTH_METHODS)}.",
  ])


def description(store, table):
  """What the description of a spec says about the dataset metadata of a file, in paragraphs. `store` and `table` say
  where its dataset store and its cell table are, such as '`uns`' and '`obs`'."""
  return "\n\n".join([
    f"Dataset metadata is stored in {store}. Next to the name and the description of the dataset, it records the "
    "licence of the original data, the identifiers of its source and how the data was measured. A value that the "
    f"source does not report is written as `{NOT_REPORTED}`, `unknown` or `{NO_LICENSE}`, never guessed.",
    f"The organism, assay and tissue are annotated per observation in {table}, so a dataset can have observations of "
    "several organisms. The dataset metadata summarises each of these columns as `dataset_<column>`: the value that "
    f"every observation has, or `{MIXED}` when the observations differ. Read `dataset_organism` first, and look at the "
    f"`organism` column only when it is `{MIXED}`.",
    "A loader translates the annotations of its source to the columns of this format. When it harmonises a column, "
    "such as the cell types, it keeps the original values in `author_<column>`.",
    "The dataset metadata also says where each item of the dataset comes from, such as the counts or the cell type "
    "annotations: `<item>_source` is who made it, `<item>_method` is how it was made (annotations only) and "
    "`<item>_source_description` describes both in one or two sentences. An item has these exactly when the dataset "
    "has the item. The columns that `annotation_columns` lists are items too. When a loader harmonised a column, the "
    "source of that column says who made the original values in `author_<column>`.",
    vocabulary_description(),
  ])


# separates the descriptions in a list argument: a sentence can contain the `;` that separates the values of the other
# list arguments, and viash also splits each value of a list on the separator
DESCRIPTION_SEPARATOR = ";;"


def _argument(key, description, required, multiple=False, choices=(), multiple_sep=None):
  argument = {
    "name": f"--{key}", "type": "string", "description": description, "required": required, "multiple": multiple,
    "choices": list(choices),
  }
  return argument if multiple_sep is None else {**argument, "multiple_sep": multiple_sep}


def field_arguments():
  """The arguments of a loader that are fields of the dataset store, and those that say where each of the
  `annotation_columns` comes from (see `dataset_store`). The id is left out: a loader takes it as `--dataset_id`, a
  workflow as `--id`."""
  each = "each of the `annotation_columns`"
  return [
    *(
      _argument(key, field.description, field.required, field.multiple, field.values)
      for key, field in FIELDS.items() if field.argument and key != "dataset_id"
    ),
    _argument(
      "annotation_columns_source", f"Who made {each}, in the same order: {_listed(SOURCES)}.", False, True, SOURCES
    ),
    _argument(
      "annotation_columns_method", f"Method that produced {each}, in the same order: {_listed(METHODS)}.", False, True,
      METHODS,
    ),
    _argument(
      "annotation_columns_source_description",
      f"Who made {each}, and how, in one or two sentences, in the same order. The descriptions are separated by "
      f"`{DESCRIPTION_SEPARATOR}`, since a sentence can contain a `;`.",
      False, True, multiple_sep=DESCRIPTION_SEPARATOR,
    ),
  ]


def source_arguments(items=ITEMS, always=("counts",)):
  """The arguments of a loader that say where each of `items` comes from, of which every dataset has those in
  `always`."""
  choices = {"source": SOURCES, "method": METHODS}
  return [
    _argument(key, text, name in always, choices=choices.get(key.removeprefix(f"{name}_"), ()))
    for name, item in items.items()
    for key, text in provenance_descriptions(name, item, required=name in always).items()
  ]


def spec_entries(columns, items=ITEMS, always=("counts",)):
  """The entries of the dataset store in the spec of a file whose cell table has `columns` (whether each is required,
  by name) and which can have `items`, of which every dataset has those in `always`: the fields, the organism, assay
  and tissue, the sources of the items, and the annotation columns."""
  def entry(name, description, required, multiple=False):
    return {"type": "string", "name": name, "description": description, "required": required, "multiple": multiple}

  fields = {key: entry(key, field.description, field.required, field.multiple) for key, field in FIELDS.items()}
  annotation_columns = fields.pop("annotation_columns")
  return [
    *fields.values(),
    *(
      entry(constant_key(column), constant_description(column), columns[column])
      for column in CONSTANT_COLUMNS if column in columns
    ),
    *(
      entry(key, description, name in always)
      for name, item in items.items()
      for key, description in provenance_descriptions(name, item, required=name in always).items()
    ),
    annotation_columns,
  ]


def plain(value):
  """`value` as plain Python: the numpy arrays and scalars that anndata reads lists and numbers as become those."""
  return value.tolist() if hasattr(value, "tolist") else value


def distinct(column):
  """The distinct values of a column of a cell table as sorted text, then None when observations have no value."""
  values = sorted(str(value) for value in column.dropna().unique())
  return [*values, None] if column.isna().any() else values


def summarise(values):
  """The value that describes a whole dataset: the only one of `values` (the distinct values of a column, None for
  observations without one), `mixed` when they differ, or None when there is no value at all."""
  if all(value is None for value in values):
    return None
  return values[0] if len(values) == 1 else MIXED


def constants(obs):
  """The dataset-level organism, assay and tissue (and their ontology term ids) of a cell table."""
  result = {}
  for column in CONSTANT_COLUMNS:
    if column in obs.columns:
      value = summarise(distinct(obs[column]))
      if value is None:
        raise ValueError(f"Column '{column}' of the cell table has no values")
      result[constant_key(column)] = value
  return result


def read(obj):
  """The dataset store and the cell table of an AnnData, MuData or SpatialData object, and what the store is called."""
  if hasattr(obj, "tables"):
    return obj.attrs, obj.tables[TABLE].obs, "attrs"
  return obj.uns, obj.obs, "uns"


def update_constants(obj):
  """Set the dataset-level organism, assay and tissue of `obj` from its cell table, for example after a subset of its
  observations was taken."""
  store, obs, _ = read(obj)
  for column in CONSTANT_COLUMNS:
    store.pop(constant_key(column), None)
  store.update(constants(obs))


def drop_absent(store, inventory, items=ITEMS):
  """Remove from `store` the sources of the items that the dataset with `inventory` does not have, for example the
  cell types that a subset of its observations lost."""
  for name, item in items.items():
    if not item.present(inventory):
      for key in provenance_keys(name, item):
        store.pop(key, None)


def update(obj):
  """Bring the dataset store of an AnnData or MuData object in line with its cell table after a subset of its
  observations was taken: the organism, assay and tissue, and the sources of the items it still has."""
  update_constants(obj)
  store, obs, slot = read(obj)
  drop_absent(store, inventory(store, obs, slot))


def dataset_store(par, obs, items=ITEMS):
  """The dataset store of a loader with arguments `par` that made the cell table `obs`.

  It has the arguments that are fields, the provenance arguments of `items` and of the `annotation_columns` (whose
  sources, methods and descriptions are the lists `annotation_columns_source`, `annotation_columns_method` and
  `annotation_columns_source_description`, in the same order), the schema version, and the organism, assay and
  tissue of `obs`. Unset arguments are left out.
  """
  store = {key: par.get(key) for key, field in FIELDS.items() if field.argument}
  for name, item in items.items():
    store |= {key: par.get(key) for key in provenance_keys(name, item)}
  columns = par.get("annotation_columns") or []
  for suffix in ["source", "method", "source_description"]:
    values = par.get(f"annotation_columns_{suffix}") or []
    if len(values) != len(columns):
      raise ValueError(
        f"Argument 'annotation_columns_{suffix}' has {len(values)} values, expected one for each of the "
        f"{len(columns)} annotation_columns"
      )
    store |= {f"{column}_{suffix}": value for column, value in zip(columns, values)}
  store["dataset_schema_version"] = SCHEMA_VERSION
  store |= constants(obs)
  return {key: value for key, value in store.items() if value is not None and value != []}


def inventory(store, obs, slot="uns"):
  """What `check` needs to know of a dataset, as a plain dict: its dataset store (called `slot` in messages), the
  columns of its cell table, and the distinct values of the columns in `VALUE_COLUMNS`."""
  return {
    "slot": slot,
    "store": {key: plain(value) for key, value in store.items()},
    "obs_columns": [str(column) for column in obs.columns],
    "values": {column: distinct(obs[column]) for column in VALUE_COLUMNS if column in obs.columns},
  }


def present_items(inventory, items=ITEMS):
  """The items that a dataset has, whoever made them."""
  return [name for name, item in items.items() if item.present(inventory)]


def ground_truth(inventory, items=ITEMS):
  """The kinds of ground truth that a dataset has: those of its annotations that people made or verified."""
  store = inventory["store"]
  return sorted({
    item.ground_truth
    for name, item in items.items()
    if item.ground_truth and item.present(inventory) and store.get(f"{name}_method") in GROUND_TRUTH_METHODS
  })


def _where(inventory, key):
  return f"{inventory['slot']}['{key}']"


def _check_text(where, value, field=None):
  """Problems with one value that should be text, and one of the values or of the form of `field`."""
  if not isinstance(value, str) or is_blank(value):
    return [f"{where} is {value!r}, expected text"]
  if field and field.values and value not in field.values:
    return [f"{where} is '{value}', expected {' or '.join(field.values)}"]
  problem = field.expected(value) if field and field.expected else None
  return [f"{where} is '{value}', expected {problem}"] if problem else []


def _check_fields(inventory):
  """Problems with the fields of the dataset store."""
  store, messages = inventory["store"], []
  for key, field in FIELDS.items():
    where, value = _where(inventory, key), store.get(key)
    if value is None:
      if field.required:
        messages.append(f"{where} is missing")
    elif not field.multiple:
      messages += _check_text(where, value, field)
    elif not isinstance(value, list) or not value:
      messages.append(f"{where} is {value!r}, expected a list of one or more values")
    else:
      for element in value:
        messages += _check_text(where, element, field)
      if len(set(map(str, value))) < len(value):
        messages.append(f"{where} has the same value more than once: {value}")

  licence, licence_url = store.get("dataset_license"), store.get("dataset_license_url")
  if isinstance(licence, str) and licence != NO_LICENSE and _license(licence) is None and licence_url is None:
    messages.append(f"{_where(inventory, 'dataset_license_url')} is missing, but the licence is '{licence}'")

  for key in store:
    if key.startswith("dataset_") and key not in FIELDS and key not in map(constant_key, CONSTANT_COLUMNS):
      messages.append(f"{_where(inventory, key)} is not a field of the dataset metadata")
  return messages


def _check_access(inventory):
  """Problems with how the data of human donors can be accessed, given the organisms of the dataset."""
  access = inventory["store"].get("dataset_data_access")
  organisms = inventory["values"].get("organism_ontology_term_id")
  if access not in FIELDS["dataset_data_access"].values or organisms is None:
    return []
  where = _where(inventory, "dataset_data_access")
  if HUMAN in organisms and access == NOT_APPLICABLE:
    return [f"{where} is '{access}', but the dataset has human observations ({HUMAN}), expected open or controlled"]
  if HUMAN not in organisms and access != NOT_APPLICABLE:
    return [f"{where} is '{access}', but the dataset has no human observations ({HUMAN}), expected {NOT_APPLICABLE}"]
  return []


def _check_constants(inventory):
  """Problems with the dataset-level organism, assay and tissue, which follow from the cell table."""
  store, messages = inventory["store"], []
  messages += [
    f"the cell table has no {column} column" for column in REQUIRED_COLUMNS if column not in inventory["obs_columns"]
  ]
  for column in CONSTANT_COLUMNS:
    key = constant_key(column)
    where, value = _where(inventory, key), store.get(key)
    if column not in inventory["obs_columns"]:
      if value is not None:
        messages.append(f"{where} is set, but the cell table has no {column} column")
      continue
    values = inventory["values"].get(column, [])
    expected = summarise(values)
    if expected is None:
      messages.append(f"column {column} of the cell table has no values")
    elif MIXED in values:
      messages.append(f"column {column} of the cell table has the value '{MIXED}', which only the dataset store uses")
    elif value is None:
      messages.append(f"{where} is missing, expected '{expected}' as in column {column} of the cell table")
    elif value != expected:
      shown = ", ".join("no value" if each is None else f"'{each}'" for each in values[:5])
      more = f" and {len(values) - 5} more" if len(values) > 5 else ""
      messages.append(
        f"{where} is {value!r}, expected '{expected}': column {column} of the cell table has {shown}{more}"
      )
  return messages


def _check_item(inventory, name, item, present):
  """Problems with the keys that say where one item comes from."""
  store, keys = inventory["store"], provenance_keys(name, item)
  source_key, description_key, method_key = keys[0], keys[-1], f"{name}_method"
  if not present:
    return [
      f"{_where(inventory, key)} is set, but the dataset has no {item.what}"
      for key in dict.fromkeys([*keys, method_key]) if store.get(key) is not None
    ]
  messages = [
    f"{_where(inventory, key)} is missing for the {item.what}" for key in keys if store.get(key) is None
  ]
  source, method, description = store.get(source_key), store.get(method_key), store.get(description_key)
  if source is not None and source not in list(SOURCES):
    messages.append(f"{_where(inventory, source_key)} is {source!r}, expected {' or '.join(SOURCES)}")
  if method is not None and not item.annotation:
    messages.append(f"{_where(inventory, method_key)} is set, but only annotations have a method, not {item.what}")
  elif method is not None and method not in list(METHODS):
    messages.append(f"{_where(inventory, method_key)} is {method!r}, expected {' or '.join(METHODS)}")
  elif source == "loader" and method is not None and method != "algorithmic":
    messages.append(
      f"{_where(inventory, method_key)} is '{method}', but a loader only derives values (source 'loader'), "
      "expected algorithmic"
    )
  if description is not None and (not isinstance(description, str) or is_blank(description)):
    messages.append(f"{_where(inventory, description_key)} is {description!r}, expected one or two sentences")
  return messages


def _check_provenance(inventory, items):
  """Problems with the keys that say where the items and the annotation columns of a dataset come from."""
  store, messages = inventory["store"], []
  columns = store.get("annotation_columns")
  columns = [column for column in columns if isinstance(column, str)] if isinstance(columns, list) else []
  where = _where(inventory, "annotation_columns")
  for column in columns:
    if column in items:
      messages.append(f"{where} names '{column}', which already is an item of a dataset")
    elif column not in inventory["obs_columns"]:
      messages.append(f"{where} names '{column}', which is not a column of the cell table")
  columns = [column for column in columns if column not in items]

  for name, item in items.items():
    messages += _check_item(inventory, name, item, item.present(inventory))
  for column in dict.fromkeys(columns):
    messages += _check_item(inventory, column, annotation_column(column), True)

  # `x_source_description` does not end with `_source`
  for key in store:
    for suffix in ["_source_description", "_source"]:
      name = key.removesuffix(suffix)
      if name != key and name not in items and name not in columns:
        messages.append(
          f"{_where(inventory, key)} is the source of '{name}', which is not an item of a dataset or one of its "
          "annotation_columns"
        )
  return messages


def disease_problems(par):
  """Problems with the disease arguments of a loader (`DISEASE_COLUMNS`), which are given together or not at all."""
  given = [key for key in DISEASE_COLUMNS if par.get(key) is not None]
  if not given or len(given) == len(DISEASE_COLUMNS):
    return []
  missing = [key for key in DISEASE_COLUMNS if key not in given]
  return [
    f"par['{missing[0]}'] is missing, but par['{given[0]}'] is set: "
    f"{' and '.join(DISEASE_COLUMNS)} are only given together"
  ]


def check_arguments(par, items=ITEMS):
  """Problems with the arguments of a loader (see `field_arguments` and `source_arguments`) that show before it loads
  any data: the form and the values of the fields, and of the sources of `items` and of the `annotation_columns`, and
  the disease arguments, which are given together or not at all (`disease_problems`)."""
  store = {key: value for key, value in par.items() if value is not None and value != []}
  columns = [column for column in store.get("annotation_columns", []) if isinstance(column, str)]
  messages = []
  for suffix in ["source", "method", "source_description"]:
    values = store.pop(f"annotation_columns_{suffix}", [])
    if len(values) != len(columns):
      messages.append(
        f"par['annotation_columns_{suffix}'] has {len(values)} values, expected one for each of the {len(columns)} "
        "annotation_columns"
      )
    else:
      store |= {f"{column}_{suffix}": value for column, value in zip(columns, values)}
  inventory = {"slot": "par", "store": {**store, "dataset_schema_version": SCHEMA_VERSION}}
  messages += _check_fields(inventory)
  for name, item in {**items, **{column: annotation_column(column) for column in columns}}.items():
    # whether a dataset has an item only shows in its data, so an item without any argument is left alone
    if any(store.get(key) is not None for key in [*provenance_keys(name, item), f"{name}_method"]):
      messages += _check_item(inventory, name, item, True)
  return messages + disease_problems(par)


def check(inventory, items=ITEMS):
  """Problems with the metadata of a dataset that can have `items`, one message each."""
  return [
    *_check_fields(inventory),
    *_check_access(inventory),
    *_check_constants(inventory),
    *_check_provenance(inventory, items),
  ]
