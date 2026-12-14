"""Check the parameters of every dataset against the arguments of its workflow.

Viash refuses a `param_list` entry with a key that is not an argument of the workflow, so
this catches a bad parameter before a launch does, also one from the audit file of a dataset.
It reads the built workflow configs, so build them first with
`viash ns build --runner nextflow --query '^workflows/'`.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
import helpers  # noqa: E402
from helpers import audit  # noqa: E402
import process_datasets  # noqa: E402

UID = "abcdefghijklmnop0000"


def workflow_arguments(workflow):
  """The arguments of a built workflow, by name without `--`."""
  config = helpers.REPO_ROOT / "target/nextflow/workflows" / workflow / ".config.vsh.yaml"
  if not config.exists():
    pytest.skip(f"{config} is not built")
  config = yaml.safe_load(config.read_text())
  arguments = config.get("arguments", []) + [a for group in config.get("argument_groups", []) for a in group["arguments"]]
  # every workflow takes the id of a `param_list` entry, also when it is not an argument
  return {"id": {"name": "--id"}} | {argument["name"].removeprefix("--"): argument for argument in arguments}


def required(arguments):
  return {name for name, argument in arguments.items() if argument.get("required") and "default" not in argument}


# every load script in scripts/create_resources, with its workflow
LOAD_SCRIPTS = {process_datasets.workflow_of(module): module for module in process_datasets.LOAD_SCRIPTS}
LOAD_DATASETS = [(workflow, dataset["id"]) for workflow, module in LOAD_SCRIPTS.items() for dataset in module.DATASETS]
# what an audit file can give
ANNOTATION_KEYS = {f"annotation_columns{suffix}" for suffix in ["", "_source", "_method", "_source_description"]}
AUDIT_KEYS = audit.metadata_keys() | ANNOTATION_KEYS


def launch_entry(workflow, dataset_id):
  module = LOAD_SCRIPTS[workflow]
  return next(dataset for dataset in module.DATASETS if dataset["id"] == dataset_id), module.SHARED


def test_every_load_script_has_its_own_workflow():
  assert len(LOAD_SCRIPTS) == len(process_datasets.LOAD_SCRIPTS)
  assert all(workflow.split("/")[1].startswith("load_") for workflow in LOAD_SCRIPTS)


@pytest.mark.parametrize("workflow,dataset_id", LOAD_DATASETS)
def test_launch_entries_are_arguments(workflow, dataset_id):
  # what the launch script gives, without the audit file: an argument the audit cannot give is its job
  arguments = workflow_arguments(workflow)
  dataset, shared = launch_entry(workflow, dataset_id)
  given = {*helpers.params_of(dataset), *shared}
  assert given <= set(arguments), f"not arguments of {workflow}: {sorted(given - set(arguments))}"
  missing = required(arguments) - given - AUDIT_KEYS
  assert not missing, f"required by {workflow}, but neither the launch script nor an audit gives: {sorted(missing)}"


@pytest.mark.parametrize("workflow,dataset_id", LOAD_DATASETS)
def test_load_params_are_arguments(workflow, dataset_id):
  # the parameters of a launch, with the metadata of the audit file
  arguments = workflow_arguments(workflow)
  dataset, shared = launch_entry(workflow, dataset_id)
  params = helpers.launch_params(workflow, dataset, shared)
  given = {*params["param_list"][0], *(key for key in params if key != "param_list")}
  assert given <= set(arguments), f"not arguments of {workflow}: {sorted(given - set(arguments))}"
  assert required(arguments) <= given, f"required by {workflow}, but not given: {sorted(required(arguments) - given)}"


@pytest.mark.parametrize("workflow,key", [
  ("scrnaseq/process_scrnaseq", "datasets/scrnaseq/cellxgene_census/hlca/raw.anndata.zarr"),
  ("multimodal/process_multimodal", "datasets/multimodal/openproblems_neurips2021/bmmc_cite/raw.mudata.zarr"),
  ("spatial/process_spatial", "datasets/spatial/tenx_xenium/xenium/mouse_brain_rep1/raw.spatialdata.zarr"),
])
def test_process_params_are_arguments(workflow, key):
  arguments = workflow_arguments(workflow)
  param = process_datasets.raw_key_to_param(key, UID, "openproblems-bio/openproblems-staging")
  assert set(param) <= set(arguments), set(param) - set(arguments)
  assert required(arguments) <= set(param), required(arguments) - set(param)
