"""Shared steps of the test resource scripts in this directory.

The scripts describe the datasets and how they are processed; the mechanics of
running the workflows and storing the results live here.

A script either stores its outputs in LaminDB, as a collection, or with `--local` puts them in
`resources_test/common/` where `scripts/sync_resources.sh` would, without writing to LaminDB.
lamindb is only imported when it is needed, so the local mode of a script that only reads
public data needs no Lamin login.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

PROJECT = "openproblems-bio/datasets"
REPO_URL = "https://github.com/openproblems-bio/datasets"
# the keys of the collections, and where scripts/sync_resources.sh puts them unless _viash.yaml says otherwise
KEY_PREFIX = "resources_test/datasets/"
LOCAL_DIR = "resources_test/common"


def git(*args):
  return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()


REPO_ROOT = Path(git("rev-parse", "--show-toplevel"))

sys.path.insert(0, str(REPO_ROOT / "scripts/lamin"))
import instances  # noqa: E402

# scripts/create_resources/helpers/audit.py, as a top-level module: its directory rather than
# scripts/create_resources, appended, so that the helpers package there does not shadow this file
sys.path.append(str(REPO_ROOT / "scripts/create_resources/helpers"))
import audit  # noqa: E402, F401  (used by the scripts as helpers.audit)

# whether this run writes nothing to LaminDB, whether it is tracked there, and the most memory its workflows may use;
# set by start()
local = False
tracked = False
max_memory = None

# a memory size as Nextflow writes it, such as 64.GB or 512 MB
MEMORY = re.compile(r"(\d+(?:\.\d+)?)\s*\.?\s*([KMGT]?B)", re.IGNORECASE)
UNITS = {"B": 0, "KB": 1, "MB": 2, "GB": 3, "TB": 4}


def parse_args(description, argv=None):
  parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
  parser.add_argument(
    "--local", action="store_true",
    help=f"put the test resources in {LOCAL_DIR}/, where scripts/sync_resources.sh would, instead of storing them in "
    "LaminDB; writes nothing to LaminDB",
  )
  parser.add_argument(
    "--max-memory", type=memory_size, metavar="SIZE",
    help="the most memory the workflows may use, such as 30.GB: caps the memory of every task, which Docker enforces, "
    "and runs tasks one after another when together they would need more (default: no cap)",
  )
  return parser.parse_args(argv)


def memory_size(text):
  """`text` if it is a memory size that Nextflow reads, such as 30.GB."""
  if not MEMORY.fullmatch(text.strip()):
    raise argparse.ArgumentTypeError(f"'{text}' is not a memory size such as 30.GB")
  return text.strip()


def memory_bytes(text):
  number, unit = MEMORY.fullmatch(text.strip()).groups()
  return float(number) * 1024 ** UNITS[unit.upper()]


def memory_config(highmem=None, lowmem=None, max_memory=None):
  """The Nextflow config that sets the memory of the `highmem` and `lowmem` processes, each at most `max_memory`, and
  gives the local executor `max_memory` in total, with no swap for the containers; None when there is nothing to
  set."""
  memory = {label: value for label, value in [("highmem", highmem), ("lowmem", lowmem)] if value is not None}
  if max_memory is not None:
    memory = {
      label: max_memory if memory_bytes(value) > memory_bytes(max_memory) else value for label, value in memory.items()
    }
  if not memory and max_memory is None:
    return None
  lines = [f"  withLabel: {label} {{ memory = {value} }}\n" for label, value in memory.items()]
  if max_memory is not None:
    # Docker lets a container swap as much again as its memory, unless told otherwise
    lines.insert(0, '  containerOptions = { task.memory ? "--memory-swap ${task.memory.toMega()}m" : "" }\n')
  config = f"process {{\n{''.join(lines)}}}\n"
  if max_memory is not None:
    config += f"executor {{\n  $local {{ memory = {max_memory} }}\n}}\n"
  return config


def start(args, transform, script):
  """Unless the script runs with `--local` (`args` of `parse_args`), track it in LaminDB as `transform`.

  `script` is the path of the script (`__file__`), which the run links to on GitHub.
  """
  global local, tracked, max_memory
  local = args.local
  max_memory = args.max_memory
  if local:
    print(f"Running locally: the test resources go to {LOCAL_DIR}/, nothing is written to LaminDB")
    return
  import lamindb as ln

  check_instance()
  script = Path(script).resolve()
  # lamindb takes the file that calls track() as the script, which is this one: all scripts would share one transform
  ln.track(transform, project=PROJECT, path=script)
  if Path(ln.context.transform.key).name != script.name:
    raise RuntimeError(f"The run of {script.name} is tracked as '{ln.context.transform.key}'")
  tracked = True
  link_to_github(script.relative_to(REPO_ROOT).as_posix())


def finish():
  if tracked:
    import lamindb as ln

    ln.finish()


def check_instance():
  """Make sure the .lamin dev-dir in the repo root and $LAMIN_INSTANCE select the same, allowed instance, and that
  test resources for production come from a release build."""
  import lamindb as ln

  slug = instances.check_connected(ln.setup.settings.instance.slug)
  if slug == instances.PRODUCTION:
    check_release_checkout()


RELEASE_BRANCH = re.compile(r"origin/release/[0-9]+\.[0-9]+\.x")


def check_release_checkout(git=git):
  """Make sure the checkout is a commit of a release branch without changes to tracked files.

  A release build has the workflows in `target/` with Docker images tagged with its version, which stay put;
  those of build/main, or of a local build, change.
  """
  commit = git("rev-parse", "HEAD")
  branches = [line.strip() for line in git("branch", "-r", "--contains", commit).splitlines()]
  if not any(RELEASE_BRANCH.fullmatch(branch) for branch in branches):
    raise RuntimeError(
      f"Test resources for {instances.PRODUCTION} are built from a release build: check out a commit of a release "
      f"branch (e.g. the tag v0.2.0 on release/0.2.x) instead of {commit[:12]}"
    )
  # .lamin/current_instance has to point at production to write there, so it is the one change allowed
  if git("status", "--porcelain", "--untracked-files=no", "--", ":/", ":(top,exclude).lamin"):
    raise RuntimeError(f"Test resources for {instances.PRODUCTION} are built from a checkout without changes")


def link_to_github(script):
  """Point the transform of the current run to the script on GitHub.

  Only done when the script is committed and pushed, so the link shows the code that ran.
  """
  import lamindb as ln

  commit = git("rev-parse", "HEAD")
  if git("status", "--porcelain", "--", str(REPO_ROOT / script)) or not git("branch", "-r", "--contains", commit):
    print(f"Not linking to GitHub: {script} has uncommitted or unpushed changes")
    return
  transform = ln.context.transform
  transform.reference = f"{REPO_URL}/blob/{commit}/{script}"
  transform.reference_type = "url"
  transform.save()


def with_metadata(params, metadata):
  """The parameters of a load workflow with `metadata`, from the audit file of the full dataset (`audit.read`).

  Each key is set in one place only, so the script cannot quietly override what the audit found.
  """
  both = sorted(set(params) & set(metadata))
  if both:
    raise ValueError(f"{', '.join(both)} set both in the script and in the audit file; keep each in one place")
  return {**params, **metadata}


def fetch_private(key, instance="openproblems-bio/private"):
  """Download an artifact from a private instance, return its local path.

  Tracking it as a run input would copy its record into this public instance, so its
  `lamin://` URI is recorded in the parameters of the run instead.
  """
  import lamindb as ln

  artifact = ln.Artifact.connect(instance).get(key=key)
  path = artifact.cache(is_run_input=False)
  run = ln.context.run if tracked else None
  if run is not None:
    params = run.params or {}
    inputs = {**params.get("private_inputs", {}), key: f"lamin://{instance}/artifact/{artifact.uid}"}
    run.params = {**params, "private_inputs": inputs}
    run.save()
  return path


def run_workflow(workflow, params, highmem=None, lowmem=None, output_dir=None):
  """Run a workflow of this repository, return the directory with its outputs.

  `highmem` and `lowmem` override the memory of processes with that label (e.g. "64.GB"),
  for workflows that load large source files, up to `--max-memory`. Pass the `output_dir` of a
  previous run to publish into the same directory.
  """
  output_dir = Path(output_dir or tempfile.mkdtemp())

  # record the parameters on the run, e.g. which source release and query a dataset came from
  if tracked:
    import lamindb as ln

    run = ln.context.run
    run.params = {**(run.params or {}), workflow: params}
    run.save()

  params_file = output_dir / f"params_{workflow.replace('/', '_')}.json"
  params_file.write_text(json.dumps({**params, "publish_dir": str(output_dir)}))
  configs = ["-c", "common/nextflow_helpers/labels_ci.config"]
  config = memory_config(highmem, lowmem, max_memory)
  if config is not None:
    config_file = output_dir / f"memory_{workflow.replace('/', '_')}.config"
    config_file.write_text(config)
    configs += ["-c", str(config_file)]
  subprocess.run(
    [
      "nextflow", "run", ".",
      "-main-script", f"target/nextflow/workflows/{workflow}/main.nf",
      "-profile", "docker",
      *configs,
      "-params-file", str(params_file),
    ],
    cwd=REPO_ROOT,
    env={**os.environ, "NXF_SYNTAX_PARSER": "v1"},
    check=True,
  )
  return output_dir


def store(output_dir, files, key, description, modality=None, annotate=True):
  """Store the files as a collection with `key` (see `save_collection`), or with `--local` put them where
  `scripts/sync_resources.sh` puts that collection (see `place_local`)."""
  if local:
    return place_local(output_dir, files, key)
  return save_collection(output_dir, files, key, description, modality=modality, annotate=annotate)


def local_dest(key, repo_root=REPO_ROOT):
  """Where `scripts/sync_resources.sh` puts the collection with `key`: the `dest` of its entry in
  `info.test_resources` of `_viash.yaml`, or `resources_test/common/<name>` for a key `resources_test/datasets/<name>`
  that is not listed there yet."""
  if not key.startswith(KEY_PREFIX) or key == KEY_PREFIX:
    raise ValueError(f"The key of a test resource starts with {KEY_PREFIX}, '{key}' does not")
  config = yaml.safe_load((repo_root / "_viash.yaml").read_text())
  resources = (config.get("info") or {}).get("test_resources") or []
  dests = [resource["dest"] for resource in resources if resource.get("strip_prefix") == f"{key}/"]
  # normalised without following symlinks: like the sync, a symlink at dest is replaced, not what it points to
  dest = Path(os.path.abspath(repo_root / (dests[0] if dests else f"{LOCAL_DIR}/{key.removeprefix(KEY_PREFIX)}")))
  local_dir = Path(os.path.abspath(repo_root / LOCAL_DIR))
  if not dest.is_relative_to(local_dir) or dest == local_dir:
    raise ValueError(f"The collection '{key}' goes to {dest}, which is not a directory in {local_dir}")
  return dest


def place_local(output_dir, files, key, repo_root=REPO_ROOT):
  """Copy the files to where `scripts/sync_resources.sh` puts the collection with `key`, return that directory.

  Like the sync, this first removes that directory, so it holds only the files of this run; the other collections
  in `resources_test/common/` are left alone.
  """
  output_dir = Path(output_dir)
  missing = [file for file in files if not (output_dir / file).exists()]
  if missing:
    raise FileNotFoundError(f"{', '.join(missing)} not in {output_dir}")
  dest = local_dest(key, repo_root)
  if dest.is_dir() and not dest.is_symlink():
    shutil.rmtree(dest)
  else:
    dest.unlink(missing_ok=True)
  for file in files:
    source, target = output_dir / file, dest / file
    target.parent.mkdir(parents=True, exist_ok=True)
    if source.is_dir():
      shutil.copytree(source, target)
    else:
      shutil.copy2(source, target)
  print(f"Copied {len(files)} files to {dest}")
  return dest


def save_collection(output_dir, files, key, description, modality=None, annotate=True):
  """Store each file as an artifact under `key` and group them in a collection with that key.

  Earlier versions keep their files, so a pinned version of the collection stays downloadable.
  Datasets are annotated with everything the website shows about them (see
  `scripts/lamin/annotate_artifacts.py`), unless `annotate` is false, for datasets that don't
  follow a file format in `src/api` the script can read.
  """
  import annotate_artifacts
  import lamindb as ln

  artifacts = []
  for file in files:
    artifact = ln.Artifact(
      output_dir / file,
      key=f"{key}/{file}",
      description=f"{description}: {file}",
      overwrite_versions=False,
    ).save()
    spec = annotate_artifacts.spec_for(artifact) if annotate else None
    if spec is not None:
      annotate_artifacts.annotate_artifact(artifact, spec, modality=modality)
    artifacts.append(artifact)
  collection = ln.Collection(artifacts, key=key, description=description).save()
  print(f"lamin://{ln.setup.settings.instance.slug}/collection/{collection.uid}")
  return collection
