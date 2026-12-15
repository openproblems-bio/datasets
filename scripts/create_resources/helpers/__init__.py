"""Launch dataset workflows on the de.NBI cluster through Seqera, publishing the datasets they
create to LaminDB with nf-lamin.

The Nextflow config is common/nextflow_helpers/labels_denbi.config, then
src/config/lamin_denbi.config, then the Lamin instance, and for large datasets
src/config/large_datasets.config. nf-lamin records each run in LaminDB, so the scripts
themselves are not tracked.
"""

import argparse
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import yaml

from . import audit

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "scripts/lamin"))
from instances import PRODUCTION, resolve_instance  # noqa: E402
from instances import STAGING as DEFAULT_INSTANCE  # noqa: E402

PREFIXES = ("scrnaseq", "multimodal", "spatial")
# full datasets are published under datasets/<modality>/, since other repositories publish to the same instances
KEY_ROOT = "datasets"
# a load workflow writes the dataset metadata, which comes from the audit file of the dataset
LOAD_WORKFLOW = re.compile(r"[^/]+/load_[^/]+")
COMMIT_SHA = re.compile(r"[0-9a-f]{40}")
# the branch the CI builds every push to main into, with Docker images tagged `build_main` that move along
DEV_REVISION = "build/main"
# a release build (the Build workflow run with a version) goes to release/<major>.<minor>.x, with images tagged
# with the version, which stay put
REPOSITORY = "https://github.com/openproblems-bio/datasets.git"
# the tag of a release, on the commit the Build workflow added to its release branch, e.g. v0.2.0
RELEASE_TAG = re.compile(r"v[0-9]+\.[0-9]+\.[0-9]+")


@dataclass
class Launch:
  config: Path
  params: Path
  command: list[str]


def existing_keys(instance, key_prefixes):
  """The keys of the artifacts in `instance` that start with one of `key_prefixes`, read without connecting to it."""
  try:
    import lamindb as ln
  except ImportError as error:
    message = f"Checking {instance} for existing datasets needs lamindb, e.g. `uv run --with 'lamindb[aws]' ...`"
    raise ImportError(message) from error

  artifacts = ln.DB(instance).Artifact
  keys = set()
  for key_prefix in key_prefixes:
    keys.update(artifacts.filter(key__startswith=key_prefix).values_list("key", flat=True))
  return sorted(keys)


def check_revision(instance, revision):
  """The revision to build: `revision`, or build/main. Production needs the tag of a release, such as v0.2.0: its
  Docker images keep their tag, while those of build/main are retagged with every push to main, and the tag pins the
  commit. nf-lamin records the revision as the version of the transform, which holds at most 30 characters, so a
  launch by commit (which has no revision) cannot be tracked."""
  revision = revision or DEV_REVISION
  if instance == PRODUCTION and not RELEASE_TAG.fullmatch(revision):
    raise ValueError(
      f"A launch to {PRODUCTION} needs --revision with the tag of a release, such as v0.2.0, got {revision!r}: "
      f"the Docker images of {DEV_REVISION} move with every push to main, and a release branch moves with every "
      "release build. Run the Build workflow with a version and tag its commit to create one"
    )
  return revision


def tag_refs(tag):
  """The lines `git ls-remote` gives for `tag` and its peeled form in the repository on GitHub."""
  result = subprocess.run(
    ["git", "ls-remote", "--tags", REPOSITORY, f"refs/tags/{tag}", f"refs/tags/{tag}^{{}}"],
    check=True, capture_output=True, text=True,
  )
  return result.stdout.splitlines()


def check_release_tag(instance, revision, tag_refs=tag_refs):
  """Make sure the release tag of a launch to production exists on GitHub and points at its commit directly. Nextflow
  only finds the name of an annotated tag by the tag object, not by the commit it checks out, so it would run the
  commit without a revision name, and nf-lamin would take the 40-character SHA as the version of the transform."""
  if instance != PRODUCTION:
    return
  refs = tag_refs(revision)
  if not refs:
    raise ValueError(f"The tag {revision!r} is not on {REPOSITORY}")
  if any(line.endswith("^{}") for line in refs):
    raise ValueError(
      f"The tag {revision!r} is annotated: Nextflow would launch it without a revision name, so nf-lamin would not "
      "register the run. Replace it with a lightweight tag on the same commit: "
      f"git update-ref refs/tags/{revision} {revision}^{{commit}} && git push --force origin refs/tags/{revision}"
    )


def check_commit(instance, commit, revision=DEV_REVISION):
  """Make sure `commit` is a full commit SHA, if given. Production launches by tag instead: nf-lamin takes the
  commit of a launch by commit as the version of its transform, which is longer than the 30 characters LaminDB
  allows, so the run and its artifacts would not be registered."""
  if commit is None:
    return None
  if instance == PRODUCTION:
    raise ValueError(
      f"A launch to {PRODUCTION} takes no --commit: the tag {revision!r} pins the commit, and nf-lamin cannot track "
      "a run launched by commit (its 40-character SHA is too long for the version of a LaminDB transform)"
    )
  if not COMMIT_SHA.fullmatch(commit):
    raise ValueError(f"--commit needs the full 40-character lowercase SHA of a commit on {revision}, got {commit!r}")
  return commit


def key_prefix(modality):
  """The key prefix under which the datasets of a modality are published, e.g. `datasets/scrnaseq`."""
  return f"{KEY_ROOT}/{modality}"


def output_keys(prefix, params):
  """The keys a launch publishes under the key prefix `prefix`: every string `output*` parameter of each dataset,
  with `$id` filled in."""
  shared = {name: value for name, value in params.items() if name != "param_list"}
  keys = []
  for entry in params.get("param_list", []):
    entry = {**shared, **entry}
    outputs = [
      f"{prefix}/{value.replace('$id', entry['id'])}"
      for name, value in entry.items()
      if name.startswith("output") and isinstance(value, str)
    ]
    if not outputs:
      raise ValueError(f"Dataset '{entry['id']}' has no output parameter, so there is no key to check")
    keys += outputs
  return keys


def check_existing(instance, prefix, params, existing_keys):
  """Refuse to publish datasets whose keys already exist in `instance`, since nf-lamin would overwrite their files."""
  keys = existing_keys(instance, output_keys(prefix, params))
  if keys:
    shown = ", ".join(keys[:5]) + (f" and {len(keys) - 5} more" if len(keys) > 5 else "")
    raise ValueError(
      f"{instance} already has {shown}. Publishing these datasets again would overwrite the files of the existing "
      "versions if their content changed (laminlabs/nf-lamin#78); pass --allow-existing if you mean it"
    )


def launch(
  workflow, params, prefix, *, large=False, labels=None, instance=None, revision=None, commit=None,
  allow_existing=False, dry_run=False, work_dir=None, existing_keys=existing_keys, tag_refs=tag_refs,
):
  """Launch `target/nextflow/workflows/<workflow>/main.nf` with `params` on de.NBI.

  The datasets are published to `lamin://<instance>?prefix=datasets/<prefix>`, built from `commit` of `revision`
  (default: the latest commit of build/main). Production needs the tag of a release and no commit, and refuses
  datasets it already has, unless `allow_existing`. With `dry_run`, the config and params are written and the command is returned,
  but nothing is launched.
  """
  if prefix not in PREFIXES:
    raise ValueError(f"prefix must be one of {PREFIXES}, got '{prefix}'")
  instance = resolve_instance(instance)
  revision = check_revision(instance, revision)
  commit = check_commit(instance, commit, revision)
  check_release_tag(instance, revision, tag_refs)
  if instance == PRODUCTION and not allow_existing:
    check_existing(instance, key_prefix(prefix), params, existing_keys)
  work_dir = Path(work_dir or tempfile.mkdtemp())

  parts = [
    (REPO_ROOT / "common/nextflow_helpers/labels_denbi.config").read_text(),
    (REPO_ROOT / "src/config/lamin_denbi.config").read_text(),
    f"lamin {{ instance = '{instance}' }}\n",
  ]
  if large:
    parts.append((REPO_ROOT / "src/config/large_datasets.config").read_text())
  config = work_dir / "nextflow.config"
  config.write_text("\n".join(parts))

  params_file = work_dir / "params.yaml"
  params_file.write_text(yaml.safe_dump({**params, "publish_dir": f"lamin://{instance}?prefix={key_prefix(prefix)}"}, sort_keys=False))

  command = [
    "tw", "launch", REPOSITORY,
    "--revision", revision,
    *(["--commit-id", commit] if commit else ["--pull-latest"]),
    "--main-script", f"target/nextflow/workflows/{workflow}/main.nf",
    "--workspace", "53907369739130",
    "--compute-env", "denbi_bibigrid_cpu",
    "--params-file", str(params_file),
    "--config", str(config),
    "--labels", labels or f"{workflow.split('/')[-1]},dataset_build",
    "--workspace-secrets", "LAMIN_BOT_API_KEY",
  ]

  ids = ", ".join(entry["id"] for entry in params.get("param_list", []))
  target = f"lamin://{instance}?prefix={key_prefix(prefix)}{' (large)' if large else ''}"
  print(f"{workflow}@{revision}:{commit or 'latest'} -> {target}: {ids}")
  print(f"  config: {config}\n  params: {params_file}")
  if dry_run:
    print("  " + params_file.read_text().replace("\n", "\n  ").rstrip())
  else:
    subprocess.run(command, check=True)
  return Launch(config=config, params=params_file, command=command)


def select(datasets, ids):
  """The datasets with the given ids, or all of them if `ids` is None."""
  if ids is None:
    return datasets
  known = {dataset["id"] for dataset in datasets}
  unknown = [id for id in ids if id not in known]
  if unknown:
    raise ValueError(f"Unknown dataset ids: {', '.join(unknown)}")
  return [dataset for dataset in datasets if dataset["id"] in ids]


def params_of(dataset):
  """The workflow parameters of a dataset, without the `large` flag."""
  return {k: v for k, v in dataset.items() if k != "large"}


def launch_params(workflow, dataset, shared):
  """The parameters of one launch of `dataset`. A load workflow also gets the metadata of the audit file of the
  dataset, which must not set what the launch script sets."""
  entry = params_of(dataset)
  if LOAD_WORKFLOW.fullmatch(workflow):
    metadata = audit.read(dataset["id"])
    both = sorted(set(metadata) & (set(entry) | set(shared)))
    if both:
      raise ValueError(
        f"Dataset '{dataset['id']}' sets {', '.join(both)} both in the launch script and in its audit file; "
        "keep each in one place"
      )
    entry |= metadata
  return {"param_list": [entry], **shared}


def make_parser(description):
  parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
  parser.add_argument("--ids", type=lambda value: value.split(","), help="comma-separated dataset ids to launch (default: all)")
  parser.add_argument("--instance", help=f"Lamin instance to publish to (default: $LAMIN_INSTANCE or {DEFAULT_INSTANCE})")
  parser.add_argument(
    "--revision", help=f"branch or tag to build (default: {DEV_REVISION}); production needs a release tag, e.g. v0.2.0",
  )
  parser.add_argument("--commit", help="SHA of the commit of that branch to build (default: the latest); not for production")
  parser.add_argument(
    "--allow-existing", action="store_true",
    help="publish to production even if it has these datasets; nf-lamin#78 overwrites their files if they changed",
  )
  parser.add_argument("--dry-run", action="store_true", help="write the config and params, but don't launch")
  return parser


def parse_args(description):
  return make_parser(description).parse_args()


def launch_datasets(workflow, datasets, shared, prefix, args):
  """Launch each selected dataset as a run of its own, the large ones with more memory and time.

  nf-lamin records a Nextflow run as one LaminDB run, with every artifact the run read as
  its input, so a run with several datasets would link each output to all of their inputs.
  Every audit file is read before the first launch, so a bad one launches nothing.
  """
  selected = select(datasets, args.ids)
  params, errors = [], []
  for dataset in selected:
    try:
      params.append(launch_params(workflow, dataset, shared))
    except ValueError as error:
      errors.append(str(error))
  if errors:
    raise ValueError("\n".join(errors))
  for dataset, dataset_params in zip(selected, params):
    launch(
      workflow,
      dataset_params,
      prefix,
      large=dataset.get("large", False),
      instance=args.instance,
      revision=args.revision,
      commit=args.commit,
      allow_existing=args.allow_existing,
      dry_run=args.dry_run,
    )
