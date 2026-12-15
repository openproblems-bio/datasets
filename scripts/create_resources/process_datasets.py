# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb[aws]==2.12.2", "pyyaml"]
# ///
"""Process the latest raw datasets of a modality in LaminDB on de.NBI.

Finds the latest version of every `datasets/<modality>/<id>/raw.{anndata,mudata,spatialdata}.zarr`
artifact in the instance and launches `process_<modality>` on them, reading each raw dataset by
its uid so LaminDB links the processed dataset to it. Datasets marked `large` in the load
scripts get more memory and time.

Run from the root of the repository, after the load runs have finished:

    uv run scripts/create_resources/process_datasets.py scrnaseq [--ids ...] [--dry-run]

and annotate the results once the runs have finished:

    uv run scripts/lamin/annotate_artifacts.py --instance openproblems-bio/openproblems-staging --key-prefix datasets/scrnaseq/
"""

import importlib
import re
from pathlib import Path

import helpers

DIRECTORY = Path(__file__).resolve().parent


def load_scripts():
  """The load scripts in this directory, as modules: those that launch the datasets of their `DATASETS`."""
  names = sorted(
    file.stem for file in DIRECTORY.glob("*.py")
    if file.name != Path(__file__).name and not file.name.startswith("test_")
    and "helpers.launch_datasets(" in file.read_text()
  )
  return [importlib.import_module(name) for name in names]


LOAD_SCRIPTS = load_scripts()
LAUNCH = re.compile(r'helpers\.launch_datasets\(\s*"([^"]+)"')


def workflow_of(module):
  """The workflow that a load script launches."""
  return LAUNCH.search(Path(module.__file__).read_text())[1]


LARGE_IDS = {dataset["id"] for module in LOAD_SCRIPTS for dataset in module.DATASETS if dataset.get("large")}

# the format of the datasets of each modality
FORMATS = {"scrnaseq": "anndata", "multimodal": "mudata", "spatial": "spatialdata"}

RAW_KEY = re.compile(
  rf"{helpers.KEY_ROOT}/(?P<modality>{'|'.join(FORMATS)})/(?P<id>.+)/raw\.(?P<format>{'|'.join(FORMATS.values())})\.zarr"
)


def raw_key_to_param(key, uid, instance):
  """The process parameters of the raw dataset artifact with this key and uid."""
  match = RAW_KEY.fullmatch(key)
  if match is None:
    raise ValueError(f"Not the key of a raw dataset: '{key}'")
  if match["format"] != FORMATS[match["modality"]]:
    raise ValueError(
      f"'{key}' is a raw {match['modality']} dataset in the {match['format']} format, "
      f"but {match['modality']} datasets are in the {FORMATS[match['modality']]} format"
    )
  return {
    "id": match["id"],
    "input": f"lamin://{instance}/artifact/{uid}",
    "output_dataset": f"$id/dataset.{match['format']}.zarr",
  }


def latest_raw_datasets(instance, modality):
  import lamindb as ln

  datasets = []
  for artifact in ln.Artifact.connect(instance).filter(key__startswith=f"{helpers.key_prefix(modality)}/", is_latest=True):
    # skip the processed datasets, but refuse a raw dataset in the format of another modality
    if RAW_KEY.fullmatch(artifact.key) is not None:
      datasets.append(raw_key_to_param(artifact.key, artifact.uid, instance))
  return sorted(datasets, key=lambda dataset: dataset["id"])


def main():
  parser = helpers.make_parser(__doc__)
  parser.add_argument("modality", choices=helpers.PREFIXES)
  args = parser.parse_args()

  instance = helpers.resolve_instance(args.instance)
  revision = helpers.check_revision(instance, args.revision)  # before querying the instance
  helpers.check_commit(instance, args.commit, revision)
  helpers.check_release_tag(instance, revision)
  datasets = [
    {**dataset, "large": dataset["id"] in LARGE_IDS}
    for dataset in latest_raw_datasets(instance, args.modality)
  ]
  if not datasets:
    raise SystemExit(f"No raw {args.modality} datasets in {instance}")
  helpers.launch_datasets(f"{args.modality}/process_{args.modality}", datasets, {}, args.modality, args)
  print(f"\nOnce the runs have finished:\n  uv run scripts/lamin/annotate_artifacts.py --instance {instance} --key-prefix {helpers.key_prefix(args.modality)}/")


if __name__ == "__main__":
  main()
