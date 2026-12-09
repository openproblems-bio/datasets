"""Check the "Spatial datasets" section of README.md against the spatial launch scripts.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
import process_datasets  # noqa: E402

README = Path(__file__).parent.parent / "README.md"
# every spatial load script, by file name
SCRIPTS = {
  f"{module.__name__}.py": module
  for module in process_datasets.LOAD_SCRIPTS if process_datasets.workflow_of(module).startswith("spatial/")
}


def tables():
  """The datasets that the table of each launch script lists, by the file name of the script."""
  section = README.read_text().split("\n## Spatial datasets\n")[1].split("\n## ")[0]
  result = {}
  for part in section.split("\n### ")[1:]:
    script = part.splitlines()[0].strip("`")
    rows = [line.strip("|").split("|")[0].strip().strip("`") for line in part.splitlines() if line.startswith("| `")]
    assert len(rows) == len(set(rows)), f"the table of {script} lists a dataset twice"
    result[script] = rows
  return result


def test_every_spatial_script_has_a_table():
  assert set(SCRIPTS) <= set(tables())


def test_ids_are_unique():
  ids = [id for rows in tables().values() for id in rows]
  assert len(ids) == len(set(ids))


@pytest.mark.parametrize("script", sorted(tables()))
def test_table_lists_the_datasets_of_its_script(script):
  if script not in SCRIPTS:
    pytest.skip(f"{script} is not there")
  assert tables()[script] == [dataset["id"] for dataset in SCRIPTS[script].DATASETS]
