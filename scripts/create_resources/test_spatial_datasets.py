"""Check the "Spatial datasets" section of README.md against the spatial launch scripts.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import allen_brain_cell_atlas_merfish  # noqa: E402
import tenx_visium  # noqa: E402
import tenx_xenium  # noqa: E402
import zenodo  # noqa: E402
import zenodo_slidetags  # noqa: E402

README = Path(__file__).parent / "README.md"
MODULES = [tenx_visium, tenx_xenium, zenodo_slidetags, zenodo, allen_brain_cell_atlas_merfish]


def section():
  return README.read_text().split("\n## Spatial datasets\n")[1].split("\n## ")[0]


def table():
  """The rows of the table as {id: level}."""
  rows = {}
  for line in section().splitlines():
    if line.startswith("| `"):
      cells = [cell.strip() for cell in line.strip("|").split("|")]
      id = cells[0].strip("`")
      assert id not in rows, f"{id} is in the table twice"
      rows[id] = cells[-1]
  return rows


def test_table_lists_the_datasets_of_the_launch_scripts():
  ids = [dataset["id"] for module in MODULES for dataset in module.DATASETS]
  assert len(ids) == len(set(ids))
  assert sorted(table()) == sorted(ids)


def test_minimal_list_is_the_minimal_rows_of_the_table():
  listed = [line.removeprefix("- `").split("`")[0] for line in section().splitlines() if line.startswith("- `")]
  assert sorted(listed) == sorted(id for id, level in table().items() if level == "minimal")
