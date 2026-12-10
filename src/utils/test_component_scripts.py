"""The script of every component is small enough to be embedded in its Nextflow module.

Viash embeds the script of a component in the generated `main.nf` as one string, from which Nextflow builds the source
of the process and compiles it. A string constant of the JVM holds at most 65,535 bytes, and Viash adds up to about 14
kB around the script: the defaults of the arguments and the code that reads them and the meta variables, more for a
component with more arguments (13.3 kB for `loaders/spatial/zenodo`, 10.5 kB for `allen_brain_cell_atlas_merfish`,
whose script of 54,044 bytes stopped its workflow). A script that is too large does not show up in `viash test`, which
uses the executable runner, but stops the Nextflow workflow before its first task with `UTF8 string too large`.
"""

from pathlib import Path

import pytest
import yaml

SRC = Path(__file__).resolve().parents[1]
ROOT = SRC.parent
# the largest script, in bytes, that leaves room for what Viash adds around it
LIMIT = 45_000
CONFIGS = sorted(SRC.glob("**/config.vsh.yaml"))


def _scripts(config):
  """The script resources of the component of `config`: those whose type ends in `_script`."""
  with open(config) as f:
    resources = (yaml.safe_load(f) or {}).get("resources") or []
  return [
    (ROOT / resource["path"].lstrip("/")) if resource["path"].startswith("/") else config.parent / resource["path"]
    for resource in resources
    if str(resource.get("type", "")).endswith("_script")
  ]


def test_components_are_found():
  assert len(CONFIGS) > 10
  assert all(len(_scripts(config)) == 1 for config in CONFIGS), [
    str(config.relative_to(ROOT)) for config in CONFIGS if len(_scripts(config)) != 1
  ]


@pytest.mark.parametrize("config", CONFIGS, ids=[str(config.parent.relative_to(SRC)) for config in CONFIGS])
def test_script_fits_in_the_nextflow_module(config):
  for script in _scripts(config):
    size = script.stat().st_size
    assert size <= LIMIT, (
      f"{script.relative_to(ROOT)} has {size:,} bytes, more than {LIMIT:,}. Viash embeds the script of a component in "
      "its Nextflow module as one string, and a JVM string constant holds at most 65,535 bytes, of which Viash takes "
      "up to about 14 kB around the script: the workflow would fail to compile with 'UTF8 string too large', which "
      "`viash test` does not show. Move functions of the script to a module next to it, list that module under "
      "`resources` (and `test_resources`, when the test imports it) of the config, and import it in the script."
    )
