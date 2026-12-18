"""Tests for helpers/__init__.py, without launching anything.

    uv run --with pytest --with pyyaml pytest scripts/create_resources
"""

import re
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).parent.parent))  # the launch scripts
import helpers  # noqa: E402
from helpers import audit  # noqa: E402
import instances  # noqa: E402

DATASETS = [
  {"id": "a/small"},
  {"id": "a/big", "large": True},
  {"id": "b/small"},
]


def launch(tmp_path, **kwargs):
  args = {"workflow": "scrnaseq/load_cellxgene_census", "params": {"param_list": [{"id": "foo"}]}, "prefix": "scrnaseq"}
  return helpers.launch(**{**args, **kwargs}, dry_run=True, work_dir=tmp_path)


def test_config_order(tmp_path):
  config = launch(tmp_path).config.read_text()
  denbi = config.index("executor = 'slurm'")
  lamin = config.index("nf-lamin@")
  instance = config.index("instance = 'openproblems-bio/openproblems-staging'")
  assert denbi < lamin < instance
  assert "450.GB" not in config


def test_error_strategy(tmp_path):
  # retry when a task ran out of memory or its node went away (no or an odd exit code), and
  # let the other datasets finish when one fails, without ever ignoring a failure
  config = (helpers.REPO_ROOT / "src/config/lamin_denbi.config").read_text()
  strategy = next(line for line in config.splitlines() if line.strip().startswith("errorStrategy"))
  for condition in ["task.exitStatus in [137, 139]", "task.exitStatus == null", "task.exitStatus < 0", "task.exitStatus > 2100000000"]:
    assert condition in strategy
  assert "'finish'" in strategy
  assert "'ignore'" not in strategy and "'terminate'" not in strategy


def test_nf_lamin_pinned():
  # runs that start together install a new plugin version into the same shared folder on
  # /vol/scratch at once, and leave it broken
  config = (helpers.REPO_ROOT / "src/config/lamin_denbi.config").read_text()
  assert "id 'nf-lamin@1.0.1'" in config


def test_state_files_not_published():
  # Viash publishes a state yaml next to the outputs, which would end up in the instance's
  # storage without being registered
  config = (helpers.REPO_ROOT / "src/config/lamin_denbi.config").read_text()
  assert "withName: 'publishStatesProc' { publishDir = [enabled: false] }" in config


def test_dataset_stores_published():
  # nf-lamin registers a published file only if an include rule matches its whole path; the
  # name of the store is what makes LaminDB record it as an AnnData, MuData or SpatialData
  config = (helpers.REPO_ROOT / "src/config/lamin_denbi.config").read_text()
  rules = re.findall(r"type = 'include'; pattern = '([^']+)'", config)
  patterns = [re.compile(pattern.replace("\\\\", "\\")) for pattern in rules]
  for modality, format in [("scrnaseq", "anndata"), ("multimodal", "mudata"), ("spatial", "spatialdata")]:
    for file in ["raw", "dataset"]:
      path = f"results/{modality}/source/foo/{file}.{format}.zarr"
      assert sum(bool(pattern.fullmatch(path)) for pattern in patterns) == 1, path
  for path in ["results/spatial/source/foo/raw.spatialdata.zarr/zarr.json", "results/foo.state.yaml"]:
    assert not any(pattern.fullmatch(path) for pattern in patterns), path


def test_large_config(tmp_path):
  config = launch(tmp_path, large=True).config.read_text()
  assert config.index("instance = 'openproblems-bio/openproblems-staging'") < config.index("450.GB")


def test_params_publish_to_lamin(tmp_path):
  params = yaml.safe_load(launch(tmp_path, params={"param_list": [{"id": "foo"}], "publish_dir": "s3://elsewhere"}).params.read_text())
  assert params["publish_dir"] == "lamin://openproblems-bio/openproblems-staging?prefix=datasets/scrnaseq"
  assert params["param_list"] == [{"id": "foo"}]


def test_tw_command(tmp_path):
  result = launch(tmp_path)
  command = result.command
  assert command[:3] == ["tw", "launch", "https://github.com/openproblems-bio/datasets.git"]
  assert command[command.index("--main-script") + 1] == "target/nextflow/workflows/scrnaseq/load_cellxgene_census/main.nf"
  assert command[command.index("--compute-env") + 1] == "denbi_bibigrid_cpu"
  assert command[command.index("--revision") + 1] == "build/main"
  assert command[command.index("--workspace-secrets") + 1] == "LAMIN_BOT_API_KEY"
  assert command[command.index("--params-file") + 1] == str(result.params)
  assert command[command.index("--config") + 1] == str(result.config)


def test_other_instance_refused(tmp_path, monkeypatch):
  monkeypatch.delenv("ALLOW_INSTANCE", raising=False)
  with pytest.raises(ValueError, match="ALLOW_INSTANCE"):
    launch(tmp_path, instance="openproblems/data")


def test_other_instance_allowed(tmp_path, monkeypatch):
  monkeypatch.setenv("ALLOW_INSTANCE", "1")
  params = yaml.safe_load(launch(tmp_path, instance="openproblems/data", prefix="multimodal").params.read_text())
  assert params["publish_dir"] == "lamin://openproblems/data?prefix=datasets/multimodal"


def test_spatial_prefix(tmp_path):
  params = yaml.safe_load(launch(tmp_path, workflow="spatial/load_tenx_xenium", prefix="spatial").params.read_text())
  assert params["publish_dir"] == "lamin://openproblems-bio/openproblems-staging?prefix=datasets/spatial"


@pytest.mark.parametrize("workflow,load", [
  ("spatial/load_tenx_xenium", True),
  ("spatial/load_vannan2025_xenium", True),
  ("scrnaseq/load_cellxgene_census", True),
  ("spatial/process_spatial", False),
  ("scrnaseq/process_scrnaseq", False),
])
def test_audits_for_load_workflows(monkeypatch, workflow, load):
  fake_audits(monkeypatch, {"a/small": {"dataset_license": "MIT"}})
  entry = helpers.launch_params(workflow, {"id": "a/small"}, {})["param_list"][0]
  assert ("dataset_license" in entry) == load


def test_unknown_prefix_refused(tmp_path):
  with pytest.raises(ValueError, match="prefix"):
    launch(tmp_path, prefix="proteomics")


def test_select_by_id():
  assert helpers.select(DATASETS, None) == DATASETS
  assert helpers.select(DATASETS, ["a/big"]) == [{"id": "a/big", "large": True}]
  with pytest.raises(ValueError, match="c/missing"):
    helpers.select(DATASETS, ["a/big", "c/missing"])


def fake_audits(monkeypatch, audits=None):
  """Read the metadata of each dataset from `audits`, by id, rather than from the audit files."""
  def read(dataset_id):
    if audits is None or dataset_id not in audits:
      raise ValueError(f"Dataset '{dataset_id}' has no audit file")
    return dict(audits[dataset_id])
  monkeypatch.setattr(audit, "read", read)


AUDITS = {"a/small": {"dataset_url": "https://a"}, "a/big": {"dataset_url": "https://b"}, "b/small": {}}


def test_one_run_per_dataset(monkeypatch):
  fake_audits(monkeypatch, AUDITS)
  launched = []
  monkeypatch.setattr(helpers, "launch", lambda workflow, params, prefix, **kwargs: launched.append((params, kwargs["large"])))
  args = helpers.make_parser("test").parse_args(["--dry-run"])
  helpers.launch_datasets("scrnaseq/load_cellxgene_census", DATASETS, {"shared": 1}, "scrnaseq", args)
  assert launched == [
    ({"param_list": [{"id": "a/small", "dataset_url": "https://a"}], "shared": 1}, False),
    ({"param_list": [{"id": "a/big", "dataset_url": "https://b"}], "shared": 1}, True),
    ({"param_list": [{"id": "b/small"}], "shared": 1}, False),
  ]


def test_launch_params_merge_the_audit(monkeypatch):
  fake_audits(monkeypatch, {"a/small": {"dataset_license": "CC-BY-4.0", "dataset_reference": ["10.1/x"]}})
  dataset = {"id": "a/small", "dataset_name": "A", "large": True}
  assert helpers.launch_params("scrnaseq/load_cellxgene_census", dataset, {"output_raw": "$id/raw"}) == {
    "param_list": [
      {"id": "a/small", "dataset_name": "A", "dataset_license": "CC-BY-4.0", "dataset_reference": ["10.1/x"]},
    ],
    "output_raw": "$id/raw",
  }


@pytest.mark.parametrize("dataset,shared", [
  ({"id": "a/small", "dataset_license": "MIT"}, {}),
  ({"id": "a/small"}, {"dataset_license": "MIT"}),
])
def test_launch_params_refuse_a_key_in_both(monkeypatch, dataset, shared):
  fake_audits(monkeypatch, {"a/small": {"dataset_license": "CC-BY-4.0", "dataset_url": "https://a"}})
  with pytest.raises(ValueError, match="'a/small' sets dataset_license both in the launch script and in its audit"):
    helpers.launch_params("multimodal/load_openproblems_neurips2021_bmmc", dataset, shared)


def test_process_params_without_audit(monkeypatch):
  fake_audits(monkeypatch)
  dataset = {"id": "a/small", "input": "lamin://x/artifact/a", "large": False}
  assert helpers.launch_params("scrnaseq/process_scrnaseq", dataset, {}) == {
    "param_list": [{"id": "a/small", "input": "lamin://x/artifact/a"}],
  }


def test_bad_audit_launches_nothing(monkeypatch):
  fake_audits(monkeypatch, {"a/big": {}})
  launched = []
  monkeypatch.setattr(helpers, "launch", lambda *args, **kwargs: launched.append(args))
  args = helpers.make_parser("test").parse_args(["--dry-run"])
  with pytest.raises(ValueError) as error:
    helpers.launch_datasets("scrnaseq/load_cellxgene_census", DATASETS, {}, "scrnaseq", args)
  assert "'a/small' has no audit file" in str(error.value) and "'b/small' has no audit file" in str(error.value)
  assert launched == []


def test_dry_run_shows_the_merged_params(tmp_path, monkeypatch, capsys):
  fake_audits(monkeypatch, {"a/small": {"dataset_license": "CC-BY-4.0"}})
  monkeypatch.setattr(helpers.tempfile, "mkdtemp", lambda: str(tmp_path))
  args = helpers.make_parser("test").parse_args(["--dry-run", "--ids", "a/small"])
  helpers.launch_datasets("scrnaseq/load_cellxgene_census", DATASETS, {"output_raw": "$id/raw"}, "scrnaseq", args)
  out = capsys.readouterr().out
  assert "dataset_license: CC-BY-4.0" in out and "output_raw: $id/raw" in out
  params = yaml.safe_load((tmp_path / "params.yaml").read_text())
  assert params["param_list"] == [{"id": "a/small", "dataset_license": "CC-BY-4.0"}]


SHA = "0123456789abcdef0123456789abcdef01234567"
LOAD = {"param_list": [{"id": "foo"}], "output_raw": "$id/raw.anndata.zarr"}
PROCESS = {"param_list": [{"id": "foo", "input": "lamin://x/artifact/a", "output_dataset": "$id/dataset.anndata.zarr"}]}
EXISTING = ["datasets/scrnaseq/foo/raw.anndata.zarr", "datasets/scrnaseq/foo/raw.anndata.zarr/obs"]


def launch_production(tmp_path, monkeypatch, existing=(), **kwargs):
  """A dry-run launch to production, with a fake `existing_keys` that records its calls."""
  monkeypatch.setenv("ALLOW_INSTANCE", "1")
  calls = []

  def existing_keys(instance, key_prefixes):
    calls.append((instance, key_prefixes))
    return [key for key in existing if key.startswith(tuple(key_prefixes))]

  kwargs = {"instance": helpers.PRODUCTION, "revision": "v0.2.0", "params": LOAD, "tag_refs": LIGHTWEIGHT, **kwargs}
  return launch(tmp_path, existing_keys=existing_keys, **kwargs), calls


def LIGHTWEIGHT(tag):
  return [f"{SHA}\trefs/tags/{tag}"]


def ANNOTATED(tag):
  return [f"{'1' * 40}\trefs/tags/{tag}", f"{SHA}\trefs/tags/{tag}^{{}}"]


def test_production_refuses_annotated_tag(tmp_path, monkeypatch):
  # Nextflow would launch the commit without a revision name, so nf-lamin would not register the run
  with pytest.raises(ValueError, match=r"annotated.*git update-ref refs/tags/v0.2.0 v0.2.0\^\{commit\}"):
    launch_production(tmp_path, monkeypatch, tag_refs=ANNOTATED)


def test_production_refuses_missing_tag(tmp_path, monkeypatch):
  with pytest.raises(ValueError, match="'v0.2.0' is not on"):
    launch_production(tmp_path, monkeypatch, tag_refs=lambda tag: [])


def test_staging_does_not_look_up_tags(tmp_path, monkeypatch):
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)

  def tag_refs(tag):
    raise AssertionError("staging launches don't look up tags")

  launch(tmp_path, revision="v0.2.0", tag_refs=tag_refs)


def test_resolve_instance_guarded(monkeypatch):
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)
  monkeypatch.delenv("ALLOW_INSTANCE", raising=False)
  assert helpers.resolve_instance() == helpers.DEFAULT_INSTANCE == "openproblems-bio/openproblems-staging"
  monkeypatch.setenv("LAMIN_INSTANCE", helpers.PRODUCTION)
  with pytest.raises(ValueError, match="ALLOW_INSTANCE"):
    helpers.resolve_instance()
  monkeypatch.setenv("ALLOW_INSTANCE", "1")
  assert helpers.resolve_instance() == helpers.PRODUCTION


def test_check_connected(monkeypatch):
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)
  monkeypatch.delenv("ALLOW_INSTANCE", raising=False)
  assert instances.check_connected(instances.STAGING) == instances.STAGING
  # the dev-dir points at production, but nothing asked for it
  with pytest.raises(RuntimeError, match=f"LAMIN_INSTANCE={instances.PRODUCTION} ALLOW_INSTANCE=1"):
    instances.check_connected(instances.PRODUCTION)
  # asked for production, but the dev-dir points at staging
  monkeypatch.setenv("LAMIN_INSTANCE", instances.PRODUCTION)
  monkeypatch.setenv("ALLOW_INSTANCE", "1")
  assert instances.check_connected(instances.PRODUCTION) == instances.PRODUCTION
  with pytest.raises(RuntimeError, match=r"Point \.lamin/current_instance at 'openproblems-bio/openproblems'"):
    instances.check_connected(instances.STAGING)


@pytest.mark.parametrize("commit", [SHA, "build/main", SHA[:12]])
def test_production_refuses_commit(tmp_path, monkeypatch, commit):
  # nf-lamin would take the 40-character SHA as the version of the transform, which LaminDB caps at 30
  with pytest.raises(ValueError, match="takes no --commit"):
    launch_production(tmp_path, monkeypatch, commit=commit)


@pytest.mark.parametrize("revision", [None, "build/main", "main", "release/0.2.x", "v0.2", "v0.2.0-rc", "0.2.0"])
def test_production_needs_release_tag(tmp_path, monkeypatch, revision):
  with pytest.raises(ValueError, match="needs --revision with the tag of a release"):
    launch_production(tmp_path, monkeypatch, revision=revision)


@pytest.mark.parametrize("commit", ["build/main", SHA[:12], SHA.upper()])
def test_staging_commit_needs_full_sha(tmp_path, monkeypatch, commit):
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)
  with pytest.raises(ValueError, match="full 40-character"):
    launch(tmp_path, commit=commit)


def test_staging_builds_any_branch(tmp_path):
  command = launch(tmp_path, revision="release/0.2.x").command
  assert command[command.index("--revision") + 1] == "release/0.2.x"


def test_output_keys():
  params = {
    "param_list": [{"id": "a/x"}, {"id": "b", "output_raw": "other/$id.zarr"}],
    "output_raw": "$id/raw.mudata.zarr",
    "output_compression": None,
    "dataset_name": "not/an/output",
  }
  assert helpers.output_keys(helpers.key_prefix("multimodal"), params) == ["datasets/multimodal/a/x/raw.mudata.zarr", "datasets/multimodal/other/b.zarr"]
  with pytest.raises(ValueError, match="no output"):
    helpers.output_keys("scrnaseq", {"param_list": [{"id": "a"}]})


def test_production_load_refused_when_raw_exists(tmp_path, monkeypatch):
  with pytest.raises(ValueError, match="nf-lamin#78") as error:
    launch_production(tmp_path, monkeypatch, existing=EXISTING)
  assert all(key in str(error.value) for key in EXISTING)


def test_production_process_proceeds_when_only_raw_exists(tmp_path, monkeypatch):
  _, calls = launch_production(tmp_path, monkeypatch, existing=EXISTING, params=PROCESS)
  assert calls == [(helpers.PRODUCTION, ["datasets/scrnaseq/foo/dataset.anndata.zarr"])]


def test_production_process_refused_when_dataset_exists(tmp_path, monkeypatch):
  existing = [*EXISTING, "datasets/scrnaseq/foo/dataset.anndata.zarr"]
  with pytest.raises(ValueError, match="datasets/scrnaseq/foo/dataset.anndata.zarr") as error:
    launch_production(tmp_path, monkeypatch, existing=existing, params=PROCESS)
  assert "raw.anndata.zarr" not in str(error.value)


def test_production_needs_output_keys(tmp_path, monkeypatch):
  with pytest.raises(ValueError, match="no output"):
    launch_production(tmp_path, monkeypatch, params={"param_list": [{"id": "foo"}]})


def test_production_checks_every_dataset(tmp_path, monkeypatch):
  params = {**LOAD, "param_list": [{"id": "foo"}, {"id": "cellxgene_census/dkd"}]}
  _, calls = launch_production(tmp_path, monkeypatch, params=params, prefix="multimodal")
  keys = ["datasets/multimodal/foo/raw.anndata.zarr", "datasets/multimodal/cellxgene_census/dkd/raw.anndata.zarr"]
  assert calls == [(helpers.PRODUCTION, keys)]


@pytest.mark.parametrize("existing,allow_existing", [((), False), (EXISTING, True)])
def test_production_dry_run(tmp_path, monkeypatch, existing, allow_existing):
  result, calls = launch_production(tmp_path, monkeypatch, existing=existing, allow_existing=allow_existing)
  assert len(calls) == (0 if allow_existing else 1)
  command = result.command
  assert command[command.index("--revision") + 1] == "v0.2.0"
  assert "--pull-latest" in command and "--commit-id" not in command
  assert "instance = 'openproblems-bio/openproblems'" in result.config.read_text()


def test_staging_stays_offline(tmp_path, monkeypatch):
  monkeypatch.delenv("LAMIN_INSTANCE", raising=False)

  def existing_keys(instance, key_prefixes):
    raise AssertionError("staging launches don't look up existing keys")

  command = launch(tmp_path, existing_keys=existing_keys).command
  assert command[command.index("--revision") + 1] == "build/main"
  assert "--pull-latest" in command and "--commit-id" not in command
  command = launch(tmp_path, existing_keys=existing_keys, commit=SHA).command
  assert command[command.index("--commit-id") + 1] == SHA and "--pull-latest" not in command


def test_options_passed_through(monkeypatch):
  fake_audits(monkeypatch, AUDITS)
  launched = []
  monkeypatch.setattr(helpers, "launch", lambda workflow, params, prefix, **kwargs: launched.append(kwargs))
  args = helpers.make_parser("test").parse_args(
    ["--revision", "release/0.2.x", "--commit", SHA, "--allow-existing", "--ids", "a/small"]
  )
  helpers.launch_datasets("scrnaseq/load_cellxgene_census", DATASETS, {}, "scrnaseq", args)
  assert launched[0]["revision"] == "release/0.2.x"
  assert launched[0]["commit"] == SHA and launched[0]["allow_existing"] is True
