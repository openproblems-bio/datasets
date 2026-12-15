"""Tests for the parts of helpers.py that run no workflow and do not touch LaminDB.

    uv run -q --no-project --python 3.13 --with-requirements requirements-test.txt pytest scripts/create_test_resources
"""

import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import helpers  # noqa: E402

KEY = "resources_test/datasets/foo"


@pytest.fixture
def repo(tmp_path):
  """A repository whose _viash.yaml lists one collection, with another collection already synced."""
  config = {"info": {"test_resources": [{
    "path": "lamin://org/instance/collection/abc",
    "dest": "resources_test/common/bar_dest",
    "strip_prefix": "resources_test/datasets/bar/",
  }]}}
  (tmp_path / "_viash.yaml").write_text(yaml.safe_dump(config))
  other = tmp_path / "resources_test/common/other"
  other.mkdir(parents=True)
  (other / "keep.txt").write_text("other")
  return tmp_path


@pytest.fixture
def outputs(tmp_path):
  """Workflow outputs: a zarr-like directory, a nested one and a plain file."""
  output_dir = tmp_path / "outputs"
  (output_dir / "raw.anndata.zarr").mkdir(parents=True)
  (output_dir / "raw.anndata.zarr/zarr.json").write_text("{}")
  (output_dir / "sub/dataset.mudata.zarr/mod").mkdir(parents=True)
  (output_dir / "sub/dataset.mudata.zarr/mod/zarr.json").write_text("{}")
  (output_dir / "state.yaml").write_text("id: foo")
  (output_dir / "not_stored.txt").write_text("")
  return output_dir


def files_in(directory):
  return sorted(path.relative_to(directory).as_posix() for path in directory.rglob("*") if path.is_file())


def test_local_dest_from_viash_yaml(repo):
  assert helpers.local_dest("resources_test/datasets/bar", repo) == (repo / "resources_test/common/bar_dest")


def test_local_dest_default(repo):
  assert helpers.local_dest(KEY, repo) == (repo / "resources_test/common/foo")
  assert helpers.local_dest(f"{KEY}/nested", repo) == (repo / "resources_test/common/foo/nested")


@pytest.mark.parametrize("key", ["resources_test/foo", "resources_test/datasets/", "resources_test/datasets/../../x"])
def test_local_dest_rejects(repo, key):
  with pytest.raises(ValueError):
    helpers.local_dest(key, repo)


def test_local_dest_rejects_dest_outside(repo):
  config = {"info": {"test_resources": [{"path": "s3://x", "dest": "elsewhere", "strip_prefix": f"{KEY}/"}]}}
  (repo / "_viash.yaml").write_text(yaml.safe_dump(config))
  with pytest.raises(ValueError, match="not a directory in"):
    helpers.local_dest(KEY, repo)


def test_place_local_layout(repo, outputs):
  files = ["raw.anndata.zarr", "sub/dataset.mudata.zarr", "state.yaml"]
  dest = helpers.place_local(outputs, files, KEY, repo)
  assert dest == (repo / "resources_test/common/foo")
  # what sync_resources gives: each file at its key without the key of the collection
  assert files_in(dest) == ["raw.anndata.zarr/zarr.json", "state.yaml", "sub/dataset.mudata.zarr/mod/zarr.json"]
  # the outputs are copied, not moved
  assert (outputs / "raw.anndata.zarr/zarr.json").exists()


def test_place_local_replaces_only_its_collection(repo, outputs):
  dest = repo / "resources_test/common/foo"
  (dest / "old.anndata.zarr").mkdir(parents=True)
  (dest / "old.anndata.zarr/zarr.json").write_text("{}")
  helpers.place_local(outputs, ["state.yaml"], KEY, repo)
  assert files_in(dest) == ["state.yaml"]
  assert (repo / "resources_test/common/other/keep.txt").read_text() == "other"


def test_place_local_replaces_symlink(repo, outputs, tmp_path):
  target = tmp_path / "somewhere"
  target.mkdir()
  (target / "keep.txt").write_text("")
  (repo / "resources_test/common/foo").symlink_to(target)
  dest = helpers.place_local(outputs, ["state.yaml"], KEY, repo)
  assert not dest.is_symlink()
  assert files_in(dest) == ["state.yaml"]
  assert (target / "keep.txt").exists()


def test_place_local_missing_file_changes_nothing(repo, outputs):
  dest = repo / "resources_test/common/foo"
  dest.mkdir(parents=True)
  (dest / "old.txt").write_text("")
  with pytest.raises(FileNotFoundError, match="missing.zarr"):
    helpers.place_local(outputs, ["state.yaml", "missing.zarr"], KEY, repo)
  assert files_in(dest) == ["old.txt"]


def test_store_local_does_not_need_lamindb(repo, outputs, monkeypatch):
  monkeypatch.setattr(helpers, "local", True)
  monkeypatch.setitem(sys.modules, "lamindb", None)
  monkeypatch.setattr(helpers, "place_local", lambda *args: ("placed", args))
  assert helpers.store(outputs, ["state.yaml"], KEY, "description")[0] == "placed"


def test_start_local_does_not_need_lamindb(monkeypatch):
  monkeypatch.setitem(sys.modules, "lamindb", None)
  monkeypatch.setattr(helpers, "local", False)
  helpers.start(helpers.parse_args("", ["--local"]), "uid", __file__)
  assert helpers.local and not helpers.tracked
  helpers.finish()


def test_parse_args_default():
  assert not helpers.parse_args("", []).local


def test_with_metadata():
  assert helpers.with_metadata({"id": "a", "dataset_name": "A"}, {"dataset_license": "CC0-1.0"}) == {
    "id": "a", "dataset_name": "A", "dataset_license": "CC0-1.0",
  }


def test_with_metadata_rejects_keys_in_both():
  with pytest.raises(ValueError, match="dataset_url set both"):
    helpers.with_metadata({"id": "a", "dataset_url": "https://a"}, {"dataset_url": "https://b"})


@pytest.mark.parametrize("name", [
  "cxg_immune_cell_atlas", "cxg_mouse_pancreas_atlas", "openproblems_neurips2021", "openproblems_neurips2022",
  "openproblems_op3", "vannan2025_lung_xenium",
])
def test_local_dest_of_the_scripts(name):
  assert helpers.local_dest(f"resources_test/datasets/{name}") == helpers.REPO_ROOT / "resources_test/common" / name


def test_memory_config_unchanged_without_cap():
  assert helpers.memory_config() is None
  assert helpers.memory_config(highmem="64.GB") == "process {\n  withLabel: highmem { memory = 64.GB }\n}\n"


def test_memory_config_caps():
  config = helpers.memory_config(highmem="100.GB", lowmem="20.GB", max_memory="30.GB")
  assert config == (
    "process {\n"
    '  containerOptions = { task.memory ? "--memory-swap ${task.memory.toMega()}m" : "" }\n'
    "  withLabel: highmem { memory = 30.GB }\n  withLabel: lowmem { memory = 20.GB }\n}\n"
    "executor {\n  $local { memory = 30.GB }\n}\n"
  )
  assert "withLabel: highmem { memory = 30000.MB }" in helpers.memory_config(highmem="30000.MB", max_memory="30.GB")
  assert "withLabel: highmem { memory = 30.GB }" in helpers.memory_config(highmem="0.5 TB", max_memory="30.GB")


def test_memory_config_cap_only():
  config = helpers.memory_config(max_memory="30.GB")
  assert "--memory-swap" in config and config.endswith("executor {\n  $local { memory = 30.GB }\n}\n")


def test_parse_args_max_memory():
  assert helpers.parse_args("", ["--max-memory", "30.GB"]).max_memory == "30.GB"
  assert helpers.parse_args("", []).max_memory is None
  with pytest.raises(SystemExit):
    helpers.parse_args("", ["--max-memory", "thirty"])


def fake_git(head, branches, status=""):
  outputs = {"rev-parse": head, "branch": "\n".join(f"  {branch}" for branch in branches), "status": status}
  return lambda *args: outputs[args[0]]


def test_release_checkout_may_point_lamin_at_production(tmp_path):
  import subprocess

  def run(*args):
    return subprocess.run(["git", "-C", str(tmp_path), *args], capture_output=True, text=True, check=True).stdout.strip()

  run("init", "-q")
  (tmp_path / ".lamin").mkdir()
  (tmp_path / ".lamin/current_instance").write_text("openproblems-bio/openproblems-staging")
  (tmp_path / "script.py").write_text("")
  run("add", ".")
  run("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "init")
  run("update-ref", "refs/remotes/origin/release/0.2.x", "HEAD")
  (tmp_path / ".lamin/current_instance").write_text("openproblems-bio/openproblems")
  helpers.check_release_checkout(git=run)
  (tmp_path / "script.py").write_text("changed")
  with pytest.raises(RuntimeError, match="without changes"):
    helpers.check_release_checkout(git=run)


def test_release_checkout_accepted():
  helpers.check_release_checkout(git=fake_git("a" * 40, ["origin/release/0.2.x"]))


@pytest.mark.parametrize("branches", [["origin/main"], ["origin/build/main"], ["origin/release/0.2.x-rc"], []])
def test_release_checkout_needs_a_release_branch(branches):
  with pytest.raises(RuntimeError, match="release build"):
    helpers.check_release_checkout(git=fake_git("a" * 40, branches))


def test_release_checkout_needs_no_changes():
  with pytest.raises(RuntimeError, match="without changes"):
    helpers.check_release_checkout(git=fake_git("a" * 40, ["origin/release/0.2.x"], status=" M src/x.py"))
