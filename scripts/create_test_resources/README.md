# Test resources

Each script in this directory creates one set of test resources: it runs a workflow of this repository on a small subset of a dataset and stores the outputs in the public LaminDB instance [`openproblems-bio/openproblems-staging`](https://lamin.ai/openproblems-bio/openproblems-staging), as one artifact per file grouped in a collection.

| Script | Collection |
|---|---|
| `cxg_immune_cell_atlas.py` | `resources_test/datasets/cxg_immune_cell_atlas` |
| `cxg_mouse_pancreas_atlas.py` | `resources_test/datasets/cxg_mouse_pancreas_atlas` |
| `mouse_brain_coronal.py` | `resources_test/datasets/mouse_brain_coronal` |
| `mouse_brain_xenium.py` | `resources_test/datasets/mouse_brain_xenium` |
| `neurips2021_bmmc.py` | `resources_test/datasets/openproblems_neurips2021` |
| `neurips2022_pbmc.py` | `resources_test/datasets/openproblems_neurips2022` |
| `openproblems_op3.py` | `resources_test/datasets/openproblems_op3` |
| `slidetags_human_cortex.py` | `resources_test/datasets/slidetags_human_cortex` |
| `vannan2025_lung_xenium.py` | `resources_test/datasets/vannan2025_lung_xenium` |

The spatial test resources (`mouse_brain_coronal.py`, `mouse_brain_xenium.py`, `slidetags_human_cortex.py`, `vannan2025_lung_xenium.py`) are a crop of one dataset of a spatial launch script in [`scripts/create_resources`](../create_resources/README.md#spatial-datasets), loaded with the same `spatial/load_*` workflow and processed with `spatial/process_spatial`, as a raw and a processed SpatialData store. Each runs under the id of its full dataset, so that it reads the audit file of that dataset; the collection keeps the name of the test resource.

Each script passes the metadata of the full dataset its test resource is cut from (licence, source identifiers, how it was measured, who made each item and how) to the load workflow: it reads the audit file of that dataset with [`audit.read()`](../create_resources/helpers/audit.py), see "Audit files" in [`scripts/create_resources/README.md`](../create_resources/README.md). The name, summary and description of the test resource stay in the script. A script stops before it runs a workflow when an audit file is missing or has problems, or when it sets a key that the audit file sets too.

| Script | Audit files |
|---|---|
| `cxg_immune_cell_atlas.py` | `cellxgene_census/immune_cell_atlas` |
| `cxg_mouse_pancreas_atlas.py` | `cellxgene_census/mouse_pancreas_atlas` |
| `mouse_brain_xenium.py` | `tenx_xenium/xenium/mouse_brain_rep1` |
| `neurips2021_bmmc.py` | `openproblems_neurips2021/bmmc_cite`, `openproblems_neurips2021/bmmc_multiome` |
| `neurips2022_pbmc.py` | `openproblems_neurips2022/pbmc_cite`, `openproblems_neurips2022/pbmc_multiome` |
| `openproblems_op3.py` | `openproblems_op3` |
| `vannan2025_lung_xenium.py` | `vannan2025/xenium/human_lung_vuhd116a` |

The source files of `neurips2022_pbmc.py` are not public. They are stored in the private instance [`openproblems-bio/private`](https://lamin.ai/openproblems-bio/private), and `helpers.fetch_private()` records them in the parameters of the run rather than as its inputs, so that their records are not copied into the public instance.

## Running a script

You need Docker, Nextflow, the components built with `viash ns build --setup cachedbuild`, and write access to `openproblems-bio/openproblems-staging`. The `.lamin` directory in the root of this repository connects it to that instance, so run the scripts from there. Each script lists its dependencies, so `uv` installs them:

```bash
uv run --python 3.13 scripts/create_test_resources/cxg_mouse_pancreas_atlas.py
```

`--python 3.13` because h5py has no wheels for newer versions yet.

This tracks the run in LaminDB with the project `openproblems-bio/datasets` and links it to the script on GitHub if the script is committed and pushed.

`helpers.check_instance()` refuses to run unless the instance `.lamin` connects to is also the one `$LAMIN_INSTANCE` selects (default `openproblems-bio/openproblems-staging`). To store test resources in `openproblems-bio/openproblems`, point `.lamin/current_instance` at it and run with `LAMIN_INSTANCE=openproblems-bio/openproblems ALLOW_INSTANCE=1`.

The workflows are deterministic, so rerunning a script without changes returns the existing artifacts and collection. If the outputs change, the collection gets a new version; update its uid in `_viash.yaml` if this repository's own tests use it.

Each dataset artifact, the SpatialData stores included, is also annotated with what the OpenProblems website shows about a dataset, with [`scripts/lamin/annotate_artifacts.py`](../lamin/annotate_artifacts.py).

To store test resources in production (`openproblems-bio/openproblems`, with `LAMIN_INSTANCE=openproblems-bio/openproblems ALLOW_INSTANCE=1` and `.lamin/current_instance` pointing at it), run the script from a checkout of a release, such as the tag `v0.2.0`. A release branch has the workflows in `target/` with Docker images tagged with the version, so no `viash ns build` is needed and the images stay available. The script refuses to write to production from any other commit, or from a checkout with changes to tracked files.

## Building test resources locally

With `--local`, a script runs the same workflows, but writes nothing to LaminDB: it does not track the run or store a collection, and puts the files in `resources_test/common/` where `scripts/sync_resources.sh` puts that collection (the `dest` of its entry in `info.test_resources` of `_viash.yaml`, or `resources_test/common/<name>` for the collection `resources_test/datasets/<name>`). Like the sync, it first removes that directory; the other collections are left alone. This way the component tests can run on new test resources before they are stored:

```bash
uv run --python 3.13 scripts/create_test_resources/cxg_mouse_pancreas_atlas.py --local
```

On a workstation, `--max-memory 30.GB` caps the memory of every task at that size (Docker kills a task that uses more) and runs tasks one after another when together they would need more; without it, a script asks for as much as the largest source file needs, up to 100 GB.

This needs no Lamin login, except for `neurips2022_pbmc.py`, which still reads its source files from `openproblems-bio/private`. The next `scripts/sync_resources.sh` replaces the files again with those of the collections in `_viash.yaml`.

`helpers.py` holds the steps the scripts share, and `test_helpers.py` tests the ones that need neither LaminDB nor a workflow run:

```bash
uv run --no-project --python 3.13 --with-requirements requirements-test.txt pytest scripts/create_test_resources
```
