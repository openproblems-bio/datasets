import sys
import anndata as ad
import mudata as md
import scanpy as sc
import numpy as np

### VIASH START
par = {
    "input": "resources_test/common/scicar_cell_lines/temp_mod1_full.anndata.zarr",
    "input_mod2": "resources_test/common/scicar_cell_lines/temp_mod2_full.anndata.zarr",
    "n_obs": 600,
    "n_vars": 1500,
    "keep_cell_type_categories": None,
    "keep_batch_categories": None,
    "keep_features": None,
    "even": False,
    "output": "subsample_mod1.zarr",
    "output_mod2": "subsample_mod2.zarr",
    "seed": 123
}
meta = {
    "resources_dir": "src/utils"
}
### VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
from mudata_utils import is_mudata

print(f">> Setting seed to {par['seed']}", flush=True)
rng = np.random.default_rng(par["seed"])


def select_cells(obs, n_obs):
    """Positions of the cells to keep, after the `keep_*` filters, optionally evenly across batches."""
    obs_filt = np.ones(dtype=np.bool_, shape=len(obs))

    # subset by cell_type
    if par.get("keep_cell_type_categories"):
        print(f">> Selecting cell_type_categories {par['keep_cell_type_categories']}")
        obs_filt = obs_filt & obs["cell_type"].isin(par["keep_cell_type_categories"])

    # subset by batch
    if par.get("keep_batch_categories"):
        print(f">> Selecting batch_categories {par['keep_batch_categories']}")
        obs_filt = obs_filt & obs["batch"].isin(par["keep_batch_categories"])

    # don't draw more cells than are left after filtering
    n_obs = min(n_obs, int(obs_filt.sum()))

    # subsample evenly across batches or not
    if par.get("even"):
        obs_evenly = "batch"
        choice_ix = np.where(obs_filt)[0]
        choice_batch = obs.iloc[choice_ix][obs_evenly]
        names, counts = np.unique(choice_batch, return_counts=True)
        probs = dict(zip(names, 1 / counts / len(names)))

        choice_probs = [ probs[batch] for batch in choice_batch ]
        return rng.choice(choice_ix, size=n_obs, replace=False, p=choice_probs)
    return rng.choice(np.where(obs_filt)[0], n_obs, replace=False)


def subsample_mudata():
    """Subsample the cells of a MuData store once, and the features of each modality separately."""
    mdata = md.read_zarr(par["input"])
    names = list(mdata.mod)
    for name in names:
        if not mdata[name].obs_names.equals(mdata.obs_names):
            raise ValueError(f"Modalities have different cells: '{name}' and the global obs")

    print(">> Subsampling the observations", flush=True)
    obs_index = select_cells(mdata.obs, min(par["n_obs"], mdata.n_obs))
    mods = {name: mdata[name][np.sort(obs_index)].copy() for name in names}

    def drop_empty(mods):
        n_counts = [np.asarray(mod.layers["counts"].sum(axis=1)).ravel() for mod in mods.values()]
        keep_cells = np.min(n_counts, axis=0) > 1
        mods = {name: mod[keep_cells].copy() for name, mod in mods.items()}
        for mod in mods.values():
            mod.X = mod.layers["counts"]
            sc.pp.filter_genes(mod, min_cells=1)
            del mod.X
        return mods

    mods = drop_empty(mods)

    print(">> Subsampling the features of each modality", flush=True)
    for name, mod in mods.items():
        n_vars = min(par["n_vars"], mod.n_vars)
        keep = mod.var_names.isin(par["keep_features"] or [])
        initial_idx = keep.nonzero()[0]
        remaining_idx = (~keep).nonzero()[0]
        n_rest = min(max(n_vars - len(initial_idx), 0), len(remaining_idx))
        rest_idx = remaining_idx[rng.choice(len(remaining_idx), n_rest, replace=False)]
        mods[name] = mod[:, np.sort(np.concatenate([initial_idx, rest_idx]))].copy()

    mods = drop_empty(mods)

    print(">> Writing data", flush=True)
    output = md.MuData(mods)
    output.obs = mdata.obs.loc[output.obs_names].copy()
    for col in output.obs.select_dtypes("category"):
        output.obs[col] = output.obs[col].cat.remove_unused_categories()
    output.uns = dict(mdata.uns)
    output.uns["dataset_id"] = mdata.uns["dataset_id"] + "_subsample"
    # the subset can have fewer organisms, assays or tissues, or lose the cell types
    dataset_metadata.update(output)
    output.write_zarr(par["output"])


if is_mudata(par["input"]):
    subsample_mudata()
    sys.exit(0)

print(">> Load data", flush=True)
adata_input = ad.read_zarr(par["input"])

if par["input_mod2"] is not None:
    adata_mod2 = ad.read_zarr(par["input_mod2"])

# copy counts to .X because otherwise filter_genes and filter_cells won't work
adata_input.X = adata_input.layers["counts"]
if par["input_mod2"] is not None:
    adata_mod2.X = adata_mod2.layers["counts"]

print(">> Determining output shape", flush=True)
min_obs_list = [par["n_obs"], adata_input.shape[0]]
if par["input_mod2"] is not None:
    min_obs_list.append(adata_mod2.shape[0])
n_obs = min(min_obs_list)

min_vars_list = [par["n_vars"], adata_input.shape[1]]
if par["input_mod2"] is not None:
    min_vars_list.append(adata_mod2.shape[1])
n_vars = min(min_vars_list)

print(">> Subsampling the observations", flush=True)
obs_index = select_cells(adata_input.obs, n_obs)

# subsample obs
adata_output = adata_input[obs_index].copy()
if par["input_mod2"] is not None:
    adata_output_mod2 = adata_mod2[obs_index].copy()

# filter cells and genes
if par["input_mod2"] is not None:
    n_cells =  adata_output.X.sum(axis=1).A.flatten()
    n_cells_mod2 =  adata_output_mod2.X.sum(axis=1).A.flatten()
    keep_cells = np.minimum(n_cells, n_cells_mod2) > 1
    adata_output = adata_output[keep_cells, :].copy()
    adata_output_mod2 = adata_output_mod2[keep_cells, :].copy()

    sc.pp.filter_genes(adata_output, min_cells=1)
    sc.pp.filter_genes(adata_output_mod2, min_cells=1)

else:
    # todo: this should not remove features in keep_features!
    print(">> Remove empty observations and features", flush=True)
    sc.pp.filter_genes(adata_output, min_cells=1)
    sc.pp.filter_cells(adata_output, min_counts=2)

print(">> Subsampling the features", flush=True)
if par.get("keep_features"):
    initial_filt = adata_output.var_names.isin(par["keep_features"])
    initial_idx, *_ = initial_filt.nonzero()
    remaining_idx, *_ = (~initial_filt).nonzero()
    rest_idx = remaining_idx[rng.choice(len(remaining_idx), n_vars - len(initial_idx), replace=False)]
    var_ix = np.concatenate([initial_idx, rest_idx])
else:
    var_ix = rng.choice(adata_output.shape[1], n_vars, replace=False)
    if par["input_mod2"] is not None:
        var_ix_mod2 = rng.choice(adata_output_mod2.shape[1], n_vars, replace=False)

#  subsample vars
adata_output = adata_output[:, var_ix].copy()
if par["input_mod2"] is not None:
    adata_output_mod2 = adata_output_mod2[:, var_ix_mod2].copy()

# filter cells and genes
if par["input_mod2"] is not None:
    n_cells =  adata_output.X.sum(axis=1).A.flatten()
    n_cells_mod2 =  adata_output_mod2.X.sum(axis=1).A.flatten()
    keep_cells = np.minimum(n_cells, n_cells_mod2) > 1
    adata_output = adata_output[keep_cells, :].copy()
    adata_output_mod2 = adata_output_mod2[keep_cells, :].copy()

    sc.pp.filter_genes(adata_output, min_cells=1)
    sc.pp.filter_genes(adata_output_mod2, min_cells=1)


else:
    # todo: this should not remove features in keep_features!
    print(">> Remove empty observations and features", flush=True)
    sc.pp.filter_genes(adata_output, min_cells=1)
    sc.pp.filter_cells(adata_output, min_counts=2)

print(">> Update the dataset metadata", flush=True)
adata_output.uns["dataset_id"] = adata_output.uns["dataset_id"] + "_subsample"
# the subset can have fewer organisms, assays or tissues, or lose the cell types
dataset_metadata.update(adata_output)
if par["input_mod2"] is not None:
    adata_output_mod2.uns["dataset_id"] = adata_output_mod2.uns["dataset_id"] + "_subsample"
    dataset_metadata.update(adata_output_mod2)

# remove previously copied .X
del adata_output.X
if par["input_mod2"] is not None:
    del adata_output_mod2.X

print(">> Writing data", flush=True)
adata_output.write_zarr(par["output"])
if par["output_mod2"] is not None:
    adata_output_mod2.write_zarr(par["output_mod2"])
