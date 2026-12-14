import sys
import os
import pytest
import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

## VIASH START
meta = {
    "resources_dir": "resources_test/common"
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata

input_path = f"{meta['resources_dir']}/cxg_mouse_pancreas_atlas/dataset.anndata.zarr"
input = ad.read_zarr(input_path)

# the dataset store of a test dataset with batches and cell types made by the authors
PROVENANCE = {
    "batch_source": "author",
    "batch_source_description": "A batch is a sample.",
    "cell_type_source": "author",
    "cell_type_method": "manual",
    "cell_type_source_description": "The authors annotated the cell types.",
}
CELL_TYPE_KEYS = ["cell_type_source", "cell_type_method", "cell_type_source_description"]

def test_even_sampling(run_component):
    output_path = "output.zarr"
    run_component([
        "--input", input_path,
        "--output", output_path,
        "--even",
        "--seed", "123",
        "--n_obs", "100",
        "--n_vars", "120"
    ])

    # Checking whether file exists
    assert os.path.exists(output_path), "Output file not found"

    # Check that test output fits expected API
    output = ad.read_zarr(output_path)

    assert output.n_obs <= 100, "n_obs should be <= 100"
    assert output.n_vars <= 120, "n_vars should be <= 100"

    # also when the store has an older version of the dataset metadata
    assert output.uns["dataset_id"] == input.uns["dataset_id"] + "_subsample"
    for key in input.uns:
        assert key in output.uns, f"uns['{key}'] is kept"
    for key, value in dataset_metadata.constants(output.obs).items():
        assert output.uns[key] == value, f"uns['{key}'] is {output.uns[key]}, expected {value}"


def _mixed_input(path):
    """The test dataset with human cells of one cell type, and without cell types in one batch."""
    adata = input.copy()
    human_type = adata.obs["cell_type"].value_counts().index[0]
    unannotated_batch = adata.obs["batch"].value_counts().index[0]
    unannotated = (adata.obs["batch"] == unannotated_batch).to_numpy()
    human = (adata.obs["cell_type"] == human_type).to_numpy() & ~unannotated
    for column, (human_value, mouse_value) in {
        "organism": ("Homo sapiens", "Mus musculus"),
        "organism_ontology_term_id": ("NCBITaxon:9606", "NCBITaxon:10090"),
    }.items():
        adata.obs[column] = pd.Categorical(np.where(human, human_value, mouse_value))
    for column, missing in {"cell_type": np.nan, "cell_type_ontology_term_id": "unknown"}.items():
        adata.obs[column] = pd.Categorical(adata.obs[column].astype(object).where(~unannotated, missing))
    store = {key: value for key, value in adata.uns.items() if not key.startswith("dataset_")}
    adata.uns = {**store, **dataset_metadata.dataset_store({"dataset_id": "mixed", **PROVENANCE}, adata.obs)}
    assert adata.uns["dataset_organism"] == dataset_metadata.MIXED
    adata.write_zarr(path)
    return adata, human_type, unannotated_batch


def test_metadata_follows_the_subset(run_component):
    adata, human_type, unannotated_batch = _mixed_input("mixed.anndata.zarr")
    mouse_type = next(cell_type for cell_type in adata.obs["cell_type"].value_counts().index if cell_type != human_type)

    run_component([
        "--input", "mixed.anndata.zarr",
        "--output", "mouse.anndata.zarr",
        "--keep_cell_type_categories", mouse_type,
        "--seed", "123",
    ])
    output = ad.read_zarr("mouse.anndata.zarr")
    assert output.uns["dataset_organism"] == "Mus musculus", "a subset with one organism is not mixed"
    assert output.uns["dataset_organism_ontology_term_id"] == "NCBITaxon:10090"
    for key, value in PROVENANCE.items():
        assert output.uns[key] == value, f"uns['{key}'] is kept"

    run_component([
        "--input", "mixed.anndata.zarr",
        "--output", "unannotated.anndata.zarr",
        "--keep_batch_categories", unannotated_batch,
        "--seed", "123",
    ])
    output = ad.read_zarr("unannotated.anndata.zarr")
    assert output.obs["cell_type"].isna().all()
    for key in CELL_TYPE_KEYS:
        assert key not in output.uns, f"uns['{key}'] is dropped with the cell types"
    assert output.uns["batch_source"] == "author", "the batch labels are kept"
    problems = dataset_metadata.check(dataset_metadata.inventory(output.uns, output.obs))
    assert not [problem for problem in problems if "cell_type" in problem or "organism" in problem], problems


def test_keep_functionality(run_component):
    output_path = "output.zarr"

    # take categories and well-expressed genes from the test data
    cell_types = input.obs["cell_type"].value_counts().index[:2].tolist()
    batches = input.obs["batch"].value_counts().index[:2].tolist()
    expression = np.asarray(input.layers["counts"].sum(axis=0)).ravel()
    keep_features = input.var_names[np.argsort(-expression)[:3]].tolist()

    run_component([
        "--input", input_path,
        "--keep_cell_type_categories", ";".join(cell_types),
        "--keep_batch_categories", ";".join(batches),
        "--keep_features", ";".join(keep_features),
        "--output", output_path,
        "--seed", "123"
    ])

    # Checking whether file exists
    assert os.path.exists(output_path), "Output file not found"

    # Check that test output fits expected API
    output = ad.read_zarr(output_path)

    assert output.n_obs <= 500, "n_obs should be <= 500"
    assert output.n_vars <= 500, "n_vars should be <= 500"
    for feat in keep_features:
        assert feat in output.var_names, f"{feat} should be in output.var_names"
    assert set(output.obs["cell_type"]) <= set(cell_types), "only the kept cell types should remain"
    assert set(output.obs["batch"]) <= set(batches), "only the kept batches should remain"


def _mudata_input(path, n_cells=200, prot_cells=None, metadata=False):
    rng = np.random.default_rng(0)
    cells = [f"cell{i}" for i in range(n_cells)]

    def modality(prefix, n_vars, obs_names):
        counts = sparse.csr_matrix(rng.poisson(1, (len(obs_names), n_vars)) + 1)
        return ad.AnnData(
            layers={"counts": counts},
            obs=pd.DataFrame(index=obs_names),
            var=pd.DataFrame(index=[f"{prefix}{i}" for i in range(n_vars)]),
        )

    mdata = md.MuData({
        "rna": modality("gene", 3000, cells),
        "prot": modality("protein", 140, prot_cells or cells),
    })
    mdata.obs["batch"] = pd.Categorical(np.resize(["b1", "b2", "b3", "b4"], mdata.n_obs))
    # a category without cells, which the subsampled store should not list
    mdata.obs["cell_type"] = pd.Categorical(["t1"] * mdata.n_obs, categories=["t1", "t2"])
    mdata.uns["dataset_id"] = "test"
    if metadata:
        # one assay per batch, and cell types in the first batch only
        mdata.obs["assay"] = pd.Categorical(np.where(mdata.obs["batch"] == "b1", "CITE-seq", "10x 3' v3"))
        mdata.obs["cell_type"] = mdata.obs["cell_type"].where(mdata.obs["batch"] == "b1")
        mdata.uns = dataset_metadata.dataset_store({
            "dataset_id": "test",
            "dataset_reference": ["10.1000/one", "10.1000/two"],
            **PROVENANCE,
        }, mdata.obs)
    mdata.write_zarr(path)
    return path


def test_subsample_mudata_per_modality(run_component):
    input_path = _mudata_input("input.mudata.zarr")
    outputs = []
    for output_path in ["output1.mudata.zarr", "output2.mudata.zarr"]:
        run_component([
            "--input", input_path,
            "--output", output_path,
            "--even",
            "--seed", "1",
            "--n_obs", "100",
            "--n_vars", "1500",
        ])
        outputs.append(md.read_zarr(output_path))

    output = outputs[0]
    assert set(output.mod) == {"rna", "prot"}
    assert output.n_obs == 100
    assert output["rna"].n_vars == 1500, "n_vars applies to each modality"
    assert output["prot"].n_vars == 140, "a small modality keeps all its features"
    assert list(output["rna"].obs_names) == list(output["prot"].obs_names)
    assert output.uns["dataset_id"] == "test_subsample"
    assert "batch" in output.obs and "batch" not in output["rna"].obs
    assert list(output.obs["cell_type"].cat.categories) == ["t1"], "unused categories are dropped"
    assert list(output.obs_names) == list(outputs[1].obs_names), "same seed, same cells"
    assert list(output["rna"].var_names) == list(outputs[1]["rna"].var_names), "same seed, same features"


def test_subsample_mudata_metadata_follows_the_subset(run_component):
    input_path = _mudata_input("input.mudata.zarr", metadata=True)
    assert md.read_zarr(input_path).uns["dataset_assay"] == dataset_metadata.MIXED

    run_component([
        "--input", input_path,
        "--output", "b1.mudata.zarr",
        "--keep_batch_categories", "b1",
        "--seed", "1",
        "--n_obs", "20",
    ])
    output = md.read_zarr("b1.mudata.zarr")
    assert output.uns["dataset_assay"] == "CITE-seq", "a subset with one assay is not mixed"
    assert list(output.uns["dataset_reference"]) == ["10.1000/one", "10.1000/two"]
    for key, value in PROVENANCE.items():
        assert output.uns[key] == value, f"uns['{key}'] is kept"

    run_component([
        "--input", input_path,
        "--output", "b2.mudata.zarr",
        "--keep_batch_categories", "b2",
        "--seed", "1",
        "--n_obs", "20",
    ])
    output = md.read_zarr("b2.mudata.zarr")
    assert output.uns["dataset_assay"] == "10x 3' v3"
    for key in CELL_TYPE_KEYS:
        assert key not in output.uns, f"uns['{key}'] is dropped with the cell types"
    assert output.uns["batch_source"] == "author", "the batch labels are kept"


def test_subsample_mudata_keep_features(run_component):
    input_path = _mudata_input("input.mudata.zarr")
    output_path = "output.mudata.zarr"
    run_component([
        "--input", input_path,
        "--output", output_path,
        "--seed", "1",
        "--n_obs", "50",
        "--n_vars", "20",
        "--keep_features", "gene2999;protein7",
    ])
    output = md.read_zarr(output_path)

    assert "gene2999" in output["rna"].var_names
    assert "protein7" in output["prot"].var_names
    assert output["rna"].n_vars == 20 and output["prot"].n_vars == 20


def test_subsample_mudata_rejects_different_cells(run_component):
    cells = [f"cell{i}" for i in range(200)]
    input_path = _mudata_input("input.mudata.zarr", prot_cells=cells[:100] + [f"other{i}" for i in range(100)])
    with pytest.raises(Exception):
        run_component([
            "--input", input_path,
            "--output", "output.mudata.zarr",
            "--seed", "1",
        ])

if __name__ == '__main__':
    sys.exit(pytest.main([__file__, "--capture=no"], plugins=["viashpy"]))
