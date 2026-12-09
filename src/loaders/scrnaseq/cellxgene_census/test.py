import sys
import os
import subprocess
import pytest
import anndata as ad
import numpy as np

## VIASH START
meta = {
    'resources_dir': './resources_test/',
    'executable': './target/docker/query/cellxgene_census',
    'config': '/home/di/code/openpipeline/src/query/cellxgene_census/config.vsh.yaml'
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import source_keys

CENSUS_VERSION = "2025-11-08"
QUERY = [
    "--census_version", CENSUS_VERSION,
    "--species", "homo_sapiens",
    "--obs_value_filter", "is_primary_data == True and cell_type_ontology_term_id in ['CL:0000136', 'CL:1000311', 'CL:0002616'] and suspension_type == 'cell'",
]
METADATA = [
    "--dataset_id", "test_dataset_id",
    "--dataset_name", "test_dataset_name",
    "--dataset_url", "https://test_dataset_url.com",
    "--dataset_summary", "test_dataset_summary",
    "--dataset_description", "test_dataset_description",
    "--dataset_license", "NOASSERTION",
    "--dataset_data_access", "open",
    "--dataset_genome_reference", "not_reported",
    "--dataset_gene_annotation", "not_reported",
    "--dataset_cell_filtering", "not_reported",
    "--counts_source", "author",
    "--counts_source_description", "test counts description",
    "--batch_source", "loader",
    "--batch_source_description", "test batch description",
    "--cell_type_source", "author",
    "--cell_type_method", "unknown",
    "--cell_type_source_description", "test cell type description",
]


def census_columns():
    """The columns of the Census obs and var in the release that the test reads."""
    import cellxgene_census
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        experiment = census["census_data"]["homo_sapiens"]
        return {"obs": list(experiment.obs.keys()), "var": list(experiment.ms["RNA"].var.keys())}


def test_cellxgene_extract_metadata_expression(run_component, tmp_path):
    output_file = tmp_path / "output.zarr"

    run_component([
        *QUERY,
        *METADATA,
        "--output", output_file,
        "--obs_batch", "sex;sex",
    ])

    # check whether file exists
    assert os.path.exists(output_file), "Output file does not exist"

    adata = ad.read_zarr(output_file)

    # check obs
    assert not adata.obs.empty, ".obs should not be empty"
    assert "is_primary_data" in adata.obs.columns
    assert np.all(adata.obs["is_primary_data"] == True)
    assert "cell_type_ontology_term_id" in adata.obs.columns
    assert "disease" in adata.obs.columns
    assert list(adata.obs["organism"].unique()) == ["Homo sapiens"]
    assert list(adata.obs["organism_ontology_term_id"].unique()) == ["NCBITaxon:9606"]
    assert adata.n_obs > 10
    assert np.all([x in ["male+male", "female+female"] for x in adata.obs["batch"]])

    # check var
    assert "soma_joinid" in adata.var.columns
    assert "feature_id" in adata.var.columns

    # the loader accounts for every column of the Census, and keeps those it says it keeps
    import script
    found = census_columns()
    assert source_keys.problems(found, script.KEPT, script.DROPPED) == []
    for slot in ["obs", "var"]:
        table = getattr(adata, slot)
        assert set(script.KEPT[slot]) <= set(table.columns), f"{slot} misses columns that the loader keeps"
        assert not set(script.DROPPED[slot]) & set(table.columns), f"{slot} has columns that the loader drops"

    # check uns
    assert dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(adata))) == []
    assert adata.uns["dataset_id"] == "test_dataset_id", "Incorrect .uns['dataset_id']"
    assert adata.uns["dataset_name"] == "test_dataset_name", "Incorrect .uns['dataset_name']"
    assert adata.uns["dataset_url"] == "https://test_dataset_url.com", "Incorrect .uns['dataset_url']"
    assert adata.uns["dataset_summary"] == "test_dataset_summary", "Incorrect .uns['dataset_summary']"
    assert adata.uns["dataset_description"] == "test_dataset_description", "Incorrect .uns['dataset_description']"
    assert adata.uns["dataset_source_version"] == CENSUS_VERSION
    assert adata.uns["dataset_organism_ontology_term_id"] == "NCBITaxon:9606"
    assert "dataset_reference" not in adata.uns


def test_bad_argument_stops_before_download(run_component, tmp_path):
    output_file = tmp_path / "output.zarr"
    arguments = [*QUERY, *METADATA, "--output", output_file]
    arguments[arguments.index("NOASSERTION")] = "CC-BY"
    with pytest.raises(subprocess.CalledProcessError) as error:
        run_component(arguments)
    log = error.value.stdout.decode() if isinstance(error.value.stdout, bytes) else str(error.value.stdout)
    assert "par['dataset_license'] is 'CC-BY'" in log
    assert "Connecting to CellxGene Census" not in log
    assert not os.path.exists(output_file)


if __name__ == '__main__':
    sys.exit(pytest.main([__file__]))
