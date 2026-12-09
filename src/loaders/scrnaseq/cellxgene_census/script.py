import cellxgene_census
import numpy as np
import pandas as pd
import scanpy as sc
import logging
import sys

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO)

## VIASH START
par = {
    "input_uri": None,
    "census_version": "stable",
    "species": "mus_musculus",
    "obs_value_filter": "dataset_id == '49e4ffcc-5444-406d-bdee-577127404ba8'",
    "cell_filter_grouping": None,
    "cell_filter_minimum_count": None,
    "obs_batch": [ "donor_id" ],
    "obs_batch_separator": "+",
    "dataset_id": "test",
    "dataset_name": "pretty name",
    "dataset_url": "https://cellxgene.cziscience.com",
    "dataset_reference": None,
    "dataset_summary": "summ",
    "dataset_description": "desc",
    "dataset_source_id": None,
    "dataset_source_version": None,
    "dataset_license": "NOASSERTION",
    "dataset_license_url": None,
    "dataset_data_access": "not_applicable",
    "dataset_genome_reference": "not_reported",
    "dataset_gene_annotation": "not_reported",
    "dataset_gene_panel": None,
    "dataset_cell_filtering": "not_reported",
    "annotation_columns": None,
    "annotation_columns_source": None,
    "annotation_columns_method": None,
    "annotation_columns_source_description": None,
    "counts_source": "author",
    "counts_source_description": "desc",
    "batch_source": "author",
    "batch_source_description": "desc",
    "cell_type_source": "author",
    "cell_type_method": "unknown",
    "cell_type_source_description": "desc",
    "output": "output.zarr",
}
meta = {
    "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import dataset_metadata
import source_keys

# What the loader does with each column of the Census; a column that a new release adds stops the loader until it is
# listed here. The columns of the CELLxGENE schema keep their name.
KEPT = {
    "obs": {
        column: f"obs['{column}']"
        for column in [
            "soma_joinid", "dataset_id", "observation_joinid", "assay", "assay_ontology_term_id", "cell_type",
            "cell_type_ontology_term_id", "development_stage", "development_stage_ontology_term_id", "disease",
            "disease_ontology_term_id", "donor_id", "is_primary_data", "self_reported_ethnicity",
            "self_reported_ethnicity_ontology_term_id", "sex", "sex_ontology_term_id", "suspension_type", "tissue",
            "tissue_ontology_term_id", "tissue_type", "tissue_general", "tissue_general_ontology_term_id",
        ]
    },
    "var": {
        "soma_joinid": "var['soma_joinid']",
        "feature_id": "var['feature_id'] and the var names",
        "feature_name": "var['feature_name']",
        "feature_length": "var['feature_length']",
        "feature_type": "var['feature_type']",
    },
}
COUNT_SUMMARY = "a summary of the counts, which are kept, and out of date once cells or genes are filtered"
DROPPED = {
    "obs": {
        column: COUNT_SUMMARY for column in ["raw_sum", "nnz", "raw_mean_nnz", "raw_variance_nnz", "n_measured_vars"]
    },
    "var": {column: COUNT_SUMMARY for column in ["nnz", "n_measured_obs"]},
}

# organisms in the Census, with their NCBI Taxonomy term
CENSUS_ORGANISMS = {
    "homo_sapiens": ("Homo sapiens", "NCBITaxon:9606"),
    "mus_musculus": ("Mus musculus", "NCBITaxon:10090"),
}

def connect_census(uri, census_version):
    """
    Connect to CellxGene Census or user-provided TileDBSoma object
    """
    ver = census_version or "stable"
    logger.info("Connecting to CellxGene Census at %s", f"'{uri}'" if uri else f"version '{ver}'")
    return cellxgene_census.open_soma(uri=uri, census_version=ver)

def census_release(census):
    """The release of the open Census: its build date, which names it. None for a TileDBSoma object that is not a
    Census."""
    if "census_info" not in census:
        return None
    summary = census["census_info"]["summary"].read().concat().to_pandas()
    return dict(zip(summary["label"], summary["value"])).get("census_build_date")

def get_anndata(census_connection, par):
    logger.info("Getting gene expression data based on `%s` query.", par["obs_value_filter"])
    return cellxgene_census.get_anndata(
        census=census_connection,
        obs_value_filter=par["obs_value_filter"],
        organism=par["species"]
    )

def filter_min_cells_per_group(adata, par):
    n_cells_before, _ = adata.shape
    cell_count = adata.obs \
        .groupby(par["cell_filter_grouping"])["soma_joinid"] \
        .transform("count")
    adata = adata[cell_count >= par["cell_filter_minimum_count"]]
    n_cells_after, _ = adata.shape
    logger.info(
        "Removed %s cells based on %s cell_filter_minimum_count of %s cell_filter_grouping."
        % ((n_cells_before - n_cells_after), par["cell_filter_minimum_count"], par["cell_filter_grouping"])
    )
    return adata

def filter_by_counts(adata, par):
    logger.info("Remove cells with few counts and genes with few counts.")
    n_cells_before, n_genes_before = adata.shape
    # remove cells with few counts and genes with few counts
    scanpy_proc = {
        par["cell_filter_min_counts"]: (sc.pp.filter_cells, "min_counts"),
        par["cell_filter_min_genes"]: (sc.pp.filter_cells, "min_genes"),
        par["gene_filter_min_counts"]: (sc.pp.filter_genes, "min_counts"),
        par["gene_filter_min_cells"]: (sc.pp.filter_genes, "min_cells"),
    }
    for threshold, (func, arg) in scanpy_proc.items():
        if threshold:
            func(adata, **{arg: threshold})
    n_cells_after, n_genes_after = adata.shape
    logger.info("Removed %s cells and %s genes.", (n_cells_before - n_cells_after), (n_genes_before - n_genes_after))

def check_counts(adata):
    """Fail unless .X, which `get_anndata` reads from the `raw` layer of the Census, holds non-negative whole numbers."""
    data = adata.X.data
    if data.size and (data.min() < 0 or not np.array_equal(data, np.round(data))):
        raise ValueError(".X of the Census does not hold counts: expected non-negative whole numbers")

def move_x_to_layers(adata):
    logger.info("Move .X to .layers['counts']")
    adata.layers["counts"] = adata.X
    adata.X = None

def add_batch_to_obs(adata, par):
    logger.info("Add batch to the AnnData object.")
    if par["obs_batch"]:
        # fetch batch columns from obs
        cols = [adata.obs[key] for key in par["obs_batch"]]
        
        # join cols
        obs_batch = [par["obs_batch_separator"].join(row) for row in zip(*cols)]

        # store in adata
        adata.obs["batch"] = obs_batch

def add_organism_to_obs(adata, par):
    logger.info("Add organism to obs.")
    species = par["species"].lower().replace(" ", "_")
    if species not in CENSUS_ORGANISMS:
        raise ValueError(f"Unknown species '{par['species']}', expected one of {list(CENSUS_ORGANISMS)}")
    label, term_id = CENSUS_ORGANISMS[species]
    adata.obs["organism"] = pd.Categorical([label] * adata.n_obs)
    adata.obs["organism_ontology_term_id"] = pd.Categorical([term_id] * adata.n_obs)

def add_metadata_to_uns(adata, par):
    logger.info("Add metadata to the AnnData object.")
    adata.uns.update(dataset_metadata.dataset_store(par, adata.obs))

def check_metadata(adata):
    problems = dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(adata)))
    if problems:
        raise ValueError("The dataset metadata is not valid:\n" + "\n".join(f"- {problem}" for problem in problems))

def print_unique(adata, column):
    formatted = "', '".join(adata.obs[column].unique())
    logger.info(f"Unique {column}: ['{formatted}']")

def print_summary(adata):
    logger.info(f"Resulting dataset: {adata}")

    logger.info("Summary of dataset:")
    obs_fields = ["assay", "assay_ontology_term_id", "cell_type", "cell_type_ontology_term_id", "dataset_id", "development_stage", "development_stage_ontology_term_id", "disease", "disease_ontology_term_id", "organism", "organism_ontology_term_id", "tissue", "tissue_ontology_term_id", "tissue_general", "tissue_general_ontology_term_id"]
    for field in obs_fields:
        print_unique(adata, field)
def write_anndata(adata, par):
    logger.info("Writing AnnData object to '%s'", par["output"])

    adata.write_zarr(par["output"])

def main(par, meta):
    # check arguments
    problems = dataset_metadata.check_arguments(par)
    if (par["cell_filter_grouping"] is None) != (par["cell_filter_minimum_count"] is None):
        problems.append(
            "You need to specify either both or none of the following parameters: cell_filter_grouping, cell_filter_minimum_count"
        )
    if problems:
        raise ValueError("Invalid arguments:\n" + "\n".join(f"- {problem}" for problem in problems))

    with connect_census(uri=par["input_uri"], census_version=par["census_version"]) as conn:
        if par["dataset_source_version"] is None:
            par["dataset_source_version"] = census_release(conn)
        adata = get_anndata(conn, par)

    print(f"AnnData: {adata}", flush=True)

    # a query of the Census gives the counts in .X and the columns of obs and var, nothing else
    source_keys.check(source_keys.keys(adata, ["obs", "var"]), KEPT, DROPPED)
    adata.obs = adata.obs.drop(columns=list(DROPPED["obs"]), errors="ignore")
    adata.var = adata.var.drop(columns=list(DROPPED["var"]), errors="ignore")

    if par["cell_filter_grouping"] is not None:
        adata = filter_min_cells_per_group(adata, par)

    # remove cells with few counts and genes with few counts
    filter_by_counts(adata, par)

    # logger.log(f"Filtered AnnData: {adata}")
    print(f"Filtered AnnData: {adata}", flush=True)

    # use feature_id as var_names
    adata.var_names = adata.var["feature_id"]
    adata.var.index.name = None

    # not needed as long as we have our own implementation of `get_anndata`
    # move .X to .layers["counts"]
    check_counts(adata)
    move_x_to_layers(adata)

    # add batch to obs
    add_batch_to_obs(adata, par)

    # add organism to obs
    add_organism_to_obs(adata, par)

    # add metadata to uns
    add_metadata_to_uns(adata, par)

    check_metadata(adata)

    # print summary
    print_summary(adata)

    # write output to file
    write_anndata(adata, par)


if __name__ == "__main__":
    main(par, meta)
