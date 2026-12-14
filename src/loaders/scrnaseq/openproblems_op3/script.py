import sys

import anndata as ad
import h5py
import numpy as np
from anndata.io import read_elem
import scipy.sparse as sp
import logging

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO)

## VIASH START
par = {
    "input": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279945/suppl/GSE279945_sc_counts_processed.h5ad",
    "donor_id": None,
    "cell_type": None,
    "perturbation": None,
    "dataset_id": "op3",
    "dataset_name": "OP3: single-cell multimodal dataset in PBMCs for perturbation prediction benchmarking",
    "dataset_summary": "The Open Problems Perturbation Prediction (OP3) dataset with small molecule perturbations in PBMCs",
    "dataset_description": "The OP3 dataset is to-date the largest single-cell small molecule perturbation dataset in primary tissue with multiple donor replicates.",
    "dataset_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279945",
    "dataset_reference": None,
    "dataset_source_id": ["geo:GSE279945"],
    "dataset_source_version": None,
    "dataset_license": "NOASSERTION",
    "dataset_license_url": None,
    "dataset_data_access": "open",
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
    "batch_source": None,
    "batch_source_description": None,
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

# the competition splits, which the loader recomputes for the reannotated cell types
SPLIT_COLUMNS = ["split", "control"]
# the columns that the loader harmonises, whose source values it keeps as `author_<column>`
HARMONISED = ["cell_type", *SPLIT_COLUMNS]
# a library is a sample: the cells of several wells, told apart by their hashtag oligos
RENAMED = {"library_id": "sample_id"}

# What the loader does with each key of the source h5ad; a key that is in neither stops the loader.
ANALYSIS = "a result of the authors' analysis, which the processing recomputes"
COLOURS = "the colours of a plot"
KEPT = {
    "obs": {
        **{column: f"obs['{column}']" for column in [
            "donor_id", "sm_name", "sm_lincs_id", "SMILES", "dose_uM", "timepoint_hr", "plate_name", "row", "col",
            "well", "cell_type_orig",
        ]},
        **{column: f"obs['author_{column}'], and harmonised in obs['{column}']" for column in HARMONISED},
        **{column: f"obs['{name}']" for column, name in RENAMED.items()},
    },
    "raw": {"X": "layers['counts']"},
}
DROPPED = {
    "X": {"X": f"the log-normalised counts, {ANALYSIS}; the counts are in .raw.X"},
    "obs": {
        "cell_id": "the same value, PBMC, for every cell, which obs['tissue'] records",
        "leiden_res1": f"a clustering, {ANALYSIS}",
        "group": "the groups that the authors compared to find marker genes, from the clusters and the controls",
        "plate_well_celltype_reannotated": "plate_name, well and cell_type joined, which are kept",
        "cell_count_by_plate_well": "the number of cells per well, which no longer holds once cells are filtered",
        "cell_count_by_well_celltype": (
            "the number of cells per well and cell type, which no longer holds once cells are filtered"
        ),
    },
    "var": {column: f"the highly variable genes, {ANALYSIS}" for column in [
        "highly_variable", "means", "dispersions", "dispersions_norm",
    ]},
    "uns": {
        **{key: COLOURS for key in [
            "cell_type_colors", "celltypist_celltype_colors", "donor_id_colors", "leiden_res1_colors",
        ]},
        **{key: f"the parameters or results of a step of {ANALYSIS.removeprefix('a result of ')}" for key in [
            "hvg", "log1p", "neighbors", "over_clustering", "rank_genes_groups",
        ]},
    },
    "obsm": {
        "X_pca": f"an embedding, {ANALYSIS}",
        "X_umap": f"an embedding, {ANALYSIS}",
        "protein_counts": (
            "the counts of the hashtag oligos (CMO_301 to CMO_312) that tell the wells of a library apart; the wells "
            "they gave are kept in plate_name, row, col and well"
        ),
        "HTO_clr": "the hashtag oligo counts of obsm['protein_counts'], CLR-normalised",
    },
    "obsp": {
        "connectivities": f"the nearest neighbour graph, {ANALYSIS}",
        "distances": f"the nearest neighbour graph, {ANALYSIS}",
    },
}

def filter_op3_data(obs):
    """
    Which cells of the OP3 dataset to keep, based on specific criteria for each small molecule and cell type.
    """
    logger.info("Applying OP3-specific filtering criteria")
    
    # Original filter code follows...
    
    # Create a boolean mask for filtering observations
    obs_filt = np.ones(len(obs), dtype=bool)
    
    # Alvocidib only T cells in only 2 donors, remove
    obs_filt = obs_filt & (obs['sm_name'] != "Alvocidib")
    
    # BMS-387032 - one donor with only T cells, two other consistent, but only 2 cell types
    # Leave the 2 cell types in, remove donor 2 with only T cells
    obs_filt = obs_filt & ~((obs['sm_name'] == "BMS-387032") & (obs['donor_id'] == "Donor 2"))
    
    # BMS-387032 remove myeloid cells and B cells
    obs_filt = obs_filt & ~((obs['sm_name'] == "BMS-387032") & 
                           obs['cell_type'].isin(["B cells", "Myeloid cells"]))
    
    # CGP 60474 has only T cells left, remove
    obs_filt = obs_filt & (obs['sm_name'] != "CGP 60474")
    
    # Canertinib - the variation of Myeloid cell proportions is very large, skip Myeloid
    obs_filt = obs_filt & ~((obs['sm_name'] == "Canertinib") & 
                           (obs['cell_type'] == "Myeloid cells"))
    
    # Foretinib - large variation in Myeloid cell proportions (some in T cells), skip Myeloid
    obs_filt = obs_filt & ~((obs['sm_name'] == "Foretinib") & 
                           (obs['cell_type'] == "Myeloid cells"))
    
    # Ganetespib (STA-9090) - donor 2 has no Myeloid and small NK cells proportions
    # Skip Myeloid, remove donor 2
    obs_filt = obs_filt & ~((obs['sm_name'] == "Ganetespib (STA-9090)") & 
                           (obs['donor_id'] == "Donor 2"))
    
    # IN1451 - donor 2 has no NK or B, remove Donor 2
    obs_filt = obs_filt & ~((obs['sm_name'] == "IN1451") & 
                           (obs['donor_id'] == "Donor 2"))
    
    # Navitoclax - donor 3 doesn't have B cells and has different T and Myeloid proportions
    # Remove donor 3
    obs_filt = obs_filt & ~((obs['sm_name'] == "Navitoclax") & 
                           (obs['donor_id'] == "Donor 3"))
    
    # PF-04691502 remove Myeloid (only present in donor 3)
    obs_filt = obs_filt & ~((obs['sm_name'] == "PF-04691502") & 
                           (obs['cell_type'] == "Myeloid cells"))
    
    # Proscillaridin A;Proscillaridin-A remove Myeloid, since the variation is very high (4x)
    obs_filt = obs_filt & ~((obs['sm_name'] == "Proscillaridin A;Proscillaridin-A") & 
                           (obs['cell_type'] == "Myeloid cells"))
    
    # R428 - skip NK due to high variation (close to 3x)
    obs_filt = obs_filt & ~((obs['sm_name'] == "R428") & 
                           (obs['cell_type'] == "NK cells"))
    
    # UNII-BXU45ZH6LI - remove due to large variation across all cell types and missing cell types
    obs_filt = obs_filt & (obs['sm_name'] != "UNII-BXU45ZH6LI")
    
    logger.info(f"Filtered data from {len(obs)} to {obs_filt.sum()} cells")
    
    return np.array(obs_filt, dtype=bool)

def fix_splits(adata):
    """Fix splits after reannotation."""
    logger.info("Fix splits after reannotation")
    adata.obs["cell_type_orig_updated"] = adata.obs["cell_type_orig"].apply(lambda x: "T cells" if x.startswith("T ") else x)
    adata.obs["sm_cell_type_orig"] = adata.obs["sm_name"].astype(str) + "_" + adata.obs["cell_type_orig_updated"].astype(str)
    mapping_to_split = adata.obs.groupby("sm_cell_type_orig")["split"].apply(lambda x: x.unique()[0]).to_dict()
    adata.obs["sm_cell_type"] = adata.obs["sm_name"].astype(str) + "_" + adata.obs["cell_type"].astype(str)
    adata.obs["split"] = adata.obs["sm_cell_type"].map(mapping_to_split)
    adata.obs['control'] = adata.obs['split'].eq("control")
    return adata


# CELLxGENE-style ontology terms, from the cell type annotation and the sample metadata of GEO series GSE279945
CELL_TYPE_ONTOLOGY = {
    "B cells": ("B cell", "CL:0000236"),
    "T cells": ("T cell", "CL:0000084"),
    "Myeloid cells": ("myeloid cell", "CL:0000763"),
    "NK cells": ("natural killer cell", "CL:0000623"),
}
DONOR_ONTOLOGY = {
    "Donor 1": {"sex": ("female", "PATO:0000383"), "development_stage": ("45-year-old stage", "HsapDv:0000139")},
    "Donor 2": {"sex": ("male", "PATO:0000384"), "development_stage": ("52-year-old stage", "HsapDv:0000146")},
    "Donor 3": {"sex": ("male", "PATO:0000384"), "development_stage": ("45-year-old stage", "HsapDv:0000139")},
}
SAMPLE_ONTOLOGY = {
    "assay": ("10x 3' v3", "EFO:0009922"),
    "tissue": ("blood", "UBERON:0000178"),
    "disease": ("normal", "PATO:0000461"),
    "organism": ("Homo sapiens", "NCBITaxon:9606"),
    # "caucasian" in GEO
    "self_reported_ethnicity": ("European ancestry", "HANCESTRO:0005"),
}


def add_ontology_terms(adata):
    """Add the CELLxGENE columns and their ontology term ids; the cell types of the authors become
    obs['author_cell_type']."""
    obs = adata.obs
    obs["author_cell_type"] = obs["cell_type"]
    terms = {"cell_type": obs["author_cell_type"].astype(str).map(CELL_TYPE_ONTOLOGY)}
    for column in DONOR_ONTOLOGY["Donor 1"]:
        terms[column] = obs["donor_id"].astype(str).map({donor: info[column] for donor, info in DONOR_ONTOLOGY.items()})
    for column, term in SAMPLE_ONTOLOGY.items():
        terms[column] = obs["donor_id"].astype(str).map(lambda _: term)
    for column, values in terms.items():
        if values.isna().any():
            unknown = sorted(set(obs.loc[values.isna(), "author_cell_type" if column == "cell_type" else "donor_id"]))
            raise ValueError(f"No ontology term for obs['{column}'] of {unknown}")
        obs[column] = values.str[0].astype("category")
        obs[f"{column}_ontology_term_id"] = values.str[1].astype("category")


def check_counts(data, where):
    """Fail unless `data`, the values of a sparse matrix, are non-negative whole numbers, as counts are."""
    if data.size and (data.min() < 0 or not np.array_equal(data, np.round(data))):
        raise ValueError(f"{where} does not hold counts: expected non-negative whole numbers")


# values of the counts converted at a time, so that the float64 values of the source are never all in memory
CHUNK_SIZE = 50_000_000


def read_counts(group):
    """The counts in `group`, the `raw/X` of the source, as a CSR matrix of int32, checked chunk by chunk."""
    if group.attrs.get("encoding-type") != "csr_matrix":
        matrix = sp.csr_matrix(read_elem(group))
        check_counts(matrix.data, ".raw.X of the source")
        return matrix.astype(np.int32)
    values = group["data"]
    data = np.empty(values.shape, dtype=np.int32)
    for begin in range(0, len(values), CHUNK_SIZE):
        chunk = values[begin:begin + CHUNK_SIZE]
        check_counts(chunk, ".raw.X of the source")
        data[begin:begin + CHUNK_SIZE] = chunk
    shape = tuple(group.attrs["shape"])
    return sp.csr_matrix((data, group["indices"][:], group["indptr"][:]), shape=shape, copy=False)


def gene_columns(var_index, raw_var_index):
    """The columns of `raw/X` that hold the genes of `.var`, in their order, or None when they are all of them in the
    same order. Should `.raw` have more genes than `.var`, those have no gene metadata in the source, so they are left
    out."""
    missing = var_index.difference(raw_var_index)
    if len(missing):
        raise ValueError(f"{len(missing)} genes of .var are not in .raw, such as {list(missing[:5])}")
    extra = raw_var_index.difference(var_index)
    if len(extra):
        logger.warning(f"Leaving out {len(extra)} genes of .raw that .var does not have, such as {list(extra[:5])}")
    if raw_var_index.equals(var_index):
        return None
    return raw_var_index.get_indexer(var_index)


def keep_metadata(obs, var):
    """The cell and gene metadata, without the keys that DROPPED lists."""
    obs = obs.drop(columns=list(DROPPED["obs"])).rename(columns=RENAMED)
    var = var.drop(columns=list(DROPPED["var"]))
    var["feature_name"] = var.index
    var.index.name = None
    return obs, var


def column_names(group):
    """The columns of a dataframe stored in `group`, without reading them."""
    return [str(column) for column in group.attrs.get("column-order", [])]


def source_keys_found(source):
    """The keys of each slot of the h5ad file `source`, with its matrices and the gene metadata of `.raw`, from the
    layout of the file, without reading the data."""
    found = {}
    for slot in source_keys.SLOTS:
        if slot not in source:
            found[slot] = []
        elif slot in ["obs", "var"]:
            found[slot] = sorted(column_names(source[slot]))
        else:
            found[slot] = sorted(str(key) for key in source[slot].keys())
    found["X"] = ["X"] if "X" in source else []
    found["raw"] = (
        ["X", *(f"var.{column}" for column in column_names(source["raw/var"]))] if "raw" in source else []
    )
    return found


def check_metadata(adata):
    problems = dataset_metadata.check(dataset_metadata.inventory(*dataset_metadata.read(adata)))
    if problems:
        raise ValueError("The dataset metadata is not valid:\n" + "\n".join(f"- {problem}" for problem in problems))


def print_unique(adata, column):
    """Print unique values in a column."""
    if column in adata.obs:
        values = adata.obs[column].unique()
        if len(values) <= 10:
            formatted = "', '".join(map(str, values))
            logger.info(f"Unique {column}: ['{formatted}']")
        else:
            logger.info(f"Unique {column}: {len(values)} values")

def print_summary(adata):
    """Print a summary of the dataset."""
    logger.info(f"Dataset shape: {adata.shape}")
    logger.info(f"Number of cells: {adata.n_obs}")
    logger.info(f"Number of genes: {adata.n_vars}")

    # Print unique values for key columns
    for column in ['donor_id', 'cell_type', 'sm_name']:
        print_unique(adata, column)

    logger.info(f"Layers: {list(adata.layers.keys())}")
    logger.info(f"Metadata: {list(adata.uns.keys())}")

def write_anndata(adata, par):
    """Write AnnData object to file."""
    logger.info(f"Writing AnnData object to '{par['output']}'")
    adata.write_zarr(par["output"])

logger.info("Starting OP3 loader")
problems = dataset_metadata.check_arguments(par)
if problems:
    raise ValueError("Invalid arguments:\n" + "\n".join(f"- {problem}" for problem in problems))

# Load the data
logger.info(f"Loading data at {par['input']}")
with h5py.File(par["input"], "r") as source:
    source_keys.check(source_keys_found(source), KEPT, DROPPED)
    # .X holds the log-normalised counts, which are not kept (see DROPPED), so it is never read
    if "raw" not in source:
        raise ValueError("The source has no .raw, which holds the counts")
    obs = read_elem(source["obs"])
    var = read_elem(source["var"])
    columns = gene_columns(var.index, read_elem(source["raw/var"]).index)

    # Apply OP3-specific filtering
    keep = filter_op3_data(obs)
    # Filter by parameters
    if par["donor_id"] is not None:
        logger.info(f"Filtering for donor_id: {par['donor_id']}")
        keep &= np.asarray(obs["donor_id"] == par["donor_id"])
    if par["cell_type"] is not None:
        logger.info(f"Filtering for cell_type: {par['cell_type']}")
        keep &= np.asarray(obs["cell_type"] == par["cell_type"])
    if par["perturbation"] is not None:
        logger.info(f"Filtering for perturbation: {par['perturbation']}")
        keep &= np.asarray(obs["sm_name"] == par["perturbation"])

    logger.info("Reading the counts in .raw.X")
    counts = read_counts(source["raw/X"])

counts = counts[keep]
if columns is not None:
    counts = counts[:, columns]
obs = obs[keep].copy()
# as anndata does when it subsets the cells
for column in obs.select_dtypes("category"):
    obs[column] = obs[column].cat.remove_unused_categories()
adata = ad.AnnData(obs=obs, var=var)

for column in SPLIT_COLUMNS:
    adata.obs[f"author_{column}"] = adata.obs[column]

# Fix splits after reannotation
fix_splits(adata)

add_ontology_terms(adata)

# Move the counts to layers and drop the analysis results of the source
logger.info("Keeping the counts and the cell and gene metadata")
obs, var = keep_metadata(adata.obs, adata.var)
adata = ad.AnnData(obs=obs, var=var, layers={"counts": counts})

adata.uns.update(dataset_metadata.dataset_store(par, adata.obs))
check_metadata(adata)

# Print summary and save
print_summary(adata)
write_anndata(adata, par)

logger.info("Done")
