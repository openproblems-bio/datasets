"""A small multimodal MuData store for the tests of split_mudata and combine_mudata."""

import anndata as ad
import dataset_metadata
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse


def make_mudata(path, mods=("rna", "prot")):
  rng = np.random.default_rng(0)
  cells = [f"cell{i}" for i in range(10)]
  # a protein named like a gene, which must not be renamed
  var_names = {"rna": ["CD4", "GENE1", "GENE2", "GENE3", "GENE4"], "prot": ["CD4", "CD8", "CD19"], "atac": ["chr1:1-100", "chr1:200-300"]}
  adatas = {}
  for name in mods:
    counts = sparse.csr_matrix(rng.poisson(2, (len(cells), len(var_names[name]))) + 1)
    adatas[name] = ad.AnnData(
      layers={"counts": counts},
      obs=pd.DataFrame({f"{name}_qc": rng.random(len(cells))}, index=cells),
      var=pd.DataFrame({"feature_id": var_names[name], "feature_name": var_names[name]}, index=var_names[name]),
      uns={"source": name},
    )
  mdata = md.MuData(adatas)
  mdata.obs = pd.DataFrame(
    {
      "cell_type": ["t1", "t2"] * 5,
      "batch": ["b1"] * 5 + ["b2"] * 5,
      "author_cell_type": ["T1", "T2"] * 5,
      "organism": ["Homo sapiens"] * 6 + ["Mus musculus"] * 4,
      "organism_ontology_term_id": ["NCBITaxon:9606"] * 6 + ["NCBITaxon:10090"] * 4,
    },
    index=cells,
  )
  mdata.uns = dataset_store(mdata.obs)
  mdata.write_zarr(path)
  return mdata


def dataset_store(obs):
  """A valid dataset store for `obs`, with list values and an annotation column."""
  par = {
    "dataset_id": "test",
    "dataset_name": "Test",
    "dataset_summary": "A test dataset.",
    "dataset_description": "A small multimodal dataset for tests.",
    "dataset_url": "https://example.org/test",
    "dataset_reference": ["10.1000/one", "10.1000/two"],
    "dataset_source_id": ["geo:GSE1"],
    "dataset_license": "CC-BY-4.0",
    "dataset_license_url": "https://creativecommons.org/licenses/by/4.0/",
    "dataset_data_access": "open",
    "dataset_genome_reference": "GRCh38",
    "dataset_gene_annotation": "not_reported",
    "dataset_cell_filtering": "author_filtered",
    "counts_source": "author",
    "counts_source_description": "The authors counted the reads.",
    "batch_source": "author",
    "batch_source_description": "A batch is a donor.",
    "cell_type_source": "author",
    "cell_type_method": "manual",
    "cell_type_source_description": "The authors annotated the cell types.",
    "annotation_columns": ["author_cell_type"],
    "annotation_columns_source": ["author"],
    "annotation_columns_method": ["both"],
    "annotation_columns_source_description": ["The cell types as the authors named them."],
  }
  return dataset_metadata.dataset_store(par, obs)
