import sys
from pathlib import Path

import geopandas as gpd
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel
from spatialdata.transformations import Identity

## VIASH START
par = {
  "mouse": "mouse1_coronal",
  "experiment_id": "220422_wb3_co1_1B_6z18R_merfish5",
  "abca_version": "20231215",
  "base_url": "https://download.brainimagelibrary.org/29/3c/293cc39ceea87f6d",
  "abc_url": "https://allen-brain-cell-atlas.s3-us-west-2.amazonaws.com",
  "dataset_id": "allen_brain_cell_atlas/merfish/mouse1_coronal",
  "dataset_name": "Allen Brain Cell Atlas MERFISH mouse 1 coronal",
  "dataset_summary": "One coronal experiment of the Zhuang lab whole mouse brain MERFISH atlas.",
  "dataset_description": "One coronal experiment of the Zhuang lab whole mouse brain MERFISH atlas.",
  "dataset_url": "https://example.org",
  "dataset_reference": None,
  "dataset_source_id": None,
  "dataset_source_version": None,
  "dataset_license": "NOASSERTION",
  "dataset_license_url": None,
  "dataset_data_access": "not_applicable",
  "dataset_genome_reference": "not_applicable",
  "dataset_gene_annotation": "not_reported",
  "dataset_gene_panel": None,
  "dataset_cell_filtering": "not_reported",
  "annotation_columns": ["cell_type_class", "cell_type_supertype", "cell_type_cluster"],
  "annotation_columns_source": ["author", "author", "author"],
  "annotation_columns_method": ["unknown", "unknown", "unknown"],
  "annotation_columns_source_description": ["Placeholder.", "Placeholder.", "Placeholder."],
  "counts_source": "author",
  "counts_source_description": "Placeholder.",
  "batch_source": None,
  "batch_source_description": None,
  "cell_type_source": "author",
  "cell_type_method": "unknown",
  "cell_type_source_description": "Placeholder.",
  "image_source": "author",
  "image_source_description": "Placeholder.",
  "he_image_source": None,
  "he_image_source_description": None,
  "transcripts_source": "author",
  "transcripts_source_description": "Placeholder.",
  "nucleus_segmentation_source": None,
  "nucleus_segmentation_method": None,
  "nucleus_segmentation_source_description": None,
  "cell_segmentation_source": "author",
  "cell_segmentation_method": "unknown",
  "cell_segmentation_source_description": "Placeholder.",
  "transcript_assignment_source": None,
  "transcript_assignment_method": None,
  "transcript_assignment_source_description": None,
  "positions_source": None,
  "positions_source_description": None,
  "spatial_domain_source": None,
  "spatial_domain_method": None,
  "spatial_domain_source_description": None,
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": "MERFISH",
  "assay_ontology_term_id": "EFO:0008992",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE
# the functions of the loader, in a module of their own: see its docstring
from abc_merfish import (
  DATA_DIRS,
  MICROMETERS_PER_PIXEL,
  MOUSE_TO_ABCA_ID,
  argument_problems,
  fetch,
  join,
  log,
  make_table,
  make_transcripts,
  place_tiles,
  read_annotations,
  read_cells,
  read_genes,
  read_other_tiles,
  read_transcripts,
  stitched_image,
  transformation,
  with_loader_sources,
)


def main(par, meta):
  spatialdata_utils.raise_problems(argument_problems(par), "The arguments are invalid:")
  mouse, experiment_id = par["mouse"], par["experiment_id"]
  base, abc = par["base_url"].rstrip("/"), par["abc_url"].rstrip("/")
  abca_id = MOUSE_TO_ABCA_ID[mouse]
  output = Path(par["output"]).resolve()
  output.parent.mkdir(parents=True, exist_ok=True)

  # downloads go next to the output, on the same volume, and are removed afterwards
  with spatialdata_utils.temporary_directory(output.parent, ".abc_merfish_") as work:
    log(f"Reading the experiment metadata of '{experiment_id}' ({mouse})")
    counts, polygons, fovs, prefix, frames = read_cells(base, mouse, experiment_id, work)

    log("Reading the ABC cell and gene metadata")
    abc_dir = join(abc, "metadata", abca_id, par["abca_version"])
    annotations = read_annotations(
      fetch(join(abc_dir, "views", "cell_metadata_with_cluster_annotation.csv"), work), counts.obs_names
    )
    n_annotated = int(annotations["cell_type"].notna().sum())
    log(f"{n_annotated} of {counts.n_obs} cells have an annotation in {abca_id}")
    if n_annotated == 0:
      raise ValueError(
        f"None of the {counts.n_obs} cells has an annotation in {abca_id}, "
        "the mouse may be mapped to the wrong ABC dataset"
      )
    genes = read_genes(fetch(join(abc_dir, "gene.csv"), work))

    # the fields of view with the most cells first, for the check of the placement
    log("Reading the DAPI frames of the fields of view with the most cells")
    order = counts.obs["fov"].astype(int).value_counts().reindex(fovs.index).fillna(0)
    order = order.sort_values(ascending=False, kind="stable").index.tolist()
    tile_dir = Path(work) / "tiles"
    tile_dir.mkdir()
    image_url = join(base, DATA_DIRS[mouse], experiment_id, "data")
    naming, first, mosaic = place_tiles(image_url, prefix, frames, fovs, polygons, order, tile_dir)

    # the transcripts are checked against the mosaic before the bulk of the frames is read
    log("Reading the transcripts")
    spots = read_transcripts(
      fetch(join(base, "processed_data", "decoded_spots", mouse, f"spots_{experiment_id}.csv"), work), mosaic, polygons
    )

    log("Reading the other DAPI frames")
    tiles = read_other_tiles(image_url, prefix, naming, frames, order, tile_dir, first, mosaic)

    not_genes = ~spots["feature_name"].isin(counts.var_names)
    log(
      f"{int(not_genes.sum())} transcripts of {spots.loc[not_genes, 'feature_name'].nunique()} features that are not "
      "genes of the table, such as blanks"
    )

    # the image is global, the polygons and transcripts are in micrometers
    sdata = SpatialData(
      images={"image": Image2DModel.parse(
        stitched_image(tiles, mosaic),
        dims=("c", "y", "x"),
        c_coords=["DAPI"],
        scale_factors=[2, 2, 2, 2],
        transformations={"global": Identity()},
      )},
      shapes={"cell_boundaries": ShapesModel.parse(
        gpd.GeoDataFrame(geometry=polygons), transformations={"global": transformation(mosaic)}
      )},
      points={"transcripts": make_transcripts(spots, mosaic)},
      tables={TABLE: make_table(counts, annotations, polygons, genes, mosaic, par)},
    )
    spatialdata_utils.set_dataset_attrs(sdata, with_loader_sources(par), micrometers_per_unit=MICROMETERS_PER_PIXEL)
    spatialdata_utils.check_store(sdata, "The store is inconsistent:")
    print(sdata, flush=True)
    log(f"Writing to '{par['output']}'")
    spatialdata_utils.write(sdata, output)

    # the image is computed lazily from the tiles in the temporary directory: drop it before they are removed
    del sdata

  log("Done")


if __name__ == "__main__":
  main(par, meta)
