workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    // load the h5ad file as a raw spatial dataset
    | zenodo.run(
      fromState: [
        "input": "input",
        "counts_layer": "counts_layer",
        "coordinate_key": "coordinate_key",
        "obs_names_pattern": "obs_names_pattern",
        "stain": "stain",
        "observation_unit": "observation_unit",
        "radius": "radius",
        "micrometers_per_unit": "micrometers_per_unit",
        "cell_type_column": "cell_type_column",
        "cell_type_source": "cell_type_source",
        "cell_type_missing": "cell_type_missing",
        "input_labels": "input_labels",
        "labels_column": "labels_column",
        "spatial_domain_column": "spatial_domain_column",
        "spatial_domain_source": "spatial_domain_source",
        "obs_columns": "obs_columns",
        "dataset_id": "id",
        "dataset_name": "dataset_name",
        "dataset_url": "dataset_url",
        "dataset_reference": "dataset_reference",
        "dataset_summary": "dataset_summary",
        "dataset_description": "dataset_description",
        "organism": "organism",
        "organism_ontology_term_id": "organism_ontology_term_id",
        "assay": "assay",
        "assay_ontology_term_id": "assay_ontology_term_id",
        "tissue": "tissue",
        "tissue_ontology_term_id": "tissue_ontology_term_id",
        "spot_filter_min_genes": "spot_filter_min_genes",
        "spot_filter_min_counts": "spot_filter_min_counts",
        "gene_filter_min_spots": "gene_filter_min_spots",
        "gene_filter_min_counts": "gene_filter_min_counts",
        "remove_mitochondrial": "remove_mitochondrial"
      ],
      toState: ["output_raw": "output"]
    )

    // crop if so desired
    | crop_spatial.run(
      runIf: { id, state -> state.do_crop },
      fromState: [
        "input": "output_raw",
        "min_x": "crop_min_x",
        "max_x": "crop_max_x",
        "min_y": "crop_min_y",
        "max_y": "crop_max_y"
      ],
      toState: ["output_raw": "output"]
    )

    // fail before publishing anything that does not match the raw spatial format
    | validate_dataset.run(
      fromState: ["input_spatial_raw": "output_raw"],
      toState: { id, output, state -> state }
    )

    | setState(["output_raw"])

  emit:
  output_ch
}
