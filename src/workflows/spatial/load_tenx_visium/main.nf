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

    // load the space ranger output as a raw spatial dataset
    | tenx_visium.run(
      fromState: [
        "input_expression": "input_expression",
        "input_spatial": "input_spatial",
        "stain": "stain",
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
