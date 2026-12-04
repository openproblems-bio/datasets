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

    // load the experiment as a raw spatial dataset
    | allen_brain_cell_atlas_merfish.run(
      fromState: [
        "mouse": "mouse",
        "experiment_id": "experiment_id",
        "abca_version": "abca_version",
        "base_url": "base_url",
        "abc_url": "abc_url",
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
        "tissue_ontology_term_id": "tissue_ontology_term_id"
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
