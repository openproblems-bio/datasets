workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

// The state that a loader takes: every argument of the loader that the workflow has, by name, and the id as
// `dataset_id`. A loader argument that the workflow lacks is an error rather than left out, so that an argument
// added to the loader, such as a field of the dataset metadata, cannot be dropped on the way.
def loaderState(loader, state) {
  def workflowArguments = meta.config.allArguments.collect{ it.plainName }
  def arguments = loader.config.allArguments.collect{ it.plainName } - ["dataset_id", "output"]
  def missing = arguments - workflowArguments
  if (missing) {
    error "Workflow '${meta.config.name}' does not have the arguments ${missing} of loader '${loader.config.name}'"
  }
  state.subMap(arguments) + [dataset_id: state.id]
}

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    // a moving release would give a different dataset for the same parameters
    | map{ id, state ->
      if (!state.input_uri && !(state.census_version ==~ /\d{4}-\d{2}-\d{2}/)) {
        error "Dataset '${id}': --census_version must be the date of a Census release, got '${state.census_version}'"
      }
      [id, state]
    }

    // fetch data from the CELLxGENE Census
    | cellxgene_census.run(
      fromState: { id, state -> loaderState(cellxgene_census, state) },
      toState: ["output_raw": "output"]
    )

    // subsample if so desired
    | subsample.run(
      runIf: { id, state -> state.do_subsample },
      fromState: [
        "input": "output_raw",
        "n_obs": "n_obs",
        "n_vars": "n_vars",
        "keep_features": "keep_features",
        "keep_cell_type_categories": "keep_cell_type_categories",
        "keep_batch_categories": "keep_batch_categories",
        "even": "even",
        "seed": "seed"
      ],
      args: [output_mod2: null],
      toState: ["output_raw": "output"]
    )

    // fail before publishing anything that does not match the raw format
    | validate_dataset.run(
      fromState: ["input_raw": "output_raw"],
      toState: { id, output, state -> state }
    )

    | setState(["output_raw"])

  emit:
  output_ch
}
