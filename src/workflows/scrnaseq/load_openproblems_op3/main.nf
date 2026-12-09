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

    // fetch data from OP3 dataset
    | openproblems_op3.run(
      fromState: { id, state -> loaderState(openproblems_op3, state) },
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
