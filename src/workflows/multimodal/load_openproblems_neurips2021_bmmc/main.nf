workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

// The arguments of `loader`, as `fromState`: each takes the value of the argument of this workflow with the same name,
// unless `renamed` names another key of the state. Fails when the loader has an argument that this workflow lacks, so
// that an argument added to the loader is not left unset.
def loaderArguments(loader, renamed) {
  def available = meta.config.allArguments.collect { it.plainName }
  def names = loader.config.allArguments.findAll { it.direction == "input" }.collect { it.plainName }
  def missing = names - renamed.keySet() - available
  assert missing.isEmpty() :
    "Workflow '${meta.config.name}' has no argument for ${missing.join(', ')} of '${loader.config.name}'"
  return names.collectEntries { name -> [name, renamed.containsKey(name) ? renamed[name] : name] }
}

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    | decompress_gzip.run(
      fromState: ["input": "input"],
      toState: ["input_decompressed": "output"]
    )

    | openproblems_neurips2021_bmmc.run(
      fromState: loaderArguments(openproblems_neurips2021_bmmc, ["input": "input_decompressed", "dataset_id": "id"]),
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
      fromState: ["input_multimodal_raw": "output_raw"],
      toState: { id, output, state -> state }
    )

    | setState(["output_raw"])

  emit:
  output_ch
}
