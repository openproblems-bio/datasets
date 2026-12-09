workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

// The arguments of `loader`, as `fromState`: each takes the value of the argument of this workflow with the same name,
// unless `renamed` names another key of the state. The arguments in `fixed` are left out, for `args` to set. Fails when
// the loader has another argument that this workflow lacks, so that an argument added to the loader is not left unset.
def loaderArguments(loader, renamed, fixed = []) {
  def available = meta.config.allArguments.collect { it.plainName }
  def names = loader.config.allArguments.findAll { it.direction == "input" }.collect { it.plainName } - fixed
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

    // load the experiment as a raw spatial dataset
    | allen_brain_cell_atlas_merfish.run(
      fromState: loaderArguments(allen_brain_cell_atlas_merfish, ["dataset_id": "id"]),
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
