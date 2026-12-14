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

// how the annotations of `vannan2025_annotations` are read, and the arguments of `load_tenx_xenium` that this sets;
// the lineages are kept as `cell_type_lineage`, which `--annotation_columns` can give a source
ANNOTATION_ARGUMENTS = [cell_type_column: "cell_type", obs_columns: ["cell_type_lineage"]]
FIXED = ["cell_id_column", "cell_type_column", "cell_type_missing", "obs_columns"]

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    // get the cell types of the sample
    | vannan2025_annotations.run(
      fromState: [
        "input": "input_rds",
        "sample": "sample"
      ],
      toState: ["annotations": "output"]
    )

    // load the xenium output with those cell types, crop if so desired, and validate
    | load_tenx_xenium.run(
      fromState: loaderArguments(load_tenx_xenium, ["input_annotations": "annotations"], FIXED),
      args: ANNOTATION_ARGUMENTS,
      toState: ["output_raw": "output_raw"]
    )

    | setState(["output_raw"])

  emit:
  output_ch
}
