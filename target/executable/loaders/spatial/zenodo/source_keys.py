"""Account for every key of a source dataset, so that a loader does not lose an annotation without saying so.

A loader lists what it does with the keys of its source, per slot (such as `obs`, `var` or `uns`): `KEPT` says where
it stores a key, `DROPPED` why it leaves a key out. `check` fails on a key that is in neither. This module only uses
the standard library.
"""

SLOTS = ("obs", "var", "uns", "obsm", "varm", "obsp", "varp", "layers")


def keys(adata, slots=SLOTS):
  """The keys of each slot of an AnnData object (the columns of `obs` and `var`), as `{slot: [key, ...]}`.

  `X` is not a key: anndata lists it among the layers as `None` from version 0.12, which is left out.
  """
  return {slot: sorted(str(key) for key in getattr(adata, slot).keys() if key is not None) for slot in slots}


def problems(found, kept, dropped):
  """What is wrong with how a loader accounts for the keys `found` in its source (`{slot: [key, ...]}`), given the
  keys it keeps (`{slot: {key: where it is stored}}`) and those it drops (`{slot: {key: reason}}`); one message each.
  """
  messages = []
  for slot, names in found.items():
    for name in names:
      if name not in kept.get(slot, {}) and name not in dropped.get(slot, {}):
        messages.append(f"{slot}['{name}'] of the source is neither kept nor dropped")
  for slot in sorted({*kept, *dropped}):
    for name in sorted(set(kept.get(slot, {})) & set(dropped.get(slot, {}))):
      messages.append(f"{slot}['{name}'] of the source is both kept and dropped")
    for name, reason in dropped.get(slot, {}).items():
      if not isinstance(reason, str) or not reason.strip():
        messages.append(f"{slot}['{name}'] of the source is dropped without a reason")
  return messages


def check(found, kept, dropped):
  """Raise a `ValueError` that lists the `problems`, so a source that gained a key stops the loader."""
  messages = problems(found, kept, dropped)
  if messages:
    raise ValueError(
      "The loader does not account for every key of its source; add each to KEPT or DROPPED:\n"
      + "\n".join(f"- {message}" for message in messages)
    )
