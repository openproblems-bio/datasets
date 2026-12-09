"""Which LaminDB instance the scripts of this repository may write to.

Staging is the default. Production is public and other repositories pin its artifacts, so
writing anywhere but staging needs `ALLOW_INSTANCE=1`. Standard library only, so scripts can
check this before they import lamindb.
"""

import os

STAGING = "openproblems-bio/openproblems-staging"
PRODUCTION = "openproblems-bio/openproblems"


def resolve_instance(instance=None):
  """The instance to write to: `instance`, $LAMIN_INSTANCE or staging; anything but staging needs ALLOW_INSTANCE=1."""
  instance = instance or os.environ.get("LAMIN_INSTANCE") or STAGING
  if instance != STAGING and os.environ.get("ALLOW_INSTANCE") != "1":
    raise ValueError(f"Refusing to publish to '{instance}', set ALLOW_INSTANCE=1 if you mean it")
  return instance


def check_connected(connected, instance=None):
  """Make sure lamindb is connected to `connected`, the instance resolve_instance() selects."""
  expected = resolve_instance(instance)
  if connected == expected:
    return expected
  if expected == STAGING:
    raise RuntimeError(
      f"lamindb is connected to '{connected}' (the .lamin dev-dir in the repository root), but $LAMIN_INSTANCE "
      f"selects '{STAGING}' (the default). To write to '{connected}', set LAMIN_INSTANCE={connected} "
      f"ALLOW_INSTANCE=1; otherwise point .lamin/current_instance back at '{STAGING}'."
    )
  other = "unset LAMIN_INSTANCE" if connected == STAGING else f"set LAMIN_INSTANCE={connected}"
  raise RuntimeError(
    f"$LAMIN_INSTANCE selects '{expected}', but lamindb is connected to '{connected}' (the .lamin dev-dir in the "
    f"repository root). Point .lamin/current_instance at '{expected}', or {other} to write to '{connected}'."
  )
