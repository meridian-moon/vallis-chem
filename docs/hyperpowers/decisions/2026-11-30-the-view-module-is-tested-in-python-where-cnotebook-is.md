# The view module is tested in Python where cnotebook is installed, and checked by eye in the demo notebook

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-30-finding-locations-design.md (decision 10)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-30-finding-locations.md removed at finish

## Decision

**The view module is tested in Python where cnotebook is installed, and
checked by eye in the demo notebook.** `tests/python/test_view.py` skips
without cnotebook, so CI, which does not install the extra, skips it. The
notebook is where the drawings are inspected; it does not replace tests.
Rejected: adding cnotebook to the `dev` extra (CI would install a viewer
stack it cannot render).

## What implementation changed

No change.
