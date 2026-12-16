# A row pattern looks at most two bonds past the bond, and a qualifier beyond that is checked as far as allowed

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 12)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish; plan docs/hyperpowers/plans/2026-11-25-ligand-geometry-assessments.md removed at finish

## Decision

**A row pattern looks at most two bonds past the bond, and a qualifier
beyond that is checked as far as allowed.** A recursive SMARTS part on
atom 1 or atom 2 may reach two bonds; on any other atom, one bond or a
single ring. A row whose printed qualifier lies beyond this reach, such
as "C,H-subst." on far ring atoms or `C*` on a carbon two bonds out,
stays usable: the qualifier is written as far as the reach allows and
the farther atoms are left unconstrained. The owner decided both during
Plan 1 (2026-11-22 and 2026-11-23). Rejected: marking such rows unusable
(it would drop most ring and substituted rows); unlimited recursion (the
working copy's neighbourhood and the review of each pattern both rest on
a fixed reach).

## What implementation changed

From 2026-11-25-ligand-geometry-assessments.md: No change.
