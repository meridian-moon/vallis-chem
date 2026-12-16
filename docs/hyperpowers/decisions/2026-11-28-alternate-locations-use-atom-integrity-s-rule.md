# Alternate locations use `atom_integrity`'s rule

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 10)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Alternate locations use `atom_integrity`'s rule.** Two atoms can be
present together when either has a blank alternate-location code or both
have the same code. Atoms that cannot be present together are never
partners and never shield each other. Each hydrogen-bond test and each SASA
calculation runs in one conformer view: blank atoms plus the atoms of at
most one non-blank code, so no test mixes conformer A with conformer B. An
atom is satisfied when any view satisfies it, and buried only when every
view buries it; both err toward fewer findings. A code names one
structure-wide conformer, as in the PDB convention and in `atom_integrity`,
so A at residue 4 is never combined with B at residue 8. Rejected: an
occupancy cutoff (MolHealth does not use occupancy, and the rule above
already keeps conformer A away from conformer B); treating each residue's
alternate sites as independent and combining codes across sites (it
contradicts `atom_integrity`'s rule, and the combinations grow
exponentially with the number of sites).

## What implementation changed

The spec's rule for SASA views changed during the final whole-branch review. A blank target's views in `solvent_accessible_areas` (`src/geometry/sasa.cpp`) are now the non-blank codes among the spheres whose probe-expanded spheres overlap the target's own, not every code found anywhere in the structure. With whole-file codes, a single far atom carrying a new code (an altloc C carbon placed 500 Å from the protein in 1A6M) left every nearby A/B atom out of that view and made 25 buried polar atoms look exposed. The spec's Conformer views section was edited to match, the plan carries a dated `Correction` for decision 10, and the SASA tests gained a near-A/far-B case. The 1A6M pinned `n_buried` for the altloc case moved from 229 to 230. The hydrogen-bond views, the `atom_integrity` compatibility rule, and the "satisfied in any view, buried only in every view" rule are unchanged.
