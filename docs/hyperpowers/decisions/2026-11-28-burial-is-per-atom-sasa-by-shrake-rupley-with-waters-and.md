# Burial is per-atom SASA by Shrake-Rupley, with waters and hydrogens left out, buried at 1.0 Å² or less

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 5)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Burial is per-atom SASA by Shrake-Rupley, with waters and hydrogens
left out, buried at 1.0 Å² or less.** Each assessed atom's sphere carries
960 points; a point is exposed when no shielding atom's probe-expanded
sphere covers it. The probe radius is 1.4 Å. Waters stand for solvent and
do not shield; hydrogens do not shield, so burial does not depend on
whether the structure has hydrogens. The threshold is a choice, not a
published value: with 960 points one point on an oxygen's probe sphere is
about 0.1 Å², so 1.0 Å² is about ten exposed points and one stray point
does not change the answer. This departs from McDonald & Thornton in two
ways. They call an atom buried at zero accessibility (Lee & Richards, 1971,
computed by ACCESS with a 1.4 Å probe), and they compute accessibility for
each chain alone, without ligands, waters or other chains, because they
studied hydrogen bonding within a folded chain. Here other chains, ligands
and metals shield: an atom buried at a chain interface or under a ligand
has no solvent to bond to, and per-chain burial would call it exposed and
never test it. Rejected: OESpicoli's accessible surface (a
surface triangulated on a 0.5 Å grid gives approximate per-atom areas, and
it adds an OpenEye library the wheel must carry on every platform); an
occlusion or neighbor-count measure (its thresholds are empirical and would
be calibrated against SASA anyway); depth below the molecular surface (it
needs a molecular-surface calculation for a quantity no simpler to explain);
a threshold of 0 Å², as in the paper (one exposed point would decide the
answer; `max_buried_sasa` can still be set to 0); per-chain burial, as in
the paper (interface and ligand-covered atoms would never be tested).

## What implementation changed

No change.
