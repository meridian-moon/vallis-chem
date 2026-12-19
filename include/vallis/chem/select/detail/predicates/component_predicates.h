/**
 * @file component_predicates.h
 * @brief Molecular component predicates (protein, ligand, water, etc.).
 *
 * These predicates classify atoms based on their molecular context,
 * using the Tagger system for residue-based classification.
 */

#ifndef VALLIS_SELECT_DETAIL_PREDICATES_COMPONENT_PREDICATES_H
#define VALLIS_SELECT_DETAIL_PREDICATES_COMPONENT_PREDICATES_H

#include "vallis/chem/select/predicate.h"

namespace vallis::chem::select::detail {

/**
 * @brief Matches atoms in protein (amino acid) residues.
 *
 * Uses standard three-letter amino acid codes including common
 * protonation states (HID, HIE, HIP) and modifications.
 */
class ProteinPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "protein"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::PROTEIN; }
};

/**
 * @brief Matches atoms in small molecule ligands.
 *
 * A ligand is any residue that is not classified as protein, nucleic
 * acid, water, solvent, or cofactor. This is the default classification
 * for unknown residue names.
 */
class LigandPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "ligand"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::LIGAND; }
};

/**
 * @brief Matches atoms in water molecules.
 *
 * Recognizes common water residue names: HOH, WAT, H2O, DOD, TIP, TIP3, SPC.
 */
class WaterPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "water"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::WATER; }
};

/**
 * @brief Matches atoms in solvent molecules (water + common solvents).
 *
 * Includes water plus common organic solvents: DMSO, DMF, acetonitrile,
 * methanol, ethanol, isopropanol, glycerol, PEG, ethylene glycol.
 */
class SolventPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "solvent"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::SOLVENT; }
};

/**
 * @brief Matches atoms in organic molecules.
 *
 * Organic atoms are carbon-containing atoms (or atoms bonded to carbon)
 * that are not part of protein or nucleic acid residues.
 */
class OrganicPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "organic"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::ORGANIC; }
};

/**
 * @brief Matches protein backbone atoms (N, CA, C, O).
 *
 * Only matches atoms in protein residues with backbone atom names.
 */
class BackbonePredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "backbone"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::BACKBONE; }
};

/**
 * @brief Matches protein sidechain atoms.
 *
 * Matches atoms in protein residues that are not backbone atoms
 * (N, CA, C, O) or terminal oxygen (OXT).
 */
class SidechainPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "sidechain"; }
    [[nodiscard]] PredicateType Type() const override {
        return PredicateType::BACKBONE;
    } // Reuses type
};

/**
 * @brief Matches atoms in terminal capping groups (ACE, NME).
 *
 * Selects atoms in residues named ACE (acetyl) or NME (N-methyl amide).
 * These residues remain classified as PROTEIN in the Tagger; this keyword
 * is a convenience for selecting or excluding caps specifically.
 */
class CappingPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "capping"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::CAPPING; }
};

/**
 * @brief Matches metal ions.
 *
 * Uses atomic number ranges to identify common biologically relevant
 * metals: alkali metals, alkaline earth metals, and transition metals.
 */
class MetalPredicate : public Predicate {
public:
    bool Evaluate(Context& ctx, const OEChem::OEAtomBase& atom) const override;
    [[nodiscard]] std::string ToCanonical() const override { return "metal"; }
    [[nodiscard]] PredicateType Type() const override { return PredicateType::METAL; }
};

} // namespace vallis::chem::select::detail

#endif // VALLIS_SELECT_DETAIL_PREDICATES_COMPONENT_PREDICATES_H
