#ifndef VALLIS_DESCRIPTOR_PROPERTIES_H
#define VALLIS_DESCRIPTOR_PROPERTIES_H

#include <cstdint>

#include <oechem.h>

namespace vallis::chem::descriptor {

namespace detail {

/// \brief Return whether an atom is a hydrogen (atomic number 1).
bool is_hydrogen(const OEChem::OEAtomBase& atom);

/// \brief Return the default (most-abundant-isotope) isotopic mass for an element.
double default_isotopic_mass(std::uint32_t atomic_number);

/// \brief Return an atom's exact isotopic mass (respecting an explicit isotope).
double atom_exact_mass(const OEChem::OEAtomBase& atom);

/// \brief Return the standard molecular weight excluding all hydrogen mass.
///
/// Computed as :cpp:func:`standard_molecular_weight` minus the total hydrogen
/// count (implicit plus explicit) times the average mass of hydrogen. This
/// reproduces RDKit's ``HeavyAtomMolWt`` descriptor, which subtracts the average
/// hydrogen mass rather than summing only heavy-atom masses.
///
/// \param mol Molecule to weigh.
/// \returns Standard molecular weight with all hydrogen mass removed.
double heavy_atom_standard_weight(const OEChem::OEMolBase& mol);

} // namespace detail

/// \brief Return the exact (monoisotopic) molecular weight of a molecule.
///
/// The weight sums each atom's exact isotopic mass. For heavy atoms the
/// mass of their implicit and explicit hydrogens is added using the default
/// isotopic mass of hydrogen. Explicit hydrogen atoms contribute their own
/// exact isotopic mass. This reproduces Mordred's ``MW`` descriptor.
///
/// \param mol Molecule to weigh.
/// \returns Sum of per-atom exact masses including bonded hydrogens.
double exact_molecular_weight(const OEChem::OEMolBase& mol);

/// \brief Return the average molecular weight per atom.
///
/// Computed as :cpp:func:`exact_molecular_weight` divided by
/// :cpp:func:`total_atom_count` (heavy plus all hydrogens). This reproduces
/// Mordred's ``AMW`` descriptor.
///
/// \param mol Molecule to weigh.
/// \returns Average atomic weight, or 0.0 when the molecule has no atoms.
double average_molecular_weight(const OEChem::OEMolBase& mol);

/// \brief Return the standard (average-isotope) molecular weight.
///
/// Sums each atom's standard average atomic weight (respecting an explicit
/// isotope, which uses that isotope's mass instead) and adds the average mass of
/// every implicit and explicit hydrogen. This reproduces RDKit's ``MolWt``
/// descriptor. It differs from :cpp:func:`average_molecular_weight`, which is
/// exact-mass divided by atom count (Mordred's ``AMW``).
///
/// \param mol Molecule to weigh.
/// \returns Sum of per-element average masses including bonded hydrogens.
double standard_molecular_weight(const OEChem::OEMolBase& mol);

/// \brief Return the number of heavy (non-hydrogen) atoms.
///
/// \param mol Molecule to count.
/// \returns Count of atoms whose atomic number is not hydrogen.
std::uint64_t heavy_atom_count(const OEChem::OEMolBase& mol);

/// \brief Return the total atom count including hydrogens.
///
/// Counts heavy atoms plus their implicit and explicit hydrogens. This
/// reproduces Mordred's ``nAtom`` descriptor.
///
/// \param mol Molecule to count.
/// \returns Count of heavy atoms and all hydrogens.
std::uint64_t total_atom_count(const OEChem::OEMolBase& mol);

/// \brief Round a topological polar surface area value to two decimals.
///
/// Reproduces Mordred's ``TopoPSA`` rounding of ``std::round(value * 100) /
/// 100``. Sharing this helper keeps Mordred's ``TopoPSA`` and the OpenEye
/// ``TopologicalPSA`` column identical by construction.
///
/// \param value Raw polar surface area from ``OEGet2dPSA``.
/// \returns Value rounded to two decimal places.
double round_topological_psa(double value);

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_PROPERTIES_H
