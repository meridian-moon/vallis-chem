#ifndef VALLIS_HEALTH_INDEX_H
#define VALLIS_HEALTH_INDEX_H

#include "vallis/chem/health/result.h"

#include <oechem.h>

#include <string>
#include <vector>

namespace vallis::chem::health {

/// \brief A finding with the name of the assessment that produced it.
struct LocatedFinding {
    std::string assessment; ///< `assessment` of the result node holding it, e.g.
                            ///< "bond_lengths".
    Finding finding;
};

/// \brief The worst severity of the findings that name an atom as a subject.
struct AtomSeverity {
    AtomRef atom; ///< The first reference seen for this atom index, with role
                  ///< SUBJECT.
    Severity severity = Severity::INFO;
};

/// \brief The worst severity of the findings located in a residue.
struct ResidueSeverity {
    std::string chain_id;               ///< Chain identifier.
    int residue_number = 0;             ///< Residue number.
    std::string insert_code;            ///< Insertion code; empty when the residue has none.
    std::string residue_name;           ///< Residue name.
    Severity severity = Severity::INFO; ///< The worst severity.
};

/// \brief Findings of a result tree, looked up by location.
///
/// The index copies the findings of the result and of every descendant in
/// depth-first order (a node's own findings, then each child's in order), so it
/// outlives the result. Every method returns findings in that order.
class FindingIndex {
public:
    explicit FindingIndex(const Result& result);

    /// \brief Every finding, in depth-first order.
    std::vector<LocatedFinding> Findings() const;

    /// \brief The findings that list the atom index in any role.
    std::vector<LocatedFinding> ForAtom(unsigned int atom_idx) const;

    /// \brief The findings that list any atom of the residue in any role.
    ///
    /// A residue is identified by chain, residue number and insertion code;
    /// the residue name is not compared.
    std::vector<LocatedFinding> ForResidue(const std::string& chain_id, int residue_number,
                                           const std::string& insert_code = "") const;

    /// \brief One entry per atom that is a SUBJECT of some finding, with the
    /// worst severity among those findings, sorted by atom index.
    std::vector<AtomSeverity> AtomSeverities() const;

    /// \brief One entry per residue that holds a SUBJECT atom of some finding
    /// or any atom of a RESIDUE finding, with the worst severity among those
    /// findings, sorted by chain, residue number and insertion code.
    std::vector<ResidueSeverity> ResidueSeverities() const;

private:
    std::vector<LocatedFinding> findings_;
};

/// \brief What annotate_molecule writes.
struct AnnotationOptions {
    bool by_residue = false;   ///< Give every atom its residue's worst severity too.
    bool write_bfactor = true; ///< Write the severity code to the B-factor.
    bool write_data = true;    ///< Write the health_severity and health_codes tags.
};

/// \brief Write per-atom severity from a result onto the molecule it came from.
///
/// The code is 0 for an atom that is the SUBJECT of no finding, else 1, 2 or 3
/// for the worst of INFO, WARNING and ERROR. Every atom reference in the result
/// is checked against mol before anything is written; atoms the result does not
/// reference are not checked.
///
/// \throws std::invalid_argument if a referenced atom is missing from mol or
///         does not match the result.
void annotate_molecule(OEChem::OEMolBase& mol, const Result& result,
                       const AnnotationOptions& options = {});

} // namespace vallis::chem::health

#endif // VALLIS_HEALTH_INDEX_H
