#ifndef VALLIS_HEALTH_RESULT_H
#define VALLIS_HEALTH_RESULT_H

#include <limits>
#include <string>
#include <vector>

namespace vallis::chem::health {

// windows.h, reached through OpenEye's oetime.h, defines ERROR. Save and remove
// it around the enums so this header compiles regardless of include order, then
// restore it so including the header never changes the caller's macros.
#pragma push_macro("ERROR")
#undef ERROR

/// \brief How serious a single finding is.
enum class Severity { INFO, WARNING, ERROR };

/// \brief Overall outcome of an assessment, from best to worst.
///
/// ERROR is reserved for a suite child that threw; it is never derived from
/// findings.
enum class Status { NOT_APPLICABLE, PASS, WARN, FAIL, ERROR };

#pragma pop_macro("ERROR")

/// \brief What a finding refers to, which decides how it is drawn.
enum class FindingKind { ATOM, BOND, ANGLE, TORSION, CONTACT, LINK, GROUP, RESIDUE };

/// \brief Why an atom is listed in a finding.
enum class AtomRole {
    SUBJECT, ///< At fault: coloured, and counted in severity rollups.
    CONTEXT, ///< Locates or defines the problem but is not at fault.
    PARTNER, ///< The other end of an interaction that should exist.
};

/// \brief A named position, in the molecule's coordinate frame.
struct Point {
    std::string name; ///< What the position is, e.g. "ideal_cb".
    double x = 0.0;   ///< Angstroms.
    double y = 0.0;   ///< Angstroms.
    double z = 0.0;   ///< Angstroms.
};

/// \brief Identifies an atom by copied values, so results outlive the molecule.
struct AtomRef {
    unsigned int atom_idx = 0;         ///< OpenEye atom index.
    std::string atom_name;             ///< Atom name.
    std::string residue_name;          ///< Residue name.
    std::string chain_id;              ///< Chain identifier.
    int residue_number = 0;            ///< Residue number.
    std::string insert_code;           ///< Empty when the residue has none.
    std::string alt_loc;               ///< Empty when the atom has none.
    AtomRole role = AtomRole::SUBJECT; ///< Why the atom is listed.
};

/// \brief A named number. Names are unique within the vector that holds them.
struct Metric {
    std::string name;   ///< Name of the number.
    double value = 0.0; ///< The number.
};

/// \brief One problem, or one noteworthy observation, at specific atoms.
///
/// ``observed``, ``expected``, and ``deviation`` are NaN when not meaningful
/// for the finding's code.
struct Finding {
    std::string code;                   ///< Stable identifier, e.g. "bond_length_outlier".
    Severity severity = Severity::INFO; ///< How serious it is.
    std::string message;                ///< Human-readable; names the residue and atoms.
    std::vector<AtomRef> atoms;         ///< The atoms it names, each with its role.
    double observed = std::numeric_limits<double>::quiet_NaN(); ///< Value found in the structure.
    double expected = std::numeric_limits<double>::quiet_NaN(); ///< Value it should have.
    /// Size of the problem, such as a Z score or an overlap.
    double deviation = std::numeric_limits<double>::quiet_NaN();
    std::vector<Metric> details;                 ///< Extra numbers, e.g. phi and psi.
    FindingKind kind = FindingKind::ATOM;        ///< What the finding refers to.
    std::vector<std::string> missing_atom_names; ///< Set by missing_atoms only.
    std::vector<Point> points;                   ///< Named positions, e.g. "ideal_cb".
};

/// \brief The outcome of running one assessment or suite.
struct Result {
    std::string assessment;                 ///< GetName() of the producer.
    Status status = Status::NOT_APPLICABLE; ///< Overall outcome.
    std::string message;                    ///< Set for ERROR and NOT_APPLICABLE.
    std::vector<Metric> metrics;            ///< Numbers that summarize the structure.
    std::vector<Finding> findings;          ///< The problems found by this assessment itself.
    std::vector<Result> children;           ///< Filled only by suites.
};

/// \brief Return the worse of two statuses, by declaration order.
Status worst_status(Status a, Status b);

} // namespace vallis::chem::health

#endif // VALLIS_HEALTH_RESULT_H
