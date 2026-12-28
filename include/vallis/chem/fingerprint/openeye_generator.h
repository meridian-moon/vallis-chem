#ifndef VALLIS_FINGERPRINT_OPENEYE_GENERATOR_H
#define VALLIS_FINGERPRINT_OPENEYE_GENERATOR_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/generator.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>
#include <string>

namespace vallis::chem::fingerprint {

/// \brief A fixed-width fingerprint type of OEGraphSim.
///
/// LINGO is not among them: its width varies from molecule to molecule, so it does not
/// fit in a batch.
enum class OpenEyeType {
    CIRCULAR, ///< Circular environments around each atom.
    TREE,     ///< Trees of bonds.
    PATH,     ///< Linear paths of bonds.
    MACCS,    ///< The 166 MACCS structural keys, which take no options.
};

/// \brief Public options for OpenEye fingerprints.
///
/// \c OpenEyeType::MACCS reads none of the fields but \c type, and a generator refuses
/// one that is set for it.
struct OpenEyeOptions {
    /// Which OEGraphSim fingerprint to make.
    OpenEyeType type = OpenEyeType::CIRCULAR;
    /// Size of the fingerprint in bits. -1 takes OEGraphSim's default for the type.
    int num_bits = -1;
    /// Smallest radius (circular) or number of bonds (tree and path). -1 takes the default.
    int min_distance = -1;
    /// Largest radius (circular) or number of bonds (tree and path). -1 takes the default.
    int max_distance = -1;
    /// OEFPAtomType expression, such as "AtmNum|Arom|Chiral" or "DefaultCircularAtom".
    /// Empty takes the default.
    std::string atom_type;
    /// OEFPBondType expression, such as "Order|Chiral". Empty takes the default.
    std::string bond_type;
};

/// \brief Reusable generator for OEGraphSim's circular, tree, path and MACCS fingerprints.
///
/// The fingerprints are those of \c OEMakeCircularFP, \c OEMakeTreeFP, \c OEMakePathFP and
/// \c OEMakeMACCS166FP, with the spec \c from_openeye gives them. They are binary, so the
/// count forms throw.
///
/// Under a memory-pool mode that is not thread-safe, a batch build with this generator runs
/// on the calling thread alone (see \c Generator::RunsOpenEyeCode).
class OpenEyeGenerator final : public Generator {
public:
    /// \brief Construct a reusable generator, resolving and validating its options.
    ///
    /// OEGraphSim replaces a width or range it does not support with a value of its own and
    /// only prints a warning. The constructor refuses such a value.
    ///
    /// \param options Fingerprint type and parameters.
    /// \throws std::invalid_argument: When \c num_bits is 0, a number is below -1, the
    ///     resolved minimum distance is above the resolved maximum, OpenEye cannot parse
    ///     \c atom_type or \c bond_type, OEGraphSim would replace a value, or an option
    ///     other than \c type is set for \c OpenEyeType::MACCS.
    /// \throws std::runtime_error: When OEGraphSim makes no fingerprint even of methane.
#ifdef SWIG
    explicit OpenEyeGenerator(const OpenEyeOptions& options);
#else
    explicit OpenEyeGenerator(const OpenEyeOptions& options = {});
#endif

    /// \brief Generate the dense binary fingerprint.
    ///
    /// \param mol Molecule to fingerprint.
    /// \returns Dense binary OpenEye fingerprint.
    /// \throws std::invalid_argument: When OEGraphSim makes no fingerprint of \p mol, as for
    ///     an empty molecule.
    fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const override;

    /// \brief Generate the on bits of \c Fingerprint(mol) as a sparse fingerprint.
    ///
    /// OEGraphSim has no unfolded form, so the indices are those of the folded bits.
    ///
    /// \throws std::invalid_argument: As \c Fingerprint.
    SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const override;

    /// \brief Throw, because OpenEye fingerprints hold no counts.
    ///
    /// \throws std::logic_error: Always. The message is "NAME has no count form", where NAME
    ///     is \c BinarySpec().source_type.
    CountFingerprint Count(const OEChem::OEMolBase& mol) const override;

    fingerprint::Spec BinarySpec() const override;
    fingerprint::Spec SparseSpec() const override;

    /// \brief Throw, as \c Count does.
    ///
    /// \throws std::logic_error: Always.
    fingerprint::Spec CountSpec() const override;

    /// \brief Return true: OEGraphSim makes the fingerprints.
    bool RunsOpenEyeCode() const override;

    /// \brief Return the options with every default resolved.
    ///
    /// The numbers are the ones OEGraphSim uses, and \c atom_type and \c bond_type are its
    /// own spelling of the atom and bond types. The fields \c OpenEyeType::MACCS does not
    /// read stay unset.
    const OpenEyeOptions& Options() const;

private:
    OpenEyeOptions options_;
    unsigned int atom_mask_ = 0;
    unsigned int bond_mask_ = 0;
    fingerprint::Spec binary_spec_;
};

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_OPENEYE_GENERATOR_H
