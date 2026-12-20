#ifndef VALLIS_FINGERPRINT_GENERATOR_H
#define VALLIS_FINGERPRINT_GENERATOR_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>

namespace vallis::chem::fingerprint {

/// \brief A fingerprint method with its options fixed, able to produce every folded form.
///
/// Batch builds (\c Batch::FromReader and the others) call one compute method on many
/// molecules at once from several threads, so an implementation's compute methods must
/// be safe to call concurrently on distinct molecules.
///
/// The return type of \c Fingerprint is written qualified, here and in every override:
/// unqualified, the member's own name would change what \c Fingerprint means inside the
/// class, which GCC rejects.
class Generator {
public:
    Generator() = default;
    virtual ~Generator();

    /// \brief Generate the folded dense binary fingerprint.
    virtual fingerprint::Fingerprint Fingerprint(const OEChem::OEMolBase& mol) const = 0;

    /// \brief Generate the sparse binary fingerprint.
    virtual SparseFingerprint Sparse(const OEChem::OEMolBase& mol) const = 0;

    /// \brief Generate the folded count fingerprint.
    virtual CountFingerprint Count(const OEChem::OEMolBase& mol) const = 0;

    /// \brief Return the spec every \c Fingerprint result carries.
    virtual fingerprint::Spec BinarySpec() const = 0;

    /// \brief Return the spec every \c Sparse result carries.
    virtual fingerprint::Spec SparseSpec() const = 0;

    /// \brief Return the spec every \c Count result carries.
    virtual fingerprint::Spec CountSpec() const = 0;

protected:
    Generator(const Generator&) = default;
    Generator& operator=(const Generator&) = default;
    Generator(Generator&&) = default;
    Generator& operator=(Generator&&) = default;
};

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_GENERATOR_H
