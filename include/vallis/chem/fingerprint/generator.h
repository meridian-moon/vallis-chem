#ifndef VALLIS_FINGERPRINT_GENERATOR_H
#define VALLIS_FINGERPRINT_GENERATOR_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>

namespace vallis::chem::fingerprint {

/// \brief A fingerprint method with its options fixed, able to produce every folded form
/// and, where the method has one, the unfolded count form.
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

    /// \brief Generate the unfolded count fingerprint, whose indices are the method's own
    /// 32-bit feature identifiers.
    ///
    /// The default, for a method without this form, throws. \c MorganGenerator and
    /// \c AtomPairGenerator override it.
    ///
    /// \throws std::logic_error: When the generator has no unfolded count form. The
    ///     message is "NAME has no unfolded count form", where NAME is
    ///     \c BinarySpec().source_type, or "generator" when that is empty.
    virtual CountFingerprint SparseCount(const OEChem::OEMolBase& mol) const;

    /// \brief Return the spec every \c SparseCount result carries.
    ///
    /// An override must accept or reject the generator's options as \c SparseCount does:
    /// a batch build takes its spec first, so a rejection here fails the build before it
    /// reads a record.
    ///
    /// \throws std::logic_error: As \c SparseCount, when the generator has no unfolded
    ///     count form.
    virtual fingerprint::Spec SparseCountSpec() const;

protected:
    Generator(const Generator&) = default;
    Generator& operator=(const Generator&) = default;
    Generator(Generator&&) = default;
    Generator& operator=(Generator&&) = default;
};

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_GENERATOR_H
