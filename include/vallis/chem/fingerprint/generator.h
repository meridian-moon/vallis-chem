#ifndef VALLIS_FINGERPRINT_GENERATOR_H
#define VALLIS_FINGERPRINT_GENERATOR_H

#include "vallis/chem/fingerprint/count.h"
#include "vallis/chem/fingerprint/fingerprint.h"
#include "vallis/chem/fingerprint/sparse.h"

#include <oechem.h>

namespace vallis::chem::fingerprint {

/// \brief A fingerprint method with its options fixed, able to produce the binary forms
/// and, where the method has them, a folded count form and an unfolded one with 32-bit or
/// 64-bit indices.
///
/// Batch builds (\c Batch::FromReader and the others) call one compute method on many
/// molecules at once from several threads, so an implementation's compute methods must
/// be safe to call concurrently on distinct molecules. One that calls OpenEye's own
/// algorithms overrides \c RunsOpenEyeCode.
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
    ///
    /// \throws std::logic_error: When the method has no counts, as \c OpenEyeGenerator.
    ///     The message is "NAME has no count form", with NAME as for \c SparseCount.
    virtual CountFingerprint Count(const OEChem::OEMolBase& mol) const = 0;

    /// \brief Return the spec every \c Fingerprint result carries.
    virtual fingerprint::Spec BinarySpec() const = 0;

    /// \brief Return the spec every \c Sparse result carries.
    virtual fingerprint::Spec SparseSpec() const = 0;

    /// \brief Return the spec every \c Count result carries.
    ///
    /// An override must accept or reject the generator's options as \c Count does, for the
    /// reason \c SparseCountSpec gives.
    ///
    /// \throws std::logic_error: As \c Count, when the method has no counts.
    virtual fingerprint::Spec CountSpec() const = 0;

    /// \brief Generate the unfolded count fingerprint, whose indices are the method's own
    /// 32-bit feature identifiers.
    ///
    /// The default, for a method without this form, throws. \c MorganGenerator and
    /// \c AtomPairGenerator override it.
    ///
    /// \throws std::logic_error: When the generator has no 32-bit unfolded count form. The
    ///     message is "NAME has no 32-bit unfolded count form", where NAME is
    ///     \c BinarySpec().source_type, or "generator" when that is empty.
    virtual CountFingerprint SparseCount(const OEChem::OEMolBase& mol) const;

    /// \brief Return the spec every \c SparseCount result carries.
    ///
    /// An override must accept or reject the generator's options as \c SparseCount does:
    /// a batch build takes its spec first, so a rejection here fails the build before it
    /// reads a record.
    ///
    /// \throws std::logic_error: As \c SparseCount, when the generator has no 32-bit
    ///     unfolded count form.
    virtual fingerprint::Spec SparseCountSpec() const;

    /// \brief Generate the unfolded count fingerprint of a method whose own feature
    /// identifiers need 64 bits.
    ///
    /// The default, for a method without this form, throws. \c TopologicalTorsionGenerator
    /// overrides it.
    ///
    /// \throws std::logic_error: When the generator has no 64-bit unfolded count form. The
    ///     message is "NAME has no 64-bit unfolded count form", with NAME as for
    ///     \c SparseCount.
    virtual CountFingerprint64 SparseCount64(const OEChem::OEMolBase& mol) const;

    /// \brief Return the spec every \c SparseCount64 result carries.
    ///
    /// An override must accept or reject the generator's options as \c SparseCount64 does,
    /// for the reason \c SparseCountSpec gives.
    ///
    /// \throws std::logic_error: As \c SparseCount64, when the generator has no 64-bit
    ///     unfolded count form.
    virtual fingerprint::Spec SparseCount64Spec() const;

    /// \brief Whether the compute methods run OpenEye's own algorithms, such as
    /// OEGraphSim's.
    ///
    /// Those may run on several threads only under a memory-pool mode with the \c Mutexed or
    /// the \c ThreadLocal bit (\c OESystem::OEGetMemPoolMode). Under any other mode, a batch
    /// build with a generator that returns true does all its work on the calling thread.
    ///
    /// \returns False unless overridden.
    virtual bool RunsOpenEyeCode() const;

protected:
    Generator(const Generator&) = default;
    Generator& operator=(const Generator&) = default;
    Generator(Generator&&) = default;
    Generator& operator=(Generator&&) = default;
};

} // namespace vallis::chem::fingerprint

#endif // VALLIS_FINGERPRINT_GENERATOR_H
