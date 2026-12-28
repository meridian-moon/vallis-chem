#ifndef VALLIS_MMPA_TRANSFORM_H
#define VALLIS_MMPA_TRANSFORM_H

#include <string>
#include <vector>

#include "vallis/chem/io/arrow_stream.h"
#include "vallis/chem/mmpa/matched_pair.h"

namespace vallis::chem::mmpa {

class Transform {
public:
    Transform() = default;
    explicit Transform(const std::string& transform_smiles);

    void AddPair(const MatchedPair& pair);

    /// \brief Take ownership of a pair, moving its strings instead of copying.
    ///
    /// Validation runs before the move, so a rejected pair is left untouched.
    ///
    /// \param pair Pair to adopt; left in a valid but unspecified state.
    /// \throws AnalysisStateError When the pair's transform SMILES does not
    ///         match this transform's.
    void AddPair(MatchedPair&& pair);

    const std::string& GetTransformSmiles() const;
    unsigned int GetEvidenceCount() const;
    const std::vector<MatchedPair>& GetPairs() const;

private:
    /// \brief Adopt the transform SMILES from the first pair, or reject a
    ///        mismatch. Shared prologue for both AddPair overloads.
    void ValidateTransformSmiles(const MatchedPair& pair);

    std::string transform_smiles_;
    std::vector<MatchedPair> pairs_;
};

/// \brief Export transforms as an Arrow C stream of one record batch.
///
/// The columns are the keys of the transforms' ``to_dicts()`` rows:
/// ``transform`` (large_string) and ``evidence_count`` (int64).
///
/// \param transforms Transforms to export.
/// \returns The stream, which owns copies of the values.
io::ArrowStream to_arrow(const std::vector<Transform>& transforms);

namespace detail {

/// \brief Group pairs into transforms, moving rather than copying.
///
/// Takes ownership so each pair is moved into its transform. Output is sorted
/// by transform SMILES, matching the std::map ordering this replaced.
///
/// \param pairs Pairs to group; left in a valid but unspecified state.
/// \returns Transforms sorted by transform SMILES.
std::vector<Transform> build_transforms(std::vector<MatchedPair> pairs);

} // namespace detail

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_TRANSFORM_H
