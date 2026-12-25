#ifndef VALLIS_MMPA_PAIR_SCORING_H
#define VALLIS_MMPA_PAIR_SCORING_H

#include <vector>

#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/query_options.h"

namespace vallis::chem::mmpa {

class PairScoring {
public:
    static std::vector<MatchedPair> Select(const std::vector<MatchedPair>& pairs,
                                           const ScoringOptions& options);
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_PAIR_SCORING_H
