#include "vallis/chem/annotation/sequence.h"

#include "vallis/chem/detail/sequence/residue_codes.h"

#include <algorithm>
#include <stdexcept>

namespace vallis::chem::annotation {

using vallis::chem::detail::sequence::one_letter_code;

namespace {

bool same_run(const Run& a, const Run& b) {
    return a.type == b.type && a.reference_begin == b.reference_begin &&
           a.construct_begin == b.construct_begin && a.length == b.length;
}

bool has_reference_positions(RunType type) { return type != RunType::CONSTRUCT_ONLY; }

bool has_construct_positions(RunType type) { return type != RunType::REFERENCE_ONLY; }

constexpr char UNIT_SEPARATOR = '\x1f';

} // namespace

SequenceMap::SequenceMap(std::string reference_id, std::string chain, std::string component,
                         std::vector<Run> runs, std::vector<ConstructResidue> residues)
    : reference_id_(std::move(reference_id)),
      chain_(std::move(chain)),
      component_(std::move(component)),
      runs_(std::move(runs)),
      residues_(std::move(residues)) {
    // AnnotationSet keys its maps by component and chain joined with this separator, so an id
    // holding it could make two identities share a key.
    if (chain_.find(UNIT_SEPARATOR) != std::string::npos) {
        throw std::invalid_argument("sequence map chain must not contain the unit separator");
    }
    if (component_.find(UNIT_SEPARATOR) != std::string::npos) {
        throw std::invalid_argument("sequence map component must not contain the unit separator");
    }
    // Int arithmetic on run bounds could overflow for hostile input, so positions are widened.
    long long next_construct = 1;
    long long next_reference = 1;
    for (std::size_t i = 0; i < runs_.size(); ++i) {
        const Run& run = runs_[i];
        if (run.length < 1) {
            throw std::invalid_argument("sequence map run " + std::to_string(i) +
                                        " must have a positive length");
        }
        if (has_reference_positions(run.type)) {
            if (run.reference_begin < 1) {
                throw std::invalid_argument("sequence map run " + std::to_string(i) +
                                            " needs a reference position of at least 1");
            }
            if (run.reference_begin < next_reference) {
                throw std::invalid_argument("sequence map reference positions must increase (run " +
                                            std::to_string(i) + ")");
            }
            next_reference = static_cast<long long>(run.reference_begin) + run.length;
            reference_runs_.push_back(i);
        } else if (run.reference_begin != -1) {
            throw std::invalid_argument("sequence map run " + std::to_string(i) +
                                        " has no reference positions, so reference_begin is -1");
        }
        if (has_construct_positions(run.type)) {
            if (run.construct_begin != next_construct) {
                throw std::invalid_argument("sequence map runs must cover construct positions 1.." +
                                            std::to_string(residues_.size()) +
                                            " once and in order (run " + std::to_string(i) + ")");
            }
            next_construct += run.length;
            construct_runs_.push_back(i);
        } else if (run.construct_begin != -1) {
            throw std::invalid_argument("sequence map run " + std::to_string(i) +
                                        " has no construct positions, so construct_begin is -1");
        }
    }
    if (next_construct - 1 != static_cast<long long>(residues_.size())) {
        throw std::invalid_argument("sequence map runs cover " +
                                    std::to_string(next_construct - 1) + " of " +
                                    std::to_string(residues_.size()) + " construct positions");
    }
    for (std::size_t i = 0; i < residues_.size(); ++i) {
        ConstructResidue& residue = residues_[i];
        if (!residue.observed) {
            continue;
        }
        // The map names the component once, so a residue key never disagrees with it.
        residue.key.component = component_;
        if (!residue_positions_.emplace(residue.key, static_cast<int>(i) + 1).second) {
            throw std::invalid_argument("sequence map construct position " + std::to_string(i + 1) +
                                        " repeats the residue of an earlier position");
        }
    }
}

std::string SequenceMap::ConstructSequence() const {
    std::string sequence;
    sequence.reserve(residues_.size());
    for (const ConstructResidue& residue : residues_) {
        sequence += residue.code;
    }
    return sequence;
}

void SequenceMap::Recompute(const ReferenceSequence& reference) {
    std::size_t match_columns = 0;
    std::size_t identical = 0;
    std::size_t covered = 0;
    for (const std::size_t index : construct_runs_) {
        const Run& run = runs_[index];
        if (run.type != RunType::MATCH) {
            continue;
        }
        for (int k = 0; k < run.length; ++k) {
            const ConstructResidue& residue =
                residues_[static_cast<std::size_t>(run.construct_begin + k - 1)];
            const auto reference_index = static_cast<std::size_t>(run.reference_begin + k - 1);
            ++match_columns;
            if (reference_index < reference.sequence.size() &&
                reference.sequence[reference_index] == residue.code) {
                ++identical;
            }
            if (!residue.expression_tag) {
                ++covered;
            }
        }
    }
    const auto counted = static_cast<std::size_t>(
        std::count_if(residues_.begin(), residues_.end(),
                      [](const ConstructResidue& residue) { return !residue.expression_tag; }));
    identity_ = match_columns == 0
                    ? 0.0
                    : static_cast<double>(identical) / static_cast<double>(match_columns);
    coverage_ = counted == 0 ? 0.0 : static_cast<double>(covered) / static_cast<double>(counted);
}

int SequenceMap::ReferenceToConstruct(int reference_position) const {
    // The runs that carry reference positions are sorted by them, so the run is found by
    // bisection and the lookup costs O(log runs).
    const auto after =
        std::upper_bound(reference_runs_.begin(), reference_runs_.end(), reference_position,
                         [this](int position, std::size_t index) {
                             return position < runs_[index].reference_begin;
                         });
    if (after == reference_runs_.begin()) {
        return -1;
    }
    const Run& run = runs_[*(after - 1)];
    const int offset = reference_position - run.reference_begin;
    if (run.type != RunType::MATCH || offset >= run.length) {
        return -1;
    }
    return run.construct_begin + offset;
}

int SequenceMap::ConstructToReference(int construct_position) const {
    const auto after =
        std::upper_bound(construct_runs_.begin(), construct_runs_.end(), construct_position,
                         [this](int position, std::size_t index) {
                             return position < runs_[index].construct_begin;
                         });
    if (after == construct_runs_.begin()) {
        return -1;
    }
    const Run& run = runs_[*(after - 1)];
    const int offset = construct_position - run.construct_begin;
    if (run.type != RunType::MATCH || offset >= run.length) {
        return -1;
    }
    return run.reference_begin + offset;
}

bool SequenceMap::ReferenceToResidue(int reference_position, ResidueKey& out) const {
    const int construct = ReferenceToConstruct(reference_position);
    if (construct < 1) {
        return false;
    }
    const ConstructResidue& residue = residues_[static_cast<std::size_t>(construct - 1)];
    if (!residue.observed) {
        return false;
    }
    out = residue.key;
    return true;
}

int SequenceMap::ResidueToReference(const ResidueKey& key) const {
    const auto found = residue_positions_.find(key);
    if (found == residue_positions_.end()) {
        return -1;
    }
    if (!SameName(residues_[static_cast<std::size_t>(found->second - 1)].key, key)) {
        return -1;
    }
    return ConstructToReference(found->second);
}

bool SequenceMap::SameContent(const SequenceMap& other) const {
    return reference_id_ == other.reference_id_ && chain_ == other.chain_ &&
           component_ == other.component_ &&
           std::equal(runs_.begin(), runs_.end(), other.runs_.begin(), other.runs_.end(),
                      same_run) &&
           residues_ == other.residues_;
}

SequenceMap sequence_map_from_pairs(const std::string& reference_id, const std::string& chain,
                                    const std::vector<std::pair<int, ResidueKey>>& pairs,
                                    const std::string& component) {
    std::vector<Run> runs;
    std::vector<ConstructResidue> residues;
    residues.reserve(pairs.size());
    int previous = 0;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const int position = pairs[i].first;
        if (position < 1 || position <= previous) {
            throw std::invalid_argument(
                "sequence map pairs must have strictly increasing reference positions of at "
                "least 1 (pair " +
                std::to_string(i) + ")");
        }
        const int construct = static_cast<int>(i) + 1;
        if (previous != 0 && position - previous > 1) {
            runs.push_back({RunType::REFERENCE_ONLY, previous + 1, -1, position - previous - 1});
        }
        if (previous != 0 && position - previous == 1 && !runs.empty() &&
            runs.back().type == RunType::MATCH) {
            ++runs.back().length;
        } else {
            runs.push_back({RunType::MATCH, position, construct, 1});
        }
        ConstructResidue residue;
        residue.observed = true;
        residue.key = pairs[i].second;
        residue.code = one_letter_code(residue.key.name, {});
        residues.push_back(std::move(residue));
        previous = position;
    }
    return {reference_id, chain, component, std::move(runs), std::move(residues)};
}

} // namespace vallis::chem::annotation
