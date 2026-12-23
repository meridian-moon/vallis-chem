#include "aligner.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

namespace vallis::chem::annotation {

namespace {

// Far enough below any real score that subtracting gap costs cannot overflow.
constexpr int NEG = std::numeric_limits<int>::min() / 4;

/// The three Gotoh states of a cell, in the order ties are broken.
enum class State { MATCH, REFERENCE_GAP, CONSTRUCT_GAP };

/// The score matrices of the dynamic programme over (reference + 1) x (construct + 1) cells.
///
/// Memory is three `int` matrices, so about 12 bytes per cell: a 5,000 residue reference
/// against a 1,000 residue construct needs roughly 60 MB.
class Matrices {
public:
    Matrices(std::size_t reference_length, std::size_t construct_length)
        : columns_(construct_length + 1),
          match_((reference_length + 1) * columns_, NEG),
          reference_gap_((reference_length + 1) * columns_, NEG),
          construct_gap_((reference_length + 1) * columns_, NEG) {}

    int& At(State state, std::size_t i, std::size_t j) {
        return Select(*this, state)[i * columns_ + j];
    }

    int At(State state, std::size_t i, std::size_t j) const {
        return Select(*this, state)[i * columns_ + j];
    }

private:
    /// The matrix of `state`, with the constness of `self`.
    template <typename Self>
    static std::conditional_t<std::is_const_v<Self>, const std::vector<int>&, std::vector<int>&>
    Select(Self& self, State state) {
        switch (state) {
            case State::MATCH:
                return self.match_;
            case State::REFERENCE_GAP:
                return self.reference_gap_;
            default:
                return self.construct_gap_;
        }
    }

    std::size_t columns_;
    std::vector<int> match_;
    std::vector<int> reference_gap_;
    std::vector<int> construct_gap_;
};

constexpr std::array<State, 3> STATES = {State::MATCH, State::REFERENCE_GAP, State::CONSTRUCT_GAP};

int best_of(const Matrices& matrices, std::size_t i, std::size_t j) {
    int best = NEG;
    for (const State state : STATES) {
        best = std::max(best, matrices.At(state, i, j));
    }
    return best;
}

/// The first state, in tie order, at a cell whose score equals `target`.
State first_state_with(const Matrices& matrices, std::size_t i, std::size_t j, int target) {
    for (const State state : STATES) {
        if (matrices.At(state, i, j) == target) {
            return state;
        }
    }
    // Unreachable for a cell on an optimal path; the match state is a safe default.
    return State::MATCH;
}

void fill(Matrices& matrices, std::string_view reference, std::string_view construct, int gap_open,
          int gap_extend, bool free_reference_end_gaps) {
    const std::size_t n = reference.size();
    const std::size_t m = construct.size();
    // Column 0 is where an alignment starts. Free reference ends let it start at any
    // reference position; otherwise only at the origin, with leading gaps paid for.
    for (std::size_t i = 0; i <= n; ++i) {
        matrices.At(State::MATCH, i, 0) = (free_reference_end_gaps || i == 0) ? 0 : NEG;
    }
    for (std::size_t i = 0; i <= n; ++i) {
        for (std::size_t j = 0; j <= m; ++j) {
            if (i > 0 && j > 0) {
                const int diagonal = best_of(matrices, i - 1, j - 1);
                if (diagonal > NEG) {
                    matrices.At(State::MATCH, i, j) =
                        diagonal + blosum62_score(reference[i - 1], construct[j - 1]);
                }
            }
            const bool reference_gap_allowed = i > 0 && (j > 0 || !free_reference_end_gaps);
            if (reference_gap_allowed) {
                matrices.At(State::REFERENCE_GAP, i, j) =
                    std::max({matrices.At(State::MATCH, i - 1, j) - gap_open,
                              matrices.At(State::REFERENCE_GAP, i - 1, j) - gap_extend,
                              matrices.At(State::CONSTRUCT_GAP, i - 1, j) - gap_open});
            }
            if (j > 0) {
                matrices.At(State::CONSTRUCT_GAP, i, j) =
                    std::max({matrices.At(State::MATCH, i, j - 1) - gap_open,
                              matrices.At(State::CONSTRUCT_GAP, i, j - 1) - gap_extend,
                              matrices.At(State::REFERENCE_GAP, i, j - 1) - gap_open});
            }
        }
    }
}

/// Walk back from (i, j) in `state`, appending steps in reverse order.
void trace_back(const Matrices& matrices, std::string_view reference, std::string_view construct,
                int gap_open, int gap_extend, std::size_t i, std::size_t j, State state,
                std::vector<RunType>& reverse_steps) {
    while (i > 0 && j > 0) {
        const int here = matrices.At(state, i, j);
        if (state == State::MATCH) {
            reverse_steps.push_back(RunType::MATCH);
            const int previous = here - blosum62_score(reference[i - 1], construct[j - 1]);
            state = first_state_with(matrices, i - 1, j - 1, previous);
            --i;
            --j;
        } else if (state == State::REFERENCE_GAP) {
            reverse_steps.push_back(RunType::REFERENCE_ONLY);
            if (matrices.At(State::MATCH, i - 1, j) - gap_open == here) {
                state = State::MATCH;
            } else if (matrices.At(State::REFERENCE_GAP, i - 1, j) - gap_extend == here) {
                state = State::REFERENCE_GAP;
            } else {
                state = State::CONSTRUCT_GAP;
            }
            --i;
        } else {
            reverse_steps.push_back(RunType::CONSTRUCT_ONLY);
            if (matrices.At(State::MATCH, i, j - 1) - gap_open == here) {
                state = State::MATCH;
            } else if (matrices.At(State::REFERENCE_GAP, i, j - 1) - gap_open == here) {
                state = State::REFERENCE_GAP;
            } else {
                state = State::CONSTRUCT_GAP;
            }
            --j;
        }
    }
    // An edge of the matrix: what remains is reference residues (column 0) or construct
    // positions (row 0), all of one type.
    reverse_steps.insert(reverse_steps.end(), i, RunType::REFERENCE_ONLY);
    reverse_steps.insert(reverse_steps.end(), j, RunType::CONSTRUCT_ONLY);
}

std::vector<Run> merge_steps(const std::vector<RunType>& steps) {
    std::vector<Run> runs;
    int reference_position = 1;
    int construct_position = 1;
    for (const RunType type : steps) {
        const bool advances_reference = type != RunType::CONSTRUCT_ONLY;
        const bool advances_construct = type != RunType::REFERENCE_ONLY;
        if (runs.empty() || runs.back().type != type) {
            runs.push_back(Run{type, advances_reference ? reference_position : -1,
                               advances_construct ? construct_position : -1, 0});
        }
        ++runs.back().length;
        reference_position += advances_reference ? 1 : 0;
        construct_position += advances_construct ? 1 : 0;
    }
    return runs;
}

} // namespace

AlignmentResult align_semi_global(std::string_view reference, std::string_view construct,
                                  int gap_open, int gap_extend, bool free_reference_end_gaps) {
    const std::size_t n = reference.size();
    const std::size_t m = construct.size();
    Matrices matrices(n, m);
    fill(matrices, reference, construct, gap_open, gap_extend, free_reference_end_gaps);

    // Free reference ends let the alignment finish after any reference residue; the
    // smallest such residue wins a tie.
    std::size_t end_row = n;
    if (free_reference_end_gaps) {
        int best = NEG;
        for (std::size_t i = 0; i <= n; ++i) {
            if (const int score = best_of(matrices, i, m); score > best) {
                best = score;
                end_row = i;
            }
        }
    }
    AlignmentResult result;
    result.score = best_of(matrices, end_row, m);
    const State end_state = first_state_with(matrices, end_row, m, result.score);

    std::vector<RunType> steps;
    trace_back(matrices, reference, construct, gap_open, gap_extend, end_row, m, end_state, steps);
    std::reverse(steps.begin(), steps.end());
    steps.insert(steps.end(), n - end_row, RunType::REFERENCE_ONLY);
    result.runs = merge_steps(steps);
    return result;
}

std::vector<Run> align_sequences(const std::string& reference, const std::string& construct,
                                 AlignmentMode mode, int gap_open, int gap_extend) {
    return align_semi_global(reference, construct, gap_open, gap_extend,
                             mode == AlignmentMode::SEMI_GLOBAL)
        .runs;
}

} // namespace vallis::chem::annotation
