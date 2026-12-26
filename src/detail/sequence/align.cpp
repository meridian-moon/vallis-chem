#include "vallis/chem/detail/sequence/align.h"
#include "vallis/chem/detail/sequence/matrices.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vallis::chem::detail::sequence {

namespace {

// The dynamic programme has three states per cell (i, j), one for each kind of last step of
// an alignment of the first i residues of a and the first j of b. A set of kinds is a mask
// with bit 1 << kind, and the enumerators' values are the order in which ties are broken.
using KindMask = unsigned;

constexpr std::array<RunKind, 3> KINDS = {RunKind::MATCH, RunKind::A_ONLY, RunKind::B_ONLY};
constexpr KindMask ALL_KINDS = 7;

constexpr KindMask mask_of(RunKind kind) { return 1U << static_cast<unsigned>(kind); }

/// The score of a state that no alignment reaches.
constexpr double UNREACHABLE = -std::numeric_limits<double>::infinity();

void check_cost(const GapCost& cost) {
    for (const double value : {cost.open, cost.extend}) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument("align: a gap cost must be finite and not negative");
        }
    }
}

/// Check every option but max_alignments.
void check_scoring(const AlignOptions& options) {
    if (!std::isfinite(options.match) || !std::isfinite(options.mismatch)) {
        throw std::invalid_argument("align: match and mismatch must be finite");
    }
    check_cost(options.internal);
    if (options.end_gaps) {
        check_cost(options.end_gaps->a_leading);
        check_cost(options.end_gaps->a_trailing);
        check_cost(options.end_gaps->b_leading);
        check_cost(options.end_gaps->b_trailing);
    }
}

void check_options(const AlignOptions& options) {
    if (options.max_alignments == 0) {
        throw std::invalid_argument("align: max_alignments must be at least 1");
    }
    check_scoring(options);
}

double letter_score(char a, char b, const AlignOptions& options) {
    if (options.wildcard && (a == *options.wildcard || b == *options.wildcard)) {
        return 0.0;
    }
    if (options.matrix == Matrix::MATCH_MISMATCH) {
        return a == b ? options.match : options.mismatch;
    }
    return matrix_score(options.matrix, a, b);
}

/// The score of every pair of positions, looked up once per pair of distinct letters.
class PairScores {
public:
    PairScores(std::string_view a, std::string_view b, const AlignOptions& options) {
        std::string letters;
        const auto codes_of = [&letters](std::string_view sequence) {
            std::vector<std::size_t> codes;
            codes.reserve(sequence.size());
            for (const char letter : sequence) {
                std::size_t code = letters.find(letter);
                if (code == std::string::npos) {
                    code = letters.size();
                    letters.push_back(letter);
                }
                codes.push_back(code);
            }
            return codes;
        };
        a_codes_ = codes_of(a);
        b_codes_ = codes_of(b);
        letter_count_ = letters.size();
        scores_.reserve(letter_count_ * letter_count_);
        for (const char x : letters) {
            for (const char y : letters) {
                scores_.push_back(letter_score(x, y, options));
            }
        }
    }

    double At(std::size_t a_position, std::size_t b_position) const {
        return scores_[a_codes_[a_position] * letter_count_ + b_codes_[b_position]];
    }

private:
    std::vector<std::size_t> a_codes_;
    std::vector<std::size_t> b_codes_;
    std::size_t letter_count_ = 0;
    std::vector<double> scores_;
};

/// The traceback: for each state of each cell, which kinds of step can come before its own.
///
/// A cell takes 13 bits: three masks of three, whether an alignment starts at the cell, and
/// the mask of its open states, which only prune_local uses.
class Directions {
public:
    Directions(std::size_t a_length, std::size_t b_length)
        : columns_(b_length + 1), cells_((a_length + 1) * columns_, 0) {}

    /// The steps that can come before a step of `kind` that ends at (i, j).
    KindMask Before(RunKind kind, std::size_t i, std::size_t j) const {
        return (KindMask{cells_[Index(i, j)]} >> Shift(kind)) & ALL_KINDS;
    }

    void SetBefore(RunKind kind, std::size_t i, std::size_t j, KindMask kinds) {
        std::uint16_t& cell = cells_[Index(i, j)];
        cell = static_cast<std::uint16_t>((cell & ~(ALL_KINDS << Shift(kind))) |
                                          (kinds << Shift(kind)));
    }

    /// True when the MATCH state of the cell is an alignment without any step.
    bool IsStart(std::size_t i, std::size_t j) const { return (cells_[Index(i, j)] & START) != 0; }

    void SetStart(std::size_t i, std::size_t j) {
        std::uint16_t& cell = cells_[Index(i, j)];
        cell = static_cast<std::uint16_t>(cell | START);
    }

    KindMask Open(std::size_t i, std::size_t j) const {
        return (KindMask{cells_[Index(i, j)]} >> OPEN_SHIFT) & ALL_KINDS;
    }

    void SetOpen(std::size_t i, std::size_t j, KindMask kinds) {
        std::uint16_t& cell = cells_[Index(i, j)];
        cell =
            static_cast<std::uint16_t>((cell & ~(ALL_KINDS << OPEN_SHIFT)) | (kinds << OPEN_SHIFT));
    }

private:
    static constexpr unsigned START = 1U << 9U;
    static constexpr unsigned OPEN_SHIFT = 10;

    static unsigned Shift(RunKind kind) { return 3U * static_cast<unsigned>(kind); }

    std::size_t Index(std::size_t i, std::size_t j) const { return i * columns_ + j; }

    std::size_t columns_;
    std::vector<std::uint16_t> cells_;
};

/// The best scores of a cell's three states.
struct Scores {
    double match = UNREACHABLE;
    double a_only = UNREACHABLE;
    double b_only = UNREACHABLE;

    double Of(RunKind kind) const {
        switch (kind) {
            case RunKind::MATCH:
                return match;
            case RunKind::A_ONLY:
                return a_only;
            default:
                return b_only;
        }
    }
};

/// The highest of three scores and every kind that reaches it.
struct Choice {
    double score = UNREACHABLE;
    KindMask kinds = 0;
};

Choice best_of(const Scores& scores) {
    Choice choice;
    choice.score = std::max({scores.match, scores.a_only, scores.b_only});
    if (choice.score > UNREACHABLE) {
        for (const RunKind kind : KINDS) {
            if (scores.Of(kind) == choice.score) {
                choice.kinds |= mask_of(kind);
            }
        }
    }
    return choice;
}

/// The best way to add a step of a gap of `kind` to a cell with these scores.
Choice extend_gap(const Scores& from, RunKind kind, const GapCost& cost) {
    const auto charge = [&](RunKind previous) {
        return from.Of(previous) - (previous == kind ? cost.extend : cost.open);
    };
    return best_of({charge(RunKind::MATCH), charge(RunKind::A_ONLY), charge(RunKind::B_ONLY)});
}

/// A cell where best-scoring alignments end, and the kinds their last step can have.
struct EndCell {
    std::size_t i = 0;
    std::size_t j = 0;
    KindMask kinds = 0;
};

/// The best score and its end cells, in order of i, then j.
struct Ends {
    double score = UNREACHABLE;
    std::vector<EndCell> cells;

    void Offer(const Scores& scores, std::size_t i, std::size_t j, KindMask kinds) {
        for (const RunKind kind : KINDS) {
            const double value = scores.Of(kind);
            if ((kinds & mask_of(kind)) == 0 || value == UNREACHABLE || value < score) {
                continue;
            }
            if (value > score) {
                score = value;
                cells.clear();
            }
            if (cells.empty() || cells.back().i != i || cells.back().j != j) {
                cells.push_back({i, j, 0});
            }
            cells.back().kinds |= mask_of(kind);
        }
    }
};

/// What a gap costs by its place, and where a traceback may start.
class GapRules {
public:
    GapRules(std::size_t n, std::size_t m, const AlignOptions& options)
        : n_(n),
          m_(m),
          local_(options.mode == AlignMode::LOCAL),
          internal_(options.internal),
          ends_{internal_, internal_, internal_, internal_} {
        if (!local_ && options.end_gaps) {
            ends_ = *options.end_gaps;
            const GapCost free{0.0, 0.0};
            a_end_free_ = ends_.a_trailing == free;
            b_end_free_ = ends_.b_trailing == free;
        }
    }

    /// The cost of an A_ONLY step after the first j residues of b.
    const GapCost& CostOfA(std::size_t j) const {
        if (j == 0) {
            return ends_.a_leading;
        }
        return j == m_ ? ends_.a_trailing : internal_;
    }

    /// The cost of a B_ONLY step after the first i residues of a.
    const GapCost& CostOfB(std::size_t i) const {
        if (i == 0) {
            return ends_.b_leading;
        }
        return i == n_ ? ends_.b_trailing : internal_;
    }

    /// The kinds of last step with which a traceback may start at a cell.
    ///
    /// Before a free trailing end the traceback starts where the free residues begin, so a
    /// last step of their own kind is left out: that alignment starts at an earlier cell.
    KindMask LastKinds(std::size_t i, std::size_t j) const {
        if (local_) {
            return i > 0 && j > 0 ? mask_of(RunKind::MATCH) : 0;
        }
        if ((i < n_ && (j < m_ || !a_end_free_)) || (j < m_ && !b_end_free_)) {
            return 0;
        }
        KindMask kinds = ALL_KINDS;
        if (j == m_ && a_end_free_) {
            kinds &= ~mask_of(RunKind::A_ONLY);
        }
        if (i == n_ && b_end_free_) {
            kinds &= ~mask_of(RunKind::B_ONLY);
        }
        return kinds;
    }

private:
    std::size_t n_;
    std::size_t m_;
    bool local_;
    GapCost internal_;
    EndGapCosts ends_;
    bool a_end_free_ = false;
    bool b_end_free_ = false;
};

/// The recurrence over one pair of sequences.
class Programme {
public:
    Programme(std::string_view a, std::string_view b, const AlignOptions& options)
        : n_(a.size()),
          m_(b.size()),
          local_(options.mode == AlignMode::LOCAL),
          pairs_(a, b, options),
          rules_(n_, m_, options) {}

    /// Fill the traceback and return where the best alignments end. Only two rows of scores
    /// are kept at a time.
    Ends Fill(Directions& directions) const {
        Ends ends;
        std::vector<Scores> above(m_ + 1);
        std::vector<Scores> here(m_ + 1);
        for (std::size_t i = 0; i <= n_; ++i) {
            for (std::size_t j = 0; j <= m_; ++j) {
                Scores& scores = here[j];
                scores = Scores{};
                Choice match;
                if (i > 0 && j > 0) {
                    match = best_of(above[j - 1]);
                    match.score += pairs_.At(i - 1, j - 1);
                }
                if ((i == 0 && j == 0) || (local_ && match.score <= 0.0)) {
                    match = {0.0, 0};
                    directions.SetStart(i, j);
                }
                scores.match = match.score;
                directions.SetBefore(RunKind::MATCH, i, j, match.kinds);
                if (i > 0) {
                    const Choice gap =
                        Kept(extend_gap(above[j], RunKind::A_ONLY, rules_.CostOfA(j)));
                    scores.a_only = gap.score;
                    directions.SetBefore(RunKind::A_ONLY, i, j, gap.kinds);
                }
                if (j > 0) {
                    const Choice gap =
                        Kept(extend_gap(here[j - 1], RunKind::B_ONLY, rules_.CostOfB(i)));
                    scores.b_only = gap.score;
                    directions.SetBefore(RunKind::B_ONLY, i, j, gap.kinds);
                }
                ends.Offer(scores, i, j, rules_.LastKinds(i, j));
            }
            std::swap(above, here);
        }
        return ends;
    }

private:
    /// A local alignment never continues from a gap that brings its score to 0 or below.
    Choice Kept(const Choice& gap) const { return local_ && gap.score <= 0.0 ? Choice{} : gap; }

    std::size_t n_;
    std::size_t m_;
    bool local_;
    PairScores pairs_;
    GapRules rules_;
};

/// Remove from a local traceback every path that runs through one end cell to another.
///
/// Such an alignment has a zero-scoring stretch after the first end cell. Cutting it here
/// leaves no dead ends, so the enumeration never walks a path that it cannot finish. A state
/// is open when some path reaches it from a start and may continue; an end cell's MATCH
/// state is never open. End cells that no path reaches are dropped.
void prune_local(Directions& directions, std::size_t n, std::size_t m,
                 std::vector<EndCell>& end_cells) {
    std::vector<EndCell> kept;
    auto next_end = end_cells.cbegin();
    for (std::size_t i = 0; i <= n; ++i) {
        for (std::size_t j = 0; j <= m; ++j) {
            KindMask open = directions.IsStart(i, j) ? mask_of(RunKind::MATCH) : 0;
            const auto keep_open = [&](RunKind kind, std::size_t from_i, std::size_t from_j) {
                const KindMask kinds =
                    directions.Before(kind, i, j) & directions.Open(from_i, from_j);
                directions.SetBefore(kind, i, j, kinds);
                open |= kinds != 0 ? mask_of(kind) : 0;
            };
            if (i > 0 && j > 0) {
                keep_open(RunKind::MATCH, i - 1, j - 1);
                keep_open(RunKind::A_ONLY, i - 1, j);
                keep_open(RunKind::B_ONLY, i, j - 1);
            }
            if (next_end != end_cells.cend() && next_end->i == i && next_end->j == j) {
                if ((open & mask_of(RunKind::MATCH)) != 0) {
                    kept.push_back(*next_end);
                }
                open &= ~mask_of(RunKind::MATCH);
                ++next_end;
            }
            directions.SetOpen(i, j, open);
        }
    }
    end_cells = std::move(kept);
}

/// Add residues to the last run, or start a new one.
void append(std::vector<Run>& runs, RunKind kind, std::size_t length) {
    if (length == 0) {
        return;
    }
    if (runs.empty() || runs.back().kind != kind) {
        runs.push_back({kind, 0});
    }
    runs.back().length += length;
}

/// Append to `found`, in order, the alignments that end at one cell, until it holds `limit`.
///
/// A depth-first walk back from the end with its own stack, since paths are as long as the
/// sequences. Every path leads to a start, so each alignment costs at most two walks over the
/// sequences' lengths.
void trace_back(const Directions& directions, const EndCell& end, double score, std::size_t limit,
                std::vector<Alignment>& found) {
    std::size_t i = end.i;
    std::size_t j = end.j;
    std::vector<RunKind> steps;                  // From the end backwards, down to (i, j).
    std::vector<KindMask> untried = {end.kinds}; // For each step, and for the one before them.
    while (!untried.empty()) {
        if (untried.back() == 0) {
            untried.pop_back();
            if (!steps.empty()) {
                i += steps.back() != RunKind::B_ONLY ? 1 : 0;
                j += steps.back() != RunKind::A_ONLY ? 1 : 0;
                steps.pop_back();
            }
            continue;
        }
        const RunKind kind = *std::find_if(KINDS.begin(), KINDS.end(), [&](RunKind candidate) {
            return (untried.back() & mask_of(candidate)) != 0;
        });
        untried.back() &= ~mask_of(kind);
        if (kind == RunKind::MATCH && directions.IsStart(i, j)) {
            Alignment alignment{score, i, end.i, j, end.j, {}};
            std::for_each(steps.rbegin(), steps.rend(),
                          [&](RunKind step) { append(alignment.runs, step, 1); });
            found.push_back(std::move(alignment));
            if (found.size() == limit) {
                return;
            }
            continue;
        }
        steps.push_back(kind);
        untried.push_back(directions.Before(kind, i, j));
        i -= kind != RunKind::B_ONLY ? 1 : 0;
        j -= kind != RunKind::A_ONLY ? 1 : 0;
    }
}

// align_with_breaks has the same three states as align, but keeps one best alignment for each,
// so its traceback holds a single kind of step where align's holds a mask.

void check_breaks(const std::vector<ChainBreak>& breaks, std::size_t length) {
    std::size_t last = 0;
    for (const ChainBreak& chain_break : breaks) {
        if (chain_break.before == 0 || chain_break.before >= length) {
            throw std::invalid_argument(
                "align_with_breaks: a break must lie between two residues of its sequence");
        }
        if (chain_break.before <= last) {
            throw std::invalid_argument(
                "align_with_breaks: breaks must be in order and each given once");
        }
        last = chain_break.before;
    }
}

/// What align_with_breaks compares, member by member in this order. The counts stay out of the
/// score, so that no difference in score is too small to come first.
struct Merit {
    double score = UNREACHABLE;
    std::uint32_t agreeing = 0; ///< Breaks with a gap of the length ChainBreak::missing.
    std::uint32_t with_gap = 0; ///< Breaks with a gap.

    bool operator>(const Merit& other) const {
        if (score != other.score) {
            return score > other.score;
        }
        return agreeing != other.agreeing ? agreeing > other.agreeing : with_gap > other.with_gap;
    }

    bool operator==(const Merit& other) const {
        return score == other.score && agreeing == other.agreeing && with_gap == other.with_gap;
    }
};

constexpr std::size_t index_of(RunKind kind) { return static_cast<std::size_t>(kind); }

/// The best merits of a cell's three states, by index_of their kind.
using Merits = std::array<Merit, 3>;

/// The best merit of three, and the first kind in the order of KINDS that has it.
struct Best {
    Merit merit;
    RunKind kind = RunKind::MATCH;
};

Best best_of(const Merits& merits) {
    Best best{merits[index_of(RunKind::MATCH)], RunKind::MATCH};
    for (const RunKind kind : {RunKind::A_ONLY, RunKind::B_ONLY}) {
        if (merits[index_of(kind)] > best.merit) {
            best = {merits[index_of(kind)], kind};
        }
    }
    return best;
}

/// The best gap of one kind that ends at a cell.
struct BestGap {
    Merit merit;
    /// The kind of step before the last one, for the best gap of any length.
    RunKind before_step = RunKind::MATCH;
    /// The kind of step before the whole gap, when the best gap is the one at a break with
    /// exactly `missing` residues.
    std::optional<RunKind> before_agreeing_gap;
};

/// The best gap that costs what the options say.
BestGap linked_gap(const Merits& from, RunKind kind, const GapCost& cost) {
    Merits charged = from;
    for (const RunKind previous : KINDS) {
        charged[index_of(previous)].score -= previous == kind ? cost.extend : cost.open;
    }
    const Best best = best_of(charged);
    return {best.merit, best.kind, std::nullopt};
}

/// The free gaps at one break, followed along the line of cells between its two residues.
///
/// All steps of one kind on this line belong to one gap, so a break has at most one. Two gaps
/// compete at each cell: the best one of any length, which grows by a residue per cell and
/// counts as a gap only, and the one of exactly `missing` residues, which counts as agreeing
/// too. The first may have that length as well; it then has the lower count and loses.
class BreakLine {
public:
    /// \param kind B_ONLY at a break of a, A_ONLY at a break of b.
    /// \param missing ChainBreak::missing.
    /// \param length The number of residues along the line, the most that a gap can have.
    BreakLine(RunKind kind, const std::optional<std::size_t>& missing, std::size_t length)
        : kind_(kind), entries_(missing && *missing <= length ? *missing : 0) {}

    /// The best gap at the next cell of the line, from the merits of the cell before it.
    BestGap Advance(const Merits& previous) {
        Merits from = previous;
        from[index_of(kind_)] = Merit{};
        const Best entry = best_of(from);
        for (Merit& merit : from) {
            ++merit.with_gap;
        }
        from[index_of(kind_)] = open_;
        const Best grown = best_of(from);
        open_ = grown.merit;
        if (grown.kind == kind_) {
            ++open_length_;
        } else {
            open_length_ = 1;
            before_open_ = grown.kind;
        }

        BestGap gap{grown.merit, grown.kind, std::nullopt};
        if (entries_.empty()) {
            return gap;
        }
        // A ring of the entries at the last `missing` cells: the next slot holds the oldest.
        entries_[next_entry_] = entry;
        next_entry_ = (next_entry_ + 1) % entries_.size();
        const Best& exact = entries_[next_entry_];
        const Merit merit{exact.merit.score, exact.merit.agreeing + 1, exact.merit.with_gap + 1};
        if (merit > grown.merit || (merit == grown.merit && ExactComesFirst(exact.kind))) {
            gap.merit = merit;
            gap.before_agreeing_gap = exact.kind;
        }
        return gap;
    }

private:
    /// Whether align's step order puts the gap of `missing` residues before an equal one of
    /// another length. Read backwards, the two part where the shorter one is used up: there the
    /// longer one takes another step of the gap's own kind.
    bool ExactComesFirst(RunKind before_exact) const {
        return entries_.size() < open_length_ ? before_exact < kind_ : kind_ < before_open_;
    }

    RunKind kind_;
    std::vector<Best> entries_;
    std::size_t next_entry_ = 0;
    Merit open_;
    std::size_t open_length_ = 0;
    RunKind before_open_ = RunKind::MATCH;
};

/// The traceback of align_with_breaks, 12 bits for each cell: the kind of step before each of
/// the three states, and for each kind of gap BestGap::before_agreeing_gap.
class Steps {
public:
    Steps(std::size_t a_length, std::size_t b_length)
        : columns_(b_length + 1), cells_((a_length + 1) * columns_, 0) {}

    /// The step before the last one, `kind`, of an alignment that ends at (i, j).
    RunKind Before(RunKind kind, std::size_t i, std::size_t j) const {
        return KINDS[(Cell(i, j) >> StepShift(kind)) & KIND_BITS];
    }

    void SetBefore(RunKind kind, std::size_t i, std::size_t j, RunKind before) {
        Add(i, j, index_of(before) << StepShift(kind));
    }

    /// The step before the whole gap that ends at (i, j), when that gap agrees with its break.
    std::optional<RunKind> BeforeAgreeingGap(RunKind kind, std::size_t i, std::size_t j) const {
        const std::size_t bits = Cell(i, j) >> GapShift(kind);
        return (bits & AGREES) != 0 ? std::optional(KINDS[bits & KIND_BITS]) : std::nullopt;
    }

    void SetGap(RunKind kind, std::size_t i, std::size_t j, const BestGap& gap) {
        SetBefore(kind, i, j, gap.before_step);
        if (gap.before_agreeing_gap) {
            Add(i, j, (AGREES | index_of(*gap.before_agreeing_gap)) << GapShift(kind));
        }
    }

private:
    static constexpr std::size_t KIND_BITS = 3;
    static constexpr std::size_t AGREES = 4;

    static std::size_t StepShift(RunKind kind) { return 2 * index_of(kind); }
    static std::size_t GapShift(RunKind kind) { return kind == RunKind::A_ONLY ? 6 : 9; }

    std::size_t Cell(std::size_t i, std::size_t j) const { return cells_[i * columns_ + j]; }

    void Add(std::size_t i, std::size_t j, std::size_t bits) {
        std::uint16_t& cell = cells_[i * columns_ + j];
        cell = static_cast<std::uint16_t>(cell | bits);
    }

    std::size_t columns_;
    std::vector<std::uint16_t> cells_;
};

/// The cell where the best alignment ends, before any free trailing residues, and the kind of
/// its last step.
struct BestEnd {
    double score = UNREACHABLE;
    std::size_t i = 0;
    std::size_t j = 0;
    RunKind kind = RunKind::MATCH;
};

/// Fill the traceback of align_with_breaks. Two rows of merits are kept at a time, and one
/// BreakLine for each break of b.
BestEnd fill_with_breaks(std::string_view a, std::string_view b, const AlignOptions& options,
                         const ChainBreaks& breaks, Steps& steps) {
    const std::size_t n = a.size();
    const std::size_t m = b.size();
    const PairScores pairs(a, b, options);
    const GapRules rules(n, m, options);
    std::vector<BreakLine> columns;
    columns.reserve(breaks.b.size());
    for (const ChainBreak& chain_break : breaks.b) {
        columns.emplace_back(RunKind::A_ONLY, chain_break.missing, n);
    }

    BestEnd end;
    Merit best;
    std::vector<Merits> above(m + 1);
    std::vector<Merits> here(m + 1);
    std::size_t a_break = 0; // The first break of a at or after row i.
    for (std::size_t i = 0; i <= n; ++i) {
        std::optional<BreakLine> row;
        if (a_break < breaks.a.size() && breaks.a[a_break].before == i) {
            row.emplace(RunKind::B_ONLY, breaks.a[a_break].missing, m);
            ++a_break;
        }
        std::size_t b_break = 0; // The first break of b at or after column j.
        for (std::size_t j = 0; j <= m; ++j) {
            Merits& merits = here[j];
            merits = Merits{};
            if (i == 0 && j == 0) {
                merits[index_of(RunKind::MATCH)].score = 0.0;
            }
            if (i > 0 && j > 0) {
                Best match = best_of(above[j - 1]);
                match.merit.score += pairs.At(i - 1, j - 1);
                merits[index_of(RunKind::MATCH)] = match.merit;
                steps.SetBefore(RunKind::MATCH, i, j, match.kind);
            }
            const bool at_b_break = b_break < columns.size() && breaks.b[b_break].before == j;
            if (i > 0) {
                const BestGap gap = at_b_break
                                        ? columns[b_break].Advance(above[j])
                                        : linked_gap(above[j], RunKind::A_ONLY, rules.CostOfA(j));
                merits[index_of(RunKind::A_ONLY)] = gap.merit;
                steps.SetGap(RunKind::A_ONLY, i, j, gap);
            }
            b_break += at_b_break ? 1 : 0;
            if (j > 0) {
                const BestGap gap =
                    row ? row->Advance(here[j - 1])
                        : linked_gap(here[j - 1], RunKind::B_ONLY, rules.CostOfB(i));
                merits[index_of(RunKind::B_ONLY)] = gap.merit;
                steps.SetGap(RunKind::B_ONLY, i, j, gap);
            }
            const KindMask last_kinds = rules.LastKinds(i, j);
            for (const RunKind kind : KINDS) {
                // Only a better one: the first of equal ends is the one to take.
                if ((last_kinds & mask_of(kind)) != 0 && merits[index_of(kind)] > best) {
                    best = merits[index_of(kind)];
                    end = {best.score, i, j, kind};
                }
            }
        }
        std::swap(above, here);
    }
    return end;
}

/// ChainBreak::missing of the break before a position, 0 when it has none.
std::size_t missing_at(const std::vector<ChainBreak>& breaks, std::size_t position) {
    const auto found =
        std::lower_bound(breaks.begin(), breaks.end(), position,
                         [](const ChainBreak& b, std::size_t before) { return b.before < before; });
    return found->missing.value_or(0);
}

/// The runs of the alignment that ends at `end`, from the last to the first.
std::vector<Run> runs_backwards(const Steps& steps, const BestEnd& end, const ChainBreaks& breaks) {
    std::vector<Run> runs;
    std::size_t i = end.i;
    std::size_t j = end.j;
    RunKind kind = end.kind;
    while (i > 0 || j > 0) {
        // An agreeing gap is taken whole, and only where a gap ends: a cell inside a longer gap
        // may be the end of an agreeing one that this alignment does not have.
        std::optional<RunKind> before;
        if (kind != RunKind::MATCH && (runs.empty() || runs.back().kind != kind)) {
            before = steps.BeforeAgreeingGap(kind, i, j);
        }
        std::size_t length = 1;
        if (before) {
            length = kind == RunKind::A_ONLY ? missing_at(breaks.b, j) : missing_at(breaks.a, i);
        } else {
            before = steps.Before(kind, i, j);
        }
        append(runs, kind, length);
        i -= kind != RunKind::B_ONLY ? length : 0;
        j -= kind != RunKind::A_ONLY ? length : 0;
        kind = *before;
    }
    return runs;
}

} // namespace

std::vector<Alignment> align(std::string_view a, std::string_view b, const AlignOptions& options) {
    check_options(options);
    if (a.empty() || b.empty()) {
        return {};
    }
    const std::size_t n = a.size();
    const std::size_t m = b.size();
    Directions directions(n, m);
    Ends ends = Programme(a, b, options).Fill(directions);
    const bool local = options.mode == AlignMode::LOCAL;
    if (local && ends.score <= 0.0) {
        return {};
    }
    if (!std::isfinite(ends.score)) {
        throw std::invalid_argument("align: the scores add up beyond the range of a double");
    }
    // A single end cell cannot lie on the way to another.
    if (local && ends.cells.size() > 1) {
        prune_local(directions, n, m, ends.cells);
    }

    std::vector<Alignment> found;
    for (const EndCell& end : ends.cells) {
        const std::size_t before = found.size();
        trace_back(directions, end, ends.score, options.max_alignments, found);
        if (!local) {
            for (std::size_t k = before; k < found.size(); ++k) {
                // The free trailing residues after the end cell; at most one kind has any.
                append(found[k].runs, RunKind::A_ONLY, n - end.i);
                append(found[k].runs, RunKind::B_ONLY, m - end.j);
                found[k].a_end = n;
                found[k].b_end = m;
            }
        }
        if (found.size() == options.max_alignments) {
            break;
        }
    }
    return found;
}

Alignment align_with_breaks(std::string_view a, std::string_view b, const AlignOptions& options,
                            const ChainBreaks& breaks) {
    if (options.mode != AlignMode::GLOBAL) {
        throw std::invalid_argument("align_with_breaks: the mode must be GLOBAL");
    }
    check_scoring(options);
    check_breaks(breaks.a, a.size());
    check_breaks(breaks.b, b.size());
    if (a.empty() || b.empty()) {
        return {};
    }
    Steps steps(a.size(), b.size());
    const BestEnd end = fill_with_breaks(a, b, options, breaks, steps);
    if (!std::isfinite(end.score)) {
        throw std::invalid_argument(
            "align_with_breaks: the scores add up beyond the range of a double");
    }
    Alignment alignment{end.score, 0, a.size(), 0, b.size(), {}};
    const std::vector<Run> backwards = runs_backwards(steps, end, breaks);
    alignment.runs.assign(backwards.rbegin(), backwards.rend());
    // The free trailing residues after the end cell; at most one kind has any.
    append(alignment.runs, RunKind::A_ONLY, a.size() - end.i);
    append(alignment.runs, RunKind::B_ONLY, b.size() - end.j);
    return alignment;
}

} // namespace vallis::chem::detail::sequence
