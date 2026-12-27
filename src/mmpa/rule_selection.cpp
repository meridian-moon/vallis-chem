#include "vallis/chem/mmpa/rule_selection.h"

#include "vallis/chem/mmpa/error.h"

#include "smarts_matcher.h"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace vallis::chem::mmpa {

namespace {

std::string enumerator_message(const char* field, int value) {
    return std::string("unsupported ") + field + ": " + std::to_string(value);
}

void require_known(RuleView rule_view) {
    switch (rule_view) {
        case RuleView::MMPDB_COMPATIBLE:
        case RuleView::OPENEYE_NATIVE:
            return;
    }
    throw std::invalid_argument(enumerator_message("rule_view", static_cast<int>(rule_view)));
}

// --- where expressions -------------------------------------------------------
//
// oemmpa matched the expression with the Python regex
//   ^\s*([A-Za-z_][A-Za-z0-9_]*)\s*(>=|<=|==|>|<)\s*([0-9]+)\s*$
// and, when it did not match, reported the first whitespace-separated token
// as an unsupported variable if it was a Python identifier other than count or
// radius. The scanner below is that regex: the identifier and the operators
// cannot share a character, so no backtracking is needed.

/// Byte length of the Python whitespace character (``str.isspace``, which is
/// also what the regex ``\s``, ``strip`` and ``split`` use) at ``position``,
/// or 0. UTF-8 lead bytes of these characters are never continuation bytes,
/// so a scan that steps one byte over anything else cannot land inside one.
std::size_t space_length(std::string_view text, std::size_t position) {
    const auto at = [&](std::size_t offset) {
        return static_cast<unsigned char>(text[position + offset]);
    };
    const unsigned char first = at(0);
    // \t \n \v \f \r, the four ASCII separators U+001C..U+001F, and space.
    if ((first >= 0x09 && first <= 0x0D) || (first >= 0x1C && first <= 0x20)) {
        return 1;
    }
    const std::size_t remaining = text.size() - position;
    if (first == 0xC2 && remaining >= 2 && (at(1) == 0x85 || at(1) == 0xA0)) {
        return 2; // U+0085, U+00A0
    }
    if (remaining >= 3) {
        const unsigned char second = at(1);
        const unsigned char third = at(2);
        const bool general_punctuation_space =
            first == 0xE2 && second == 0x80 &&
            ((third >= 0x80 && third <= 0x8A) || third == 0xA8 || third == 0xA9 || third == 0xAF);
        if ((first == 0xE1 && second == 0x9A && third == 0x80) || // U+1680
            general_punctuation_space || // U+2000..U+200A, U+2028, U+2029, U+202F
            (first == 0xE2 && second == 0x81 && third == 0x9F) || // U+205F
            (first == 0xE3 && second == 0x80 && third == 0x80)) { // U+3000
            return 3;
        }
    }
    return 0;
}

std::size_t skip_spaces(std::string_view text, std::size_t position) {
    while (position < text.size()) {
        const std::size_t length = space_length(text, position);
        if (length == 0) {
            break;
        }
        position += length;
    }
    return position;
}

bool is_ascii_digit(char c) { return c >= '0' && c <= '9'; }

bool is_identifier_start(char c) {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

bool is_identifier_char(char c) { return is_identifier_start(c) || is_ascii_digit(c); }

/// The first whitespace-separated token of the stripped expression, as
/// ``expression.strip().split(maxsplit=1)[0]``; empty for a blank expression.
std::string_view first_token(std::string_view text) {
    const std::size_t start = skip_spaces(text, 0);
    std::size_t end = start;
    while (end < text.size() && space_length(text, end) == 0) {
        ++end;
    }
    return text.substr(start, end - start);
}

/// Python's ``str.isidentifier`` for the fallback message. ASCII follows
/// Python exactly. Every non-ASCII byte is taken as an identifier
/// character, which is right for letters (Python's XID classes) and differs
/// only for a non-ASCII symbol, which then gets the variable message rather
/// than the expression message; both are InvalidQueryError.
bool is_python_identifier(std::string_view token) {
    if (token.empty() || is_ascii_digit(token.front())) {
        return false;
    }
    return std::all_of(token.begin(), token.end(), [](char c) {
        return static_cast<unsigned char>(c) >= 0x80 || is_identifier_char(c);
    });
}

enum class Comparison { GREATER, GREATER_EQUAL, EQUAL, LESS_EQUAL, LESS };

/// A parsed where expression; compared against each row without reparsing.
struct WhereClause {
    bool over_radius = false;
    Comparison comparison = Comparison::EQUAL;
    /// Python's int() is unbounded; a literal past the 64-bit range saturates,
    /// which compares the same against a count or radius.
    std::uint64_t value = 0;

    bool Accepts(const RuleEnvironmentStatistics& row) const {
        const std::uint64_t lhs = over_radius ? row.GetRadius() : row.GetCount();
        switch (comparison) {
            case Comparison::GREATER:
                return lhs > value;
            case Comparison::GREATER_EQUAL:
                return lhs >= value;
            case Comparison::EQUAL:
                return lhs == value;
            case Comparison::LESS_EQUAL:
                return lhs <= value;
            case Comparison::LESS:
                return lhs < value;
        }
        return false;
    }
};

std::optional<Comparison> scan_comparison(std::string_view text, std::size_t& position) {
    const std::string_view rest = text.substr(position);
    // Two-character operators first, as the regex alternation tries them.
    static constexpr std::pair<std::string_view, Comparison> OPERATORS[] = {
        {">=", Comparison::GREATER_EQUAL}, {"<=", Comparison::LESS_EQUAL},
        {"==", Comparison::EQUAL},         {">", Comparison::GREATER},
        {"<", Comparison::LESS},
    };
    for (const auto& [symbol, comparison] : OPERATORS) {
        if (rest.starts_with(symbol)) {
            position += symbol.size();
            return comparison;
        }
    }
    return std::nullopt;
}

WhereClause parse_where(const std::string& expression) {
    const std::string_view text = expression;
    std::size_t position = skip_spaces(text, 0);
    const std::size_t name_start = position;
    if (position < text.size() && is_identifier_start(text[position])) {
        while (position < text.size() && is_identifier_char(text[position])) {
            ++position;
        }
    }
    const std::string_view name = text.substr(name_start, position - name_start);

    bool matched = !name.empty();
    std::optional<Comparison> comparison;
    std::uint64_t value = 0;
    if (matched) {
        position = skip_spaces(text, position);
        comparison = scan_comparison(text, position);
        matched = comparison.has_value();
    }
    if (matched) {
        position = skip_spaces(text, position);
        const std::size_t digits_start = position;
        constexpr std::uint64_t MAX = std::numeric_limits<std::uint64_t>::max();
        while (position < text.size() && is_ascii_digit(text[position])) {
            const auto digit = static_cast<std::uint64_t>(text[position] - '0');
            value = value > (MAX - digit) / 10 ? MAX : value * 10 + digit;
            ++position;
        }
        matched = position > digits_start && skip_spaces(text, position) == text.size();
    }

    if (!matched) {
        const std::string_view token = first_token(text);
        if (is_python_identifier(token) && token != "count" && token != "radius") {
            throw InvalidQueryError("unsupported where variable: " + std::string(token));
        }
        throw InvalidQueryError("unsupported where expression: " + expression);
    }
    if (name != "count" && name != "radius") {
        throw InvalidQueryError("unsupported where variable: " + std::string(name));
    }
    return WhereClause{name == "radius", *comparison, value};
}

// --- rule views --------------------------------------------------------------

/// oemmpa's _mmpdb_compatible_group_key: everything but the direction.
struct GroupKey {
    std::string_view property_name;
    unsigned int radius = 0;
    std::string_view smarts;
    std::string_view pseudo_smiles;
    std::string_view parent_smarts;
    std::string_view low_smiles;
    std::string_view high_smiles;

    bool operator==(const GroupKey&) const = default;
};

std::size_t combine(std::size_t seed, std::size_t value) { return seed * 1000003u ^ value; }

/// Leaves out the pseudo-SMILES and parent SMARTS: they are long, and for a
/// given SMARTS they rarely differ, so hashing them costs more than the
/// collisions it avoids. Equality still compares every field.
struct GroupKeyHash {
    std::size_t operator()(const GroupKey& key) const {
        const std::hash<std::string_view> hash;
        std::size_t h = hash(key.property_name);
        h = combine(h, std::hash<unsigned int>()(key.radius));
        h = combine(h, hash(key.smarts));
        h = combine(h, hash(key.low_smiles));
        return combine(h, hash(key.high_smiles));
    }
};

GroupKey group_key(const RuleEnvironmentStatistics& row) {
    std::string_view low = row.GetFromSmiles();
    std::string_view high = row.GetToSmiles();
    if (high < low) {
        std::swap(low, high);
    }
    return GroupKey{row.GetPropertyName(),
                    row.GetRadius(),
                    row.GetSmarts(),
                    row.GetPseudoSmiles(),
                    row.GetParentSmarts(),
                    low,
                    high};
}

/// oemmpa's _mmpdb_compatible_row_key; the smaller row represents its group.
bool represents_before(const RuleEnvironmentStatistics& a, const RuleEnvironmentStatistics& b) {
    const std::uint64_t a_id = a.GetRuleEnvironmentId();
    const std::uint64_t b_id = b.GetRuleEnvironmentId();
    return std::tie(a.GetFromSmiles(), a.GetToSmiles(), a_id) <
           std::tie(b.GetFromSmiles(), b.GetToSmiles(), b_id);
}

std::vector<const RuleEnvironmentStatistics*> view_rows(
    const std::vector<RuleEnvironmentStatistics>& rows, RuleView rule_view) {
    require_known(rule_view);
    std::vector<const RuleEnvironmentStatistics*> view;
    view.reserve(rows.size());
    if (rule_view == RuleView::OPENEYE_NATIVE) {
        for (const RuleEnvironmentStatistics& row : rows) {
            view.push_back(&row);
        }
        return view;
    }
    // A group keeps the slot of its first row, as a Python dict keeps the
    // insertion position of a key whose value is replaced.
    std::unordered_map<GroupKey, std::size_t, GroupKeyHash> slots;
    slots.reserve(rows.size());
    for (const RuleEnvironmentStatistics& row : rows) {
        const auto [slot, inserted] = slots.try_emplace(group_key(row), view.size());
        if (inserted) {
            view.push_back(&row);
        } else if (represents_before(row, *view[slot->second])) {
            view[slot->second] = &row;
        }
    }
    return view;
}

std::vector<RuleEnvironmentStatistics> copy_rows(
    const std::vector<const RuleEnvironmentStatistics*>& rows) {
    std::vector<RuleEnvironmentStatistics> copies;
    copies.reserve(rows.size());
    for (const RuleEnvironmentStatistics* row : rows) {
        copies.push_back(*row);
    }
    return copies;
}

/// oemmpa's _score_key without its id component, which outranks compares
/// separately because ids are unsigned.
std::pair<std::int64_t, std::int64_t> score_key(const RuleEnvironmentStatistics& row,
                                                RuleScore score) {
    const auto radius = static_cast<std::int64_t>(row.GetRadius());
    const auto count = static_cast<std::int64_t>(row.GetCount());
    switch (score) {
        case RuleScore::LARGEST_RADIUS:
            return {radius, count};
        case RuleScore::SMALLEST_RADIUS:
            return {-radius, count};
        case RuleScore::LARGEST_COUNT:
            return {count, radius};
        case RuleScore::SMALLEST_COUNT:
            return {-count, radius};
    }
    throw std::invalid_argument(enumerator_message("score", static_cast<int>(score)));
}

/// (property, transform), the identity a selection keeps one row of.
struct TransformKey {
    std::string_view property_name;
    std::string_view transform;

    bool operator==(const TransformKey&) const = default;
};

struct TransformKeyHash {
    std::size_t operator()(const TransformKey& key) const {
        const std::hash<std::string_view> hash;
        return combine(hash(key.property_name), hash(key.transform));
    }
};

} // namespace

void RuleSelection::Validate() const {
    if (min_radius < 0 || min_radius > 5) {
        throw std::invalid_argument("min_radius must be in 0..5");
    }
    if (max_radius < 0 || max_radius > 5) {
        throw std::invalid_argument("max_radius must be in 0..5");
    }
    if (min_radius > max_radius) {
        throw std::invalid_argument("min_radius must be less than or equal to max_radius");
    }
    if (min_pairs < 0) {
        throw std::invalid_argument("min_pairs must be greater than or equal to zero");
    }
    switch (score) {
        case RuleScore::LARGEST_RADIUS:
        case RuleScore::SMALLEST_RADIUS:
        case RuleScore::LARGEST_COUNT:
        case RuleScore::SMALLEST_COUNT:
            break;
        default:
            throw std::invalid_argument(enumerator_message("score", static_cast<int>(score)));
    }
    switch (aggregation) {
        case Aggregation::AVG:
        case Aggregation::MEDIAN:
            break;
        default:
            throw std::invalid_argument(
                enumerator_message("aggregation", static_cast<int>(aggregation)));
    }
    require_known(rule_view);
}

std::vector<const RuleEnvironmentStatistics*> detail::filter_rule_environment_rows(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform) {
    selection.Validate();
    // Both are parsed before any row is read, SMARTS first, as oemmpa
    // compiled the SMARTS and then parsed the expression.
    std::optional<SmartsMatcher> matcher;
    if (selection.variable_smarts.has_value()) {
        matcher.emplace(*selection.variable_smarts);
    }
    std::optional<WhereClause> where;
    if (selection.where.has_value()) {
        where = parse_where(*selection.where);
    }

    std::vector<const RuleEnvironmentStatistics*> kept = view_rows(rows, selection.rule_view);
    const auto min_pairs = static_cast<std::uint32_t>(selection.min_pairs);
    const auto min_radius = static_cast<unsigned int>(selection.min_radius);
    const auto max_radius = static_cast<unsigned int>(selection.max_radius);
    // Every test is a predicate of the row alone, so their order only
    // changes cost: the SMARTS match, the one that parses molecules, runs last.
    std::erase_if(kept, [&](const RuleEnvironmentStatistics* row) {
        if (selection.property_name.has_value() &&
            row->GetPropertyName() != *selection.property_name) {
            return true;
        }
        if (transform.has_value() && row->GetTransformSmiles() != *transform) {
            return true;
        }
        if (row->GetRadius() < min_radius || row->GetRadius() > max_radius ||
            row->GetCount() < min_pairs) {
            return true;
        }
        if (where.has_value() && !where->Accepts(*row)) {
            return true;
        }
        return matcher.has_value() &&
               !(matcher->Matches(row->GetFromSmiles()) || matcher->Matches(row->GetToSmiles()));
    });
    return kept;
}

bool detail::outranks(const RuleEnvironmentStatistics& candidate,
                      const RuleEnvironmentStatistics& current, RuleScore score) {
    const auto candidate_key = score_key(candidate, score);
    const auto current_key = score_key(current, score);
    if (candidate_key != current_key) {
        return candidate_key > current_key;
    }
    // oemmpa's key ends in -id, so the smaller id ranks higher.
    return candidate.GetRuleEnvironmentId() < current.GetRuleEnvironmentId();
}

RuleEnvironmentPrediction detail::predict_from_row(const RuleEnvironmentStatistics& row,
                                                   Aggregation aggregation,
                                                   std::optional<double> value) {
    RuleEnvironmentPrediction prediction;
    prediction.rule_environment_id = row.GetRuleEnvironmentId();
    prediction.transform = row.GetTransformSmiles();
    prediction.property_name = row.GetPropertyName();
    prediction.aggregation = aggregation;
    prediction.predicted_delta = row.PredictedDelta(aggregation);
    if (value.has_value()) {
        prediction.predicted_value = *value + prediction.predicted_delta;
    }
    prediction.count = row.GetCount();
    prediction.radius = row.GetRadius();
    prediction.smarts = row.GetSmarts();
    prediction.pseudosmiles = row.GetPseudoSmiles();
    if (row.HasStd()) {
        prediction.std = row.GetStd();
    }
    if (row.HasPValue()) {
        prediction.p_value = row.GetPValue();
    }
    return prediction;
}

std::vector<RuleEnvironmentStatistics> select_rule_view(
    const std::vector<RuleEnvironmentStatistics>& rows, RuleView rule_view) {
    return copy_rows(view_rows(rows, rule_view));
}

std::vector<RuleEnvironmentStatistics> filter_rule_environments(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform) {
    return copy_rows(detail::filter_rule_environment_rows(rows, selection, transform));
}

std::vector<RuleEnvironmentStatistics> select_rule_environments(
    const std::vector<RuleEnvironmentStatistics>& rows, const RuleSelection& selection,
    const std::optional<std::string>& transform) {
    const std::vector<const RuleEnvironmentStatistics*> kept =
        detail::filter_rule_environment_rows(rows, selection, transform);

    std::vector<const RuleEnvironmentStatistics*> best;
    std::unordered_map<TransformKey, std::size_t, TransformKeyHash> slots;
    for (const RuleEnvironmentStatistics* row : kept) {
        const auto [slot, inserted] = slots.try_emplace(
            TransformKey{row->GetPropertyName(), row->GetTransformSmiles()}, best.size());
        if (inserted) {
            best.push_back(row);
        } else if (detail::outranks(*row, *best[slot->second], selection.score)) {
            best[slot->second] = row;
        }
    }
    std::vector<RuleEnvironmentStatistics> selected = copy_rows(best);
    std::stable_sort(selected.begin(), selected.end(),
                     [](const RuleEnvironmentStatistics& a, const RuleEnvironmentStatistics& b) {
                         const std::uint64_t a_id = a.GetRuleEnvironmentId();
                         const std::uint64_t b_id = b.GetRuleEnvironmentId();
                         return std::tie(a.GetPropertyName(), a.GetTransformSmiles(), a_id) <
                                std::tie(b.GetPropertyName(), b.GetTransformSmiles(), b_id);
                     });
    return selected;
}

RuleEnvironmentPrediction predict_rule_environment_delta(
    const std::vector<RuleEnvironmentStatistics>& rows, const std::string& transform,
    const RuleSelection& selection, std::optional<double> value) {
    const std::vector<const RuleEnvironmentStatistics*> kept =
        detail::filter_rule_environment_rows(rows, selection, transform);
    if (kept.empty()) {
        throw std::out_of_range(transform);
    }
    const RuleEnvironmentStatistics* selected = kept.front();
    for (const RuleEnvironmentStatistics* row : kept) {
        if (detail::outranks(*row, *selected, selection.score)) {
            selected = row;
        }
    }
    return detail::predict_from_row(*selected, selection.aggregation, value);
}

} // namespace vallis::chem::mmpa
