#include "vallis/chem/annotation/motifs.h"

#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/kinds.h"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <regex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

bool is_upper(char c) { return c >= 'A' && c <= 'Z'; }

bool is_digit(char c) { return c >= '0' && c <= '9'; }

[[noreturn]] void invalid_prosite(const std::string& pattern, const std::string& reason = "") {
    throw std::invalid_argument("invalid PROSITE pattern: " + pattern +
                                (reason.empty() ? "" : ": " + reason));
}

/// Read a count of digits into an ``int``; false when it does not fit.
bool read_count(const std::string& digits, int& count) {
    const char* const end = digits.data() + digits.size();
    return std::from_chars(digits.data(), end, count).ec == std::errc();
}

/// True when the regular-expression engine takes the repeat ``{n}`` or ``{n,m}``. Its limit is
/// below INT_MAX and differs between standard libraries, so the engine itself is asked.
bool engine_accepts(const std::string& repeat) {
    try {
        std::regex expression;
        expression.assign("." + repeat, std::regex::ECMAScript);
        return true;
    } catch (const std::regex_error&) {
        return false;
    }
}

/// Translate an optional ``(n)`` or ``(n,m)`` suffix starting at ``pos``; ``pos`` ends past it.
std::string translate_repeat(const std::string& element, std::size_t& pos,
                             const std::string& pattern) {
    if (pos == element.size()) {
        return "";
    }
    if (element[pos] != '(') {
        invalid_prosite(pattern);
    }
    const std::size_t close = element.find(')', pos);
    if (close == std::string::npos || close != element.size() - 1) {
        invalid_prosite(pattern);
    }
    const std::string counts = element.substr(pos + 1, close - pos - 1);
    const std::size_t comma = counts.find(',');
    const std::string first = counts.substr(0, comma);
    const std::string second = comma == std::string::npos ? "" : counts.substr(comma + 1);
    const auto is_number = [](const std::string& s) {
        return !s.empty() && std::all_of(s.begin(), s.end(), is_digit);
    };
    if (!is_number(first) || (comma != std::string::npos && !is_number(second))) {
        invalid_prosite(pattern);
    }
    // Checked here because the regular expression's own error would not name the repeat.
    int minimum = 0;
    int maximum = 0;
    if (!read_count(first, minimum) || !read_count(second.empty() ? first : second, maximum)) {
        invalid_prosite(pattern, "the repeat (" + counts + ") has a count that is too large");
    }
    if (minimum > maximum) {
        invalid_prosite(pattern, "the repeat (" + counts + ") has a minimum above its maximum");
    }
    std::string repeat = "{" + counts + "}";
    if (!engine_accepts(repeat)) {
        invalid_prosite(pattern, "the repeat (" + counts + ") has a count that is too large");
    }
    pos = element.size();
    return repeat;
}

/// Translate the residues between brackets or braces. A ``>`` among the residues of ``[...]``
/// also accepts the C-terminus, so it is only valid in the pattern's last element.
std::string translate_class(std::string letters, bool negated, bool last, bool& c_terminus,
                            const std::string& pattern) {
    if (letters.find('<') != std::string::npos) {
        invalid_prosite(pattern, "'<' is not allowed inside brackets");
    }
    const std::size_t anchor = negated ? std::string::npos : letters.find('>');
    c_terminus = anchor != std::string::npos;
    if (c_terminus) {
        if (!last) {
            invalid_prosite(pattern, "'>' inside brackets is only allowed in the last element");
        }
        letters.erase(anchor, 1);
    }
    if (letters.empty() || !std::all_of(letters.begin(), letters.end(), is_upper)) {
        invalid_prosite(pattern);
    }
    const std::string residues = (negated ? "[^" : "[") + letters + "]";
    return c_terminus ? "(?:" + residues + "|$)" : residues;
}

std::string translate_element(const std::string& element, bool last, const std::string& pattern) {
    if (element.empty()) {
        invalid_prosite(pattern);
    }
    std::size_t pos = 1;
    std::string out;
    if (element[0] == 'x') {
        out = ".";
    } else if (is_upper(element[0])) {
        out = std::string(1, element[0]);
    } else if (element[0] == '[' || element[0] == '{') {
        const bool negated = element[0] == '{';
        const std::size_t close = element.find(negated ? '}' : ']');
        if (close == std::string::npos) {
            invalid_prosite(pattern);
        }
        bool c_terminus = false;
        out = translate_class(element.substr(1, close - 1), negated, last, c_terminus, pattern);
        pos = close + 1;
        if (c_terminus && pos < element.size() && element[pos] == '(') {
            invalid_prosite(pattern, "an element with '>' inside brackets cannot repeat");
        }
    } else {
        invalid_prosite(pattern);
    }
    return out + translate_repeat(element, pos, pattern);
}

/// One match as the half-open range [begin, end) of 0-based positions.
using Span = std::pair<std::size_t, std::size_t>;

/// Reject ``\b`` and ``\B`` outside a character class. Each search starts at an interior
/// offset with no preceding character, so these assertions would see a boundary at every
/// position; libc++ also ignores match_prev_avail for ``^``, so they cannot be supported.
void reject_word_boundaries(const std::string& regex_text, const std::string& pattern) {
    bool in_class = false;
    for (std::size_t i = 0; i < regex_text.size(); ++i) {
        const char c = regex_text[i];
        if (c == '\\') {
            ++i; // the escaped character is never an assertion on its own
            if (!in_class && i < regex_text.size() &&
                (regex_text[i] == 'b' || regex_text[i] == 'B')) {
                throw std::invalid_argument(
                    "word-boundary assertions are not supported in motif patterns: " + pattern);
            }
        } else if (c == '[') {
            in_class = true;
        } else if (c == ']') {
            in_class = false;
        }
    }
}

/// Check and compile a pattern once, before anything is searched, so a bad pattern throws
/// even when there is nothing to search.
std::regex compile_pattern(const std::string& regex_text, const std::string& pattern) {
    reject_word_boundaries(regex_text, pattern);
    try {
        return std::regex(regex_text, std::regex::ECMAScript);
    } catch (const std::regex_error& error) {
        throw std::invalid_argument("invalid regular expression '" + pattern +
                                    "': " + error.what());
    }
}

std::vector<Span> find_spans(const std::string& sequence, const std::regex& expression) {
    std::vector<Span> spans;
    const char* const first = sequence.data();
    const char* const last = first + sequence.size();
    std::cmatch match;
    for (std::size_t start = 0; start < sequence.size(); ++start) {
        // Each search starts at a new beginning, so ``^`` would match at every position
        // without match_not_bol. match_prev_avail is avoided: libc++ then still lets ``^``
        // match (hence the word-boundary rejection above).
        auto flags = std::regex_constants::match_continuous;
        if (start > 0) {
            flags |= std::regex_constants::match_not_bol;
        }
        if (!std::regex_search(first + start, last, match, expression, flags)) {
            continue;
        }
        // A pattern that can match nothing would add an empty region at every position,
        // which has no residues to point at, so zero-length matches are skipped.
        const auto length = static_cast<std::size_t>(match.length(0));
        if (length > 0) {
            spans.emplace_back(start, start + length);
        }
    }
    return spans;
}

bool is_entity_reference(const std::string& reference_id) {
    return reference_id.starts_with("entity:");
}

RegionAnnotation new_motif(const std::string& pattern, const MotifOptions& options) {
    RegionAnnotation motif;
    motif.SetRegionType(REGION_MOTIF);
    motif.SetPattern(pattern);
    if (!options.label.empty()) {
        motif.SetLabel(options.label);
    }
    motif.SetProvenance(options.provenance);
    return motif;
}

void collect_reference_matches(const AnnotationSet& set, const std::string& pattern,
                               const std::regex& expression, const MotifOptions& options,
                               std::vector<Annotation>& out) {
    for (const ReferenceSequence& reference : set.References()) {
        for (const Span& span : find_spans(reference.sequence, expression)) {
            RegionAnnotation motif = new_motif(pattern, options);
            motif.AddTarget(Target::ReferenceRange(reference.id, static_cast<int>(span.first) + 1,
                                                   static_cast<int>(span.second)));
            out.push_back(std::move(motif));
        }
    }
}

void collect_chain_matches(const AnnotationSet& set, const std::string& pattern,
                           const std::regex& expression, const MotifOptions& options,
                           std::vector<Annotation>& out) {
    const std::vector<SequenceMap> maps = set.SequenceMaps();
    // The entity map gives matches a REFERENCE_RANGE, so it is preferred whatever the order the
    // chain's maps were added in.
    const SequenceMap* found = nullptr;
    for (const SequenceMap& map : maps) {
        if (map.GetChain() != options.chain || map.GetComponent() != options.component) {
            continue;
        }
        if (is_entity_reference(map.GetReferenceId())) {
            found = &map;
            break;
        }
        if (found == nullptr) {
            found = &map;
        }
    }
    if (found == nullptr) {
        throw std::invalid_argument("no sequence map for chain " + options.chain);
    }
    const SequenceMap& map = *found;
    const std::vector<ConstructResidue>& residues = map.GetResidues();
    const bool entity = is_entity_reference(map.GetReferenceId());
    for (const Span& span : find_spans(map.ConstructSequence(), expression)) {
        std::vector<ResidueKey> observed;
        int reference_begin = -1;
        int reference_end = -1;
        for (std::size_t i = span.first; i < span.second; ++i) {
            if (residues[i].observed) {
                observed.push_back(residues[i].key);
            }
            const int reference = entity ? map.ConstructToReference(static_cast<int>(i) + 1) : -1;
            if (reference != -1) {
                reference_begin = reference_begin == -1 ? reference : reference_begin;
                reference_end = reference;
            }
        }
        if (observed.empty() && reference_begin == -1) {
            continue;
        }
        RegionAnnotation motif = new_motif(pattern, options);
        // Independent of the fragment: a wholly unobserved match keeps only its range.
        if (observed.size() < span.second - span.first) {
            motif.SetProperty("partially_observed", Value::FromBool(true));
        }
        if (!observed.empty()) {
            motif.AddTarget(Target::FragmentOfResidues(std::move(observed)));
        }
        if (reference_begin != -1) {
            motif.AddTarget(
                Target::ReferenceRange(map.GetReferenceId(), reference_begin, reference_end));
        }
        out.push_back(std::move(motif));
    }
}

} // namespace

std::string prosite_to_regex(const std::string& pattern) {
    std::string body = pattern;
    if (!body.empty() && body.back() == '.') {
        body.pop_back();
    }
    std::string prefix;
    std::string suffix;
    if (!body.empty() && body.front() == '<') {
        prefix = "^";
        body.erase(0, 1);
    }
    if (!body.empty() && body.back() == '>') {
        suffix = "$";
        body.pop_back();
    }
    std::string out = prefix;
    std::size_t begin = 0;
    while (true) {
        const std::size_t dash = body.find('-', begin);
        const std::size_t end = dash == std::string::npos ? body.size() : dash;
        out +=
            translate_element(body.substr(begin, end - begin), dash == std::string::npos, pattern);
        if (dash == std::string::npos) {
            break;
        }
        begin = dash + 1;
    }
    return out + suffix;
}

std::vector<std::string> find_motifs(AnnotationSet& set, const std::string& pattern,
                                     const MotifOptions& options) {
    const std::regex expression = compile_pattern(
        options.syntax == MotifSyntax::PROSITE ? prosite_to_regex(pattern) : pattern, pattern);
    std::vector<Annotation> motifs;
    if (options.chain.empty()) {
        collect_reference_matches(set, pattern, expression, options, motifs);
    } else {
        collect_chain_matches(set, pattern, expression, options, motifs);
    }
    if (motifs.empty()) {
        return {};
    }
    // All or none, so a failing add leaves the set unchanged.
    return detail::AnnotationSetAccess::AddAll(set, std::move(motifs));
}

} // namespace vallis::chem::annotation
