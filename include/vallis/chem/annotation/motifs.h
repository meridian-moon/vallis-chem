/// \file motifs.h
/// \brief Sequence motif search over reference sequences and chain constructs.
#pragma once

#include "vallis/chem/annotation/provenance.h"

#include <string>
#include <vector>

namespace vallis::chem::annotation {

class AnnotationSet;

/// \brief The syntax of a motif pattern.
enum class MotifSyntax {
    PROSITE, ///< PROSITE syntax, such as ``C-x(2,4)-C-x(3)-[LIVMFYWC]``.
    REGEX    ///< An ECMAScript regular expression.
};

/// \brief What to search and how find_motifs stamps the annotations it adds.
struct MotifOptions {
    MotifSyntax syntax = MotifSyntax::PROSITE;
    std::string chain;     ///< Search this chain's construct; empty searches every reference.
    std::string component; ///< Component of the chain's sequence map (design units).
    std::string label;     ///< Label of every annotation when not empty.
    Provenance provenance; ///< Provenance of every annotation.
};

/// \brief Translate a PROSITE pattern to an ECMAScript regular expression.
///
/// Elements are separated by ``-``: ``x`` is any residue, ``[ABC]`` one of the listed
/// residues, ``{ABC}`` any residue but those, ``(n)`` and ``(n,m)`` repeat counts, a leading
/// ``<`` anchors the start and a trailing ``>`` the end; a trailing ``.`` is dropped. In the
/// last element a ``>`` may stand inside square brackets, where it means "or the C-terminus":
/// ``A-[ST>]`` is A followed by S, by T or by the end of the sequence. Such an element takes no
/// repeat count, and ``<`` is not allowed inside brackets. ``n`` may not exceed ``m``, and a
/// repeat count must be one that ``std::regex`` accepts: the limit depends on the standard
/// library (2147483639 with libc++) and is always below 2147483648. The error names a repeat that
/// breaks either rule.
/// \throws std::invalid_argument naming the pattern when it is not valid PROSITE syntax.
std::string prosite_to_regex(const std::string& pattern);

/// \brief Add a ``motif`` RegionAnnotation per match of a pattern and return their ids.
///
/// Without ``options.chain`` every reference sequence of the set is searched and each match
/// is a REFERENCE_RANGE subject. With it, the construct of a sequence map of that chain and
/// component is searched: the map whose reference id starts with ``entity:`` when there is one,
/// else the first map added. Each match is a FRAGMENT subject of the observed residues it
/// covers, plus a REFERENCE_RANGE for an ``entity:`` map, and ``partially_observed`` is true
/// when some covered positions are unobserved (also when none is observed and only the range
/// is kept). A match with neither an observed residue nor an entity range is not added. Matches may
/// overlap (one is tried at each start position) and zero-length matches are skipped. REGEX
/// patterns may use ``^`` and ``$`` (start and end of the whole sequence) but not the word-boundary
/// assertions, a backslash followed by b or B (a backslash and b inside a character class is a
/// backspace and is allowed): every search starts at an interior offset without the preceding
/// residue, so they cannot be evaluated correctly, and protein sequences are all word characters
/// anyway.
/// \throws std::invalid_argument for an invalid pattern, a REGEX pattern with a word-boundary
/// assertion, or a chain with no sequence map; the set is unchanged when it throws.
std::vector<std::string> find_motifs(AnnotationSet& set, const std::string& pattern,
                                     const MotifOptions& options = {});

} // namespace vallis::chem::annotation
