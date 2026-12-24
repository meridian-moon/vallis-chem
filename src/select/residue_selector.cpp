/**
 * @file residue_selector.cpp
 * @brief Selector, ResidueSelector, and utility function implementations.
 */

#include "vallis/chem/select/residue_selector.h"
#include "vallis/chem/select/error.h"
#include "vallis/chem/select/select.h"
#include "vallis/chem/select/selection.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <regex>
#include <tuple>
#include <utility>
#include <vector>

#include <oechem.h>

namespace vallis::chem::select {

namespace {
int parse_selector_residue_number(const std::string& token) {
    try {
        size_t consumed = 0;
        const long long value = std::stoll(token, &consumed);
        if (consumed != token.size() || value < std::numeric_limits<int>::min() ||
            value > std::numeric_limits<int>::max()) {
            throw SelectionError("Invalid residue number in selector: " + token);
        }
        return static_cast<int>(value);
    } catch (const SelectionError&) {
        throw;
    } catch (const std::exception&) {
        throw SelectionError("Invalid residue number in selector: " + token);
    }
}

std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

// An empty field is a wildcard, so a field that is blank but present must not become empty.
std::string trim_keeping_blank(const std::string& text) {
    std::string trimmed = trim(text);
    return trimmed.empty() && !text.empty() ? " " : trimmed;
}

// A residue has no wildcards, so a blank value of one is written as one space.
std::string blank_as_space(const std::string& text) { return trim(text).empty() ? " " : text; }
} // namespace

// ============================================================================
// Selector
// ============================================================================

Selector Selector::FromAtom(const OEChem::OEAtomBase& atom) {
    const OEChem::OEResidue res = OEChem::OEAtomGetResidue(&atom);
    return FromResidue(res);
}

Selector Selector::FromResidue(const OEChem::OEResidue& res) {
    return {blank_as_space(res.GetName()), res.GetResidueNumber(),
            blank_as_space(trim(res.GetExtChainID())), std::string(1, res.GetInsertCode())};
}

Selector Selector::FromString(const std::string& selector_str) {
    // Split on every colon, so that empty fields at the end count too.
    std::vector<std::string> parts;
    std::size_t begin = 0;
    for (std::size_t colon = selector_str.find(':'); colon != std::string::npos;
         colon = selector_str.find(':', begin)) {
        parts.push_back(selector_str.substr(begin, colon - begin));
        begin = colon + 1;
    }
    parts.push_back(selector_str.substr(begin));

    if (parts.size() != 4) {
        throw SelectionError("Invalid selector format: " + selector_str +
                             " (expected NAME:NUMBER:ICODE:CHAIN)");
    }

    const std::string number = trim(parts[1]);
    Selector selector(trim_keeping_blank(parts[0]),
                      number.empty() ? 0 : parse_selector_residue_number(number),
                      trim_keeping_blank(parts[3]), trim_keeping_blank(parts[2]));
    selector.any_residue_number = number.empty();
    return selector;
}

std::string Selector::ToString() const {
    const std::string number = any_residue_number ? "" : std::to_string(residue_number);
    return name + ":" + number + ":" + insert_code + ":" + chain;
}

bool Selector::Matches(const Selector& residue) const {
    if ((!any_residue_number && residue_number != residue.residue_number) ||
        (!chain.empty() && chain != residue.chain) ||
        (!insert_code.empty() && insert_code != residue.insert_code)) {
        return false;
    }
    return name.empty() || trim(name) == trim(residue.name);
}

bool Selector::operator<(const Selector& other) const {
    return std::tie(chain, residue_number, any_residue_number, insert_code, name) <
           std::tie(other.chain, other.residue_number, other.any_residue_number, other.insert_code,
                    other.name);
}

bool Selector::operator>(const Selector& other) const { return other < *this; }

bool Selector::operator<=(const Selector& other) const { return !(other < *this); }

bool Selector::operator>=(const Selector& other) const { return !(*this < other); }

bool Selector::operator==(const Selector& other) const {
    return std::tie(name, residue_number, any_residue_number, chain, insert_code) ==
           std::tie(other.name, other.residue_number, other.any_residue_number, other.chain,
                    other.insert_code);
}

bool Selector::operator!=(const Selector& other) const { return !(*this == other); }

// ============================================================================
// ResidueSelector
// ============================================================================

ResidueSelector::ResidueSelector(const std::string& selector_str)
    : ResidueSelector(parse_selector_set(selector_str)) {}

ResidueSelector::ResidueSelector(const std::set<Selector>& selectors) {
    for (const Selector& selector : selectors) {
        Selector trimmed = selector;
        trimmed.name = trim_keeping_blank(selector.name);
        if (trimmed.name.empty() || trimmed.chain.empty() || trimmed.insert_code.empty() ||
            trimmed.any_residue_number) {
            wildcards_.push_back(std::move(trimmed));
        } else {
            exact_.insert(std::move(trimmed));
        }
    }
}

ResidueSelector::ResidueSelector(const ResidueSelector& other)
    : exact_(other.exact_), wildcards_(other.wildcards_) {}

ResidueSelector::~ResidueSelector() = default;

bool ResidueSelector::operator()(const OEChem::OEAtomBase& atom) const {
    // Matches compares names trimmed, so both sides of the lookup are trimmed as well, with a blank
    // name as one space on both.
    Selector residue = Selector::FromAtom(atom);
    residue.name = trim_keeping_blank(residue.name);
    return exact_.count(residue) > 0 ||
           std::any_of(wildcards_.begin(), wildcards_.end(),
                       [&](const Selector& selector) { return selector.Matches(residue); });
}

OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* ResidueSelector::CreateCopy() const {
    return new ResidueSelector(*this);
}

// ============================================================================
// Utility functions
// ============================================================================

std::set<Selector> parse_selector_set(const std::string& selector_str) {
    std::set<Selector> result;
    // Split on comma, semicolon, ampersand, tab, and newline
    static const std::regex delimiter(R"([,;&\t\n]+)");

    std::sregex_token_iterator it(selector_str.begin(), selector_str.end(), delimiter, -1);
    for (std::sregex_token_iterator end; it != end; ++it) {
        std::string token = it->str();
        const auto start = token.find_first_not_of(" \r");
        if (start == std::string::npos) continue;
        token.erase(0, start);
        // Spaces at the end are the CHAIN field of a residue with a blank chain, so only the
        // carriage returns among them go.
        const auto tail =
            token.begin() + static_cast<std::ptrdiff_t>(token.find_last_not_of(" \r") + 1);
        token.erase(std::remove(tail, token.end(), '\r'), token.end());
        result.insert(Selector::FromString(token));
    }
    return result;
}

std::set<Selector> mol_to_selector_set(const OEChem::OEMolBase& mol) {
    std::set<Selector> result;
    for (OESystem::OEIter atom = mol.GetAtoms(); atom; ++atom) {
        result.insert(Selector::FromAtom(*atom));
    }
    return result;
}

std::set<Selector> selector_set(OEChem::OEMolBase& mol, const Selection& selection) {
    const Select selector(mol, selection);
    return selector_set(selector);
}

std::set<Selector> selector_set(const Select& selector) {
    std::set<Selector> result;
    for (OESystem::OEIter atom = selector.GetMol().GetAtoms(); atom; ++atom) {
        if (selector(*atom)) {
            result.insert(Selector::FromAtom(*atom));
        }
    }
    return result;
}

std::set<Selector> selector_set(OEChem::OEMolBase& mol, const std::string& selection_str) {
    const Selection selection = Selection::Parse(selection_str);
    return selector_set(mol, selection);
}

std::set<std::string> str_selector_set(OEChem::OEMolBase& mol, const std::string& selection_str) {
    std::set<std::string> result;
    for (const Selector& selector : selector_set(mol, selection_str)) {
        result.insert(selector.ToString());
    }
    return result;
}

std::string get_selector_string(const OEChem::OEAtomBase& atom) {
    return Selector::FromAtom(atom).ToString();
}

} // namespace vallis::chem::select
