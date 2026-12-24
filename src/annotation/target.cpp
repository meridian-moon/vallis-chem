#include "vallis/chem/annotation/target.h"

#include <oechem.h>

#include <cctype>
#include <stdexcept>

namespace vallis::chem::annotation {

namespace {

std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

char blank_to_space(char value) { return value == '\0' ? ' ' : value; }

} // namespace

char normalize_insertion_code(char insertion_code) {
    if (insertion_code == '\0') {
        return ' ';
    }
    // ASCII only: std::toupper would depend on the locale and on negative chars.
    if (insertion_code >= 'a' && insertion_code <= 'z') {
        return static_cast<char>(insertion_code - 'a' + 'A');
    }
    return insertion_code;
}

bool SameName(const ResidueKey& a, const ResidueKey& b) {
    return a.name.empty() || b.name.empty() || a.name == b.name;
}

ResidueKey residue_key_of(const OEChem::OEAtomBase& atom, const std::string& component) {
    ResidueKey key;
    key.component = component;
    // OpenEye synthesises a default residue (UNL, number 1) for any atom that
    // has no residue data of its own, even inside a molecule that has residues
    // elsewhere. The decision must be per atom so such atoms keep an empty key.
    if (!OEChem::OEHasResidue(&atom)) {
        return key;
    }
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&atom);
    key.chain = trim(residue.GetExtChainID());
    key.number = residue.GetResidueNumber();
    key.insertion_code = normalize_insertion_code(residue.GetInsertCode());
    key.name = trim(residue.GetName());
    return key;
}

AtomKey atom_key_of(const OEChem::OEAtomBase& atom, const std::string& component) {
    AtomKey key;
    key.residue = residue_key_of(atom, component);
    key.atom_name = trim(atom.GetName());
    key.alt_loc = OEChem::OEHasResidue(&atom)
                      ? blank_to_space(OEChem::OEAtomGetResidue(&atom).GetAlternateLocation())
                      : ' ';
    return key;
}

char normalize_alt_loc(char alt_loc) { return alt_loc == '\0' ? ' ' : alt_loc; }

std::pair<int, int> residue_order(int number, char insertion_code) {
    const char code = normalize_insertion_code(insertion_code);
    if (code == ' ') {
        return {number, 0};
    }
    if (code >= 'A' && code <= 'Z') {
        return {number, 1 + (code - 'A')};
    }
    // Non-letters rank after every letter and keep byte order among themselves. Masking keeps
    // the rank non-negative for a char with the high bit set.
    constexpr int LETTERS = 26;
    return {number, 1 + LETTERS + (static_cast<unsigned char>(code) & 0x7F)};
}

bool Target::operator==(const Target& o) const {
    return form == o.form && role == o.role && atom == o.atom && residue == o.residue &&
           chain == o.chain && component == o.component && begin_number == o.begin_number &&
           normalize_insertion_code(begin_insertion_code) ==
               normalize_insertion_code(o.begin_insertion_code) &&
           end_number == o.end_number &&
           normalize_insertion_code(end_insertion_code) ==
               normalize_insertion_code(o.end_insertion_code) &&
           reference_id == o.reference_id && begin == o.begin && end == o.end &&
           atom_name == o.atom_name && atoms == o.atoms && residues == o.residues &&
           interaction_type == o.interaction_type && begin_atoms == o.begin_atoms &&
           end_atoms == o.end_atoms && point == o.point && conformer == o.conformer;
}

Target Target::Atom(AtomKey key, std::string role) {
    Target t;
    t.form = TargetForm::ATOM;
    t.role = std::move(role);
    t.atom = std::move(key);
    return t;
}

Target Target::Residue(ResidueKey key, std::string role) {
    Target t;
    t.form = TargetForm::RESIDUE;
    t.role = std::move(role);
    t.residue = std::move(key);
    return t;
}

Target Target::ResidueRange(std::string chain, int begin_number, char begin_icode, int end_number,
                            char end_icode, std::string role, std::string component) {
    Target t;
    t.form = TargetForm::RESIDUE_RANGE;
    t.role = std::move(role);
    t.chain = std::move(chain);
    t.component = std::move(component);
    t.begin_number = begin_number;
    t.begin_insertion_code = normalize_insertion_code(begin_icode);
    t.end_number = end_number;
    t.end_insertion_code = normalize_insertion_code(end_icode);
    return t;
}

Target Target::ReferenceRange(std::string reference_id, int begin, int end, std::string role) {
    Target t;
    t.form = TargetForm::REFERENCE_RANGE;
    t.role = std::move(role);
    t.reference_id = std::move(reference_id);
    t.begin = begin;
    t.end = end;
    return t;
}

Target Target::FragmentOfAtoms(std::vector<AtomKey> atoms, std::string role) {
    Target t;
    t.form = TargetForm::FRAGMENT;
    t.role = std::move(role);
    t.atoms = std::move(atoms);
    return t;
}

Target Target::FragmentOfResidues(std::vector<ResidueKey> residues, std::string role) {
    Target t;
    t.form = TargetForm::FRAGMENT;
    t.role = std::move(role);
    t.residues = std::move(residues);
    return t;
}

Target Target::Component(std::string tag, std::string role) {
    Target t;
    t.form = TargetForm::COMPONENT;
    t.role = std::move(role);
    t.component = std::move(tag);
    return t;
}

Target Target::Interaction(std::string type, std::vector<AtomKey> begin, std::vector<AtomKey> end,
                           std::string role) {
    Target t;
    t.form = TargetForm::INTERACTION;
    t.role = std::move(role);
    t.interaction_type = std::move(type);
    t.begin_atoms = std::move(begin);
    t.end_atoms = std::move(end);
    return t;
}

Target Target::Point(Point3 point, std::string role) {
    Target t;
    t.form = TargetForm::POINT;
    t.role = std::move(role);
    t.point = point;
    return t;
}

void Target::Check() const {
    if (conformer < -1) {
        throw std::invalid_argument("target conformer must be -1 (unset) or a valid index");
    }
    switch (form) {
        case TargetForm::REFERENCE_RANGE:
            if (reference_id.empty()) {
                throw std::invalid_argument("reference range target needs a reference_id");
            }
            if (begin < 1) {
                throw std::invalid_argument("reference range positions are 1-based");
            }
            // begin is at least 1 here, so begin - 1 cannot overflow where end + 1 would.
            if (begin - 1 > end) {
                throw std::invalid_argument("reference range begin must not exceed end + 1");
            }
            if (!atom_name.empty() && begin != end) {
                throw std::invalid_argument("atom_name needs a reference range of one position");
            }
            break;
        case TargetForm::RESIDUE_RANGE:
            if (residue_order(end_number, end_insertion_code) <
                residue_order(begin_number, begin_insertion_code)) {
                throw std::invalid_argument("residue range ends before it begins");
            }
            break;
        case TargetForm::FRAGMENT:
            if (atoms.empty() && residues.empty()) {
                throw std::invalid_argument("fragment target needs at least one atom or residue");
            }
            break;
        case TargetForm::COMPONENT:
            if (component.empty()) {
                throw std::invalid_argument("component target needs a tag");
            }
            break;
        case TargetForm::INTERACTION:
            if (interaction_type.empty()) {
                throw std::invalid_argument("interaction target needs a type");
            }
            if (begin_atoms.empty() || end_atoms.empty()) {
                throw std::invalid_argument("interaction target needs atoms on both sides");
            }
            break;
        case TargetForm::ATOM:
        case TargetForm::RESIDUE:
        case TargetForm::POINT:
            break;
    }
}

} // namespace vallis::chem::annotation

namespace {
std::size_t combine_hash(std::size_t seed, std::size_t value) {
    return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U));
}
} // namespace

std::size_t std::hash<vallis::chem::annotation::ResidueKey>::operator()(
    const vallis::chem::annotation::ResidueKey& key) const noexcept {
    std::size_t h = std::hash<std::string>{}(key.chain);
    h = combine_hash(h, std::hash<int>{}(key.number));
    h = combine_hash(
        h,
        std::hash<char>{}(vallis::chem::annotation::normalize_insertion_code(key.insertion_code)));
    return combine_hash(h, std::hash<std::string>{}(key.component));
}

std::size_t std::hash<vallis::chem::annotation::AtomKey>::operator()(
    const vallis::chem::annotation::AtomKey& key) const noexcept {
    std::size_t h = std::hash<vallis::chem::annotation::ResidueKey>{}(key.residue);
    h = combine_hash(h, std::hash<std::string>{}(key.atom_name));
    return combine_hash(
        h, std::hash<char>{}(vallis::chem::annotation::normalize_alt_loc(key.alt_loc)));
}
