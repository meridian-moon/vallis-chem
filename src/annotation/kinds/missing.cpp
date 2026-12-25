#include "vallis/chem/annotation/kinds.h"

#include "kind_support.h"

#include <limits>
#include <stdexcept>

namespace vallis::chem::annotation {

static_assert(sizeof(MissingAnnotation) == sizeof(Annotation));

namespace {
using detail::describe;

Target anchor(const ResidueKey& residue, const char* atom_name) {
    return Target::Atom(AtomKey{residue, atom_name, ' '}, ROLE_ANCHOR);
}

std::size_t expected_anchors(const std::string& segment_position) {
    return segment_position == SEGMENT_INTERNAL ? 2 : 1;
}
} // namespace

int MissingAnnotation::GetLength() const {
    return HasProperty("length") ? static_cast<int>(GetProperty("length").AsInt()) : -1;
}

void MissingAnnotation::SetLength(int length) {
    if (length == -1) {
        RemoveProperty("length");
        return;
    }
    SetProperty("length", Value::FromInt(length));
}

std::string MissingAnnotation::GetSegmentPosition() const {
    return HasProperty("segment_position") ? GetProperty("segment_position").AsString()
                                           : std::string();
}

void MissingAnnotation::SetSegmentPosition(std::string segment_position) {
    SetProperty("segment_position", Value::FromString(std::move(segment_position)));
}

std::vector<std::string> MissingAnnotation::GetAtomNames() const {
    std::vector<std::string> names;
    if (HasProperty("atom_names")) {
        for (const Value& item : GetProperty("atom_names").AsList()) {
            names.push_back(item.AsString());
        }
    }
    return names;
}

void MissingAnnotation::SetAtomNames(std::vector<std::string> atom_names) {
    std::vector<Value> items;
    items.reserve(atom_names.size());
    for (std::string& name : atom_names) {
        items.push_back(Value::FromString(std::move(name)));
    }
    SetProperty("atom_names", Value::FromList(std::move(items)));
}

std::vector<Target> MissingAnnotation::Anchors() const { return TargetsWithRole(ROLE_ANCHOR); }

MissingAnnotation MissingAnnotation::Residues(std::string segment_position, int length,
                                              const ResidueKey* before, const ResidueKey* after) {
    MissingAnnotation missing;
    missing.SetMissingType(MISSING_RESIDUES);
    missing.SetSegmentPosition(std::move(segment_position));
    missing.SetLength(length);
    if (before != nullptr) {
        missing.AddTarget(anchor(*before, "C"));
    }
    if (after != nullptr) {
        missing.AddTarget(anchor(*after, "N"));
    }
    missing.Validate();
    return missing;
}

MissingAnnotation MissingAnnotation::ResiduesBetween(std::string segment_position, int length,
                                                     const ResidueKey& before,
                                                     const ResidueKey& after) {
    return Residues(std::move(segment_position), length, &before, &after);
}

MissingAnnotation MissingAnnotation::ResiduesAfter(std::string segment_position, int length,
                                                   const ResidueKey& before) {
    return Residues(std::move(segment_position), length, &before, nullptr);
}

MissingAnnotation MissingAnnotation::ResiduesBefore(std::string segment_position, int length,
                                                    const ResidueKey& after) {
    return Residues(std::move(segment_position), length, nullptr, &after);
}

MissingAnnotation MissingAnnotation::Atoms(const ResidueKey& residue,
                                           std::vector<std::string> atom_names) {
    MissingAnnotation missing;
    missing.SetMissingType(MISSING_ATOMS);
    missing.AddTarget(Target::Residue(residue));
    missing.SetAtomNames(std::move(atom_names));
    missing.Validate();
    return missing;
}

MissingAnnotation MissingAnnotation::FromAnnotation(const Annotation& annotation) {
    detail::require_kind(annotation, KIND_MISSING);
    MissingAnnotation missing;
    static_cast<Annotation&>(missing) = annotation;
    missing.Validate();
    return missing;
}

void MissingAnnotation::Validate() const {
    Annotation::Validate();
    const std::string& type = GetType();
    if (type.empty()) {
        throw std::invalid_argument(describe(*this) + "a missing annotation needs a type");
    }
    if (type == MISSING_RESIDUES) {
        const bool known_position = HasProperty("segment_position") &&
                                    GetProperty("segment_position").Kind() == ValueKind::STRING &&
                                    (GetSegmentPosition() == SEGMENT_N_TERMINAL ||
                                     GetSegmentPosition() == SEGMENT_INTERNAL ||
                                     GetSegmentPosition() == SEGMENT_C_TERMINAL);
        if (!known_position) {
            throw std::invalid_argument(describe(*this) +
                                        "missing residues need a segment_position of "
                                        "n_terminal, internal or c_terminal");
        }
        if (HasProperty("length")) {
            const Value& length = GetProperty("length");
            if (length.Kind() != ValueKind::INTEGER || length.AsInt() < 0 ||
                length.AsInt() > std::numeric_limits<int>::max()) {
                throw std::invalid_argument(describe(*this) +
                                            "length must be a non-negative integer that fits in "
                                            "an int");
            }
        }
        const std::vector<Target> anchors = Anchors();
        // The C anchor is the residue before the gap and the N anchor the one after it.
        std::size_t c_anchors = 0;
        std::size_t n_anchors = 0;
        for (const Target& target : anchors) {
            if (target.form != TargetForm::ATOM) {
                throw std::invalid_argument(describe(*this) +
                                            "missing-residue ANCHOR targets must be ATOM targets");
            }
            c_anchors += target.atom.atom_name == "C" ? 1 : 0;
            n_anchors += target.atom.atom_name == "N" ? 1 : 0;
        }
        const std::string& position = GetSegmentPosition();
        const std::size_t wanted_c = position == SEGMENT_N_TERMINAL ? 0 : 1;
        const std::size_t wanted_n = position == SEGMENT_C_TERMINAL ? 0 : 1;
        // The spec asks for "the anchors that exist": a gap with no observed residue on
        // either side, such as a construct with nothing observed, has none at all.
        if (!anchors.empty() && (anchors.size() != expected_anchors(position) ||
                                 c_anchors != wanted_c || n_anchors != wanted_n)) {
            throw std::invalid_argument(
                describe(*this) + "a " + position + " gap needs " + std::to_string(wanted_c) +
                " C and " + std::to_string(wanted_n) + " N ANCHOR atom target(s), found " +
                std::to_string(anchors.size()) + " anchor(s)");
        }
    } else if (type == MISSING_ATOMS) {
        const std::vector<Target> subjects = TargetsWithRole(ROLE_SUBJECT);
        if (subjects.size() != 1 || subjects[0].form != TargetForm::RESIDUE) {
            throw std::invalid_argument(describe(*this) +
                                        "missing atoms need exactly one SUBJECT target, of form "
                                        "RESIDUE, found " +
                                        std::to_string(subjects.size()) + " subject(s)");
        }
        if (!HasProperty("atom_names") || GetProperty("atom_names").Kind() != ValueKind::LIST ||
            GetProperty("atom_names").AsList().empty()) {
            throw std::invalid_argument(describe(*this) +
                                        "missing atoms need a non-empty atom_names list");
        }
        for (const Value& item : GetProperty("atom_names").AsList()) {
            if (item.Kind() != ValueKind::STRING) {
                throw std::invalid_argument(describe(*this) + "atom_names must hold strings");
            }
        }
    }
    // Other type strings pass: the spec allows them for every kind, and the shape checks
    // above apply only to the types this class knows.
}

} // namespace vallis::chem::annotation
