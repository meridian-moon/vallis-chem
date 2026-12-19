/// \file json_common.h
/// \brief Names and helpers shared by the JSON reader and writer.
#pragma once

#include "vallis/chem/annotation/mime.h"
#include "vallis/chem/annotation/target.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cstring>
#include <string>
#include <utility>

namespace vallis::chem::annotation::detail {

/// Ordered so the writer's key order is the order of insertion.
using Json = nlohmann::ordered_json;

#ifndef _WIN32
/// \brief Creates a new file next to `path` that only its owner can access.
///
/// The name is `<path>.tmp-<counter>-<random>`; the file is created exclusively (mode 0600,
/// whatever the umask) so its contents are never readable by others while being written.
/// \returns the open descriptor and the file name, or a descriptor of -1 and an empty name
///          when no file could be created.
std::pair<int, std::string> create_private_temporary(const std::string& path);
#endif

/// Spellings of the three non-finite reals in the tagged ``real`` form.
constexpr const char* REAL_NAN = "NaN";
constexpr const char* REAL_POSITIVE_INFINITY = "Infinity";
constexpr const char* REAL_NEGATIVE_INFINITY = "-Infinity";

/// \brief The enumerator name of a target form, as written in ``form``.
inline const char* target_form_name(TargetForm form) {
    switch (form) {
        case TargetForm::ATOM:
            return "ATOM";
        case TargetForm::RESIDUE:
            return "RESIDUE";
        case TargetForm::RESIDUE_RANGE:
            return "RESIDUE_RANGE";
        case TargetForm::REFERENCE_RANGE:
            return "REFERENCE_RANGE";
        case TargetForm::FRAGMENT:
            return "FRAGMENT";
        case TargetForm::COMPONENT:
            return "COMPONENT";
        case TargetForm::INTERACTION:
            return "INTERACTION";
        case TargetForm::POINT:
            return "POINT";
    }
    return "ATOM";
}

/// \brief Look up a form by name; returns false for an unknown name.
inline bool parse_target_form(const std::string& name, TargetForm& out) {
    static constexpr std::array<TargetForm, 8> FORMS = {
        TargetForm::ATOM,          TargetForm::RESIDUE,
        TargetForm::RESIDUE_RANGE, TargetForm::REFERENCE_RANGE,
        TargetForm::FRAGMENT,      TargetForm::COMPONENT,
        TargetForm::INTERACTION,   TargetForm::POINT};
    for (TargetForm form : FORMS) {
        if (name == target_form_name(form)) {
            out = form;
            return true;
        }
    }
    return false;
}

/// \brief True when the MIME type is one of the five molecule formats.
inline bool is_molecule_mime(const std::string& mime) {
    for (const char* known : {MIME_OEB, MIME_SMILES, MIME_SDF, MIME_MMCIF, MIME_PDB}) {
        if (mime == known) {
            return true;
        }
    }
    return false;
}

} // namespace vallis::chem::annotation::detail
