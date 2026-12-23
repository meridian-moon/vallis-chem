/// \file kind_support.h
/// \brief Helpers shared by the typed annotation classes; internal, not installed.
#pragma once

#include "vallis/chem/annotation/annotation.h"

#include <stdexcept>
#include <string>

namespace vallis::chem::annotation::detail {

/// \brief The annotation's id, or ``(no id)`` when it is unset.
inline std::string id_or_placeholder(const Annotation& a) {
    return a.GetId().empty() ? std::string("(no id)") : a.GetId();
}

/// \brief The ``annotation <id>: `` prefix of a validation message (``(no id)`` when unset).
inline std::string describe(const Annotation& a) {
    return "annotation " + id_or_placeholder(a) + ": ";
}

/// \brief Throw std::invalid_argument unless the annotation is of the expected kind.
inline void require_kind(const Annotation& a, const std::string& expected) {
    if (a.GetKind() != expected) {
        throw std::invalid_argument("annotation " + id_or_placeholder(a) + " is kind '" +
                                    a.GetKind() + "', not '" + expected + "'");
    }
}

} // namespace vallis::chem::annotation::detail
