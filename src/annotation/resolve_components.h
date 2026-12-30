/// \file resolve_components.h
/// \brief Resolving over tagged component molecules, the step under the design-unit overload.
#pragma once

#include "vallis/chem/annotation/resolve.h"

#include <functional>
#include <string>

namespace vallis::chem::annotation::detail {

/// \brief Takes one component: its tag and its molecule, which is only read during the call.
using ComponentVisitor = std::function<void(const std::string& tag, const OEChem::OEMolBase& mol)>;

/// \brief Resolve a set over the components ``for_each_component`` passes to its visitor.
///
/// ``resolve`` walks a design unit's components through this. OEDesignUnit stores a single
/// conformer per component, so this is also where components with several conformers, whose
/// rules ``resolve`` documents, can be given.
Resolution resolve_components(
    const AnnotationSet& set,
    const std::function<void(const ComponentVisitor&)>& for_each_component,
    const ResolveOptions& options = {});

} // namespace vallis::chem::annotation::detail
