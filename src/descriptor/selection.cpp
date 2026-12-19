#include "vallis/chem/descriptor/selection.h"

#include <stdexcept>
#include <utility>

namespace vallis::chem::descriptor {

Selection::Selection(Mode mode) : mode_(mode) {}

Selection Selection::Names(std::vector<std::string> names) {
    Selection selection(Mode::NAMES);
    selection.names_ = std::move(names);
    return selection;
}

Selection Selection::Group(std::string group) {
    Selection selection(Mode::GROUP);
    selection.group_ = std::move(group);
    return selection;
}

Selection Selection::Indices(std::vector<std::size_t> indices) {
    Selection selection(Mode::INDICES);
    selection.indices_ = std::move(indices);
    return selection;
}

std::vector<std::size_t> Selection::Resolve(const descriptor::Schema& schema) const {
    switch (mode_) {
        case Mode::NAMES: {
            std::vector<std::size_t> indices;
            indices.reserve(names_.size());
            for (const auto& name : names_) {
                indices.push_back(schema.IndexOf(name));
            }
            return indices;
        }
        case Mode::GROUP:
            return schema.IndicesForGroup(group_);
        case Mode::INDICES:
            for (const auto index : indices_) {
                if (index >= schema.Size()) {
                    throw std::out_of_range("Descriptor selection index is out of range.");
                }
            }
            return indices_;
    }
    throw std::invalid_argument("Descriptor selection mode is invalid.");
}

} // namespace vallis::chem::descriptor
