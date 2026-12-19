#ifndef VALLIS_DESCRIPTOR_SELECTION_H
#define VALLIS_DESCRIPTOR_SELECTION_H

#include "vallis/chem/descriptor/schema.h"

#include <cstddef>
#include <string>
#include <vector>

namespace vallis::chem::descriptor {

class Selection {
public:
    static Selection Names(std::vector<std::string> names);
    static Selection Group(std::string group);
    static Selection Indices(std::vector<std::size_t> indices);

    std::vector<std::size_t> Resolve(const descriptor::Schema& schema) const;

private:
    enum class Mode {
        NAMES,
        GROUP,
        INDICES,
    };

    explicit Selection(Mode mode);

    Mode mode_;
    std::vector<std::string> names_;
    std::string group_;
    std::vector<std::size_t> indices_;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_SELECTION_H
