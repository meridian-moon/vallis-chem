#include "ligand/atom_labels.h"

#include "vallis/chem/health/detail/common.h"

#include <string>
#include <utility>

namespace vallis::chem::health::ligand {

std::vector<AtomRef> message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms) {
    std::vector<AtomRef> refs;
    refs.reserve(atoms.size());
    for (const OEChem::OEAtomBase* atom : atoms) {
        AtomRef ref = make_atom_ref(atom);
        if (ref.atom_name.empty()) {
            ref.atom_name = std::string(OEChem::OEGetAtomicSymbol(atom->GetAtomicNum())) +
                            std::to_string(atom->GetIdx() + 1);
        }
        refs.push_back(std::move(ref));
    }
    return refs;
}

} // namespace vallis::chem::health::ligand
