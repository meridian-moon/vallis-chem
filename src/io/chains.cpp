#include "vallis/chem/io/chains.h"

#include <oechem.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../detail/chain_names.h"
#include "structure/structure_chains.h"
#include "vallis/chem/annotation/attach.h"
#include "vallis/chem/annotation/renumber.h"
#include "vallis/chem/io/structure/chains.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

namespace vallis::chem::io {

namespace {

using Names = std::map<std::string, std::string>;
using Chains = std::set<std::string>;

/// A molecule and the header data to give it.
struct Header {
    OEChem::OEMolBase* mol;
    structure::Structure source;
    Chains chains; ///< that the source knows, those of the atoms included
};

bool has_header(const OEChem::OEMolBase& mol) {
    return OEChem::OEHasPDBData(mol) || OEChem::OEHasMMCIFData(mol);
}

/// The molecules that have the atoms of \p mol: a multi-conformer molecule and its conformers, also
/// when \p mol is one of them, else \p mol alone.
std::vector<OEChem::OEMolBase*> molecules_sharing_atoms(OEChem::OEMolBase& mol) {
    auto* parent = dynamic_cast<OEChem::OEMCMolBase*>(&mol);
    if (auto* conformer = dynamic_cast<OEChem::OEConfBase*>(&mol)) parent = &conformer->GetMCMol();
    if (parent == nullptr) return {&mol};
    std::vector<OEChem::OEMolBase*> molecules{parent};
    for (OESystem::OEIter<OEChem::OEConfBase> c = parent->GetConfs(); c; ++c)
        molecules.push_back(c);
    return molecules;
}

/// The structure of the first of some molecules, with one model.
///
/// With several conformers from_oemol makes a structure of several models. The MMCIF block of a
/// file with one model disagrees with it, so from_oemol would read the header from the PDB pairs
/// instead, which lack some of its data. One conformer is enough.
structure::Structure read_first(const std::vector<OEChem::OEMolBase*>& molecules) {
    const OEChem::OEMolBase& first = *molecules.front();
    if (molecules.size() <= 2) return structure::from_oemol(first);
    OEChem::OEGraphMol single(*molecules[1]);
    OEChem::OEClearPDBData(single);
    OEChem::OEClearMMCIFData(single);
    OEChem::OECopyPDBData(single, first);
    OEChem::OECopyMMCIFData(single, first);
    single.SetTitle(first.GetTitle());
    return structure::from_oemol(single);
}

/// The headers to change: that of the first molecule, which write_header also gives its conformers,
/// or, when it has none, that of each conformer with one.
std::vector<Header> read_headers(const std::vector<OEChem::OEMolBase*>& molecules) {
    std::vector<Header> headers;
    const auto add = [&headers](OEChem::OEMolBase* mol, structure::Structure source) {
        Chains chains = structure::chain_names(source).ids;
        headers.push_back({mol, std::move(source), std::move(chains)});
    };
    if (has_header(*molecules.front())) {
        add(molecules.front(), read_first(molecules));
        return headers;
    }
    for (OEChem::OEMolBase* mol : molecules) {
        if (has_header(*mol)) add(mol, structure::from_oemol(*mol));
    }
    return headers;
}

void write_headers(const std::vector<Header>& headers) {
    // write_header changes nothing when it throws, which is enough for one molecule only.
    if (headers.size() > 1) {
        for (const Header& header : headers) {
            OEChem::OEGraphMol trial(*header.mol);
            structure::write_header(header.source, trial);
        }
    }
    for (const Header& header : headers) structure::write_header(header.source, *header.mol);
}

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

/// The chain of an atom as from_oemol reads it.
std::string chain_of(const OEChem::OEAtomBase& atom) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(&atom);
    std::string chain = trimmed(residue.GetExtChainID());
    return chain.empty() ? trimmed(std::string(1, residue.GetChainID())) : chain;
}

/// Every chain that an atom or a header names.
Chains known_chains(const OEChem::OEMolBase& mol, const std::vector<Header>& headers) {
    Chains chains;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        chains.insert(chain_of(*a));
    for (const Header& header : headers) chains.insert(header.chains.begin(), header.chains.end());
    return chains;
}

bool has_attached_set(const OEChem::OEMolBase& mol) {
    return mol.HasData(OESystem::OEGetTag(annotation::ANNOTATIONS_TAG));
}

void rename_atoms(OEChem::OEMolBase& mol, const Names& names) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const std::string chain = chain_of(*a);
        const auto name = names.find(chain);
        if (name == names.end()) continue;
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(a);
        // OEChem's PDB reader has no label ids and gives an atom its chain as the subchain, with a
        // blank entity.
        const std::string entity = residue.GetEntityID();
        const bool has_label_ids = entity.find_first_not_of(' ') != std::string::npos;
        if (!has_label_ids && trimmed(residue.GetSubChainID()) == chain)
            residue.SetSubChainID(name->second.c_str());
        residue.SetExtChainID(name->second.c_str());
        OEChem::OEAtomSetResidue(a, residue);
    }
}

} // namespace

void rename_chains(OEChem::OEMolBase& mol, const std::map<std::string, std::string>& names,
                   AttachedAnnotations attached) {
    const std::string function = "io: rename_chains";
    if (attached != AttachedAnnotations::THROW && attached != AttachedAnnotations::CLEAR &&
        attached != AttachedAnnotations::REWRITE) {
        throw std::invalid_argument(function +
                                    ": 'attached' is not a value of AttachedAnnotations");
    }
    if (names.empty()) return;
    const std::vector<OEChem::OEMolBase*> molecules = molecules_sharing_atoms(mol);
    std::vector<Header> headers = read_headers(molecules);
    const Chains known = known_chains(*molecules.front(), headers);
    for (const auto& [from, to] : names) chem::detail::check_chain_is_known(from, known, function);
    const Names changed = chem::detail::changed_chain_names(names, known, function);
    structure::check_null_name(changed, known, function);
    if (changed.empty()) return;

    std::vector<std::pair<OEChem::OEMolBase*, annotation::AnnotationSet>> sets;
    for (OEChem::OEMolBase* molecule : molecules) {
        if (!has_attached_set(*molecule)) continue;
        if (attached == AttachedAnnotations::THROW) {
            throw std::invalid_argument(
                function +
                ": the molecule, or a conformer of it, has an attached annotation set, which names "
                "residues by chain; clear or rewrite it");
        }
        if (attached == AttachedAnnotations::REWRITE) {
            sets.emplace_back(molecule, annotation::rename_chains(
                                            annotation::get_annotations(*molecule), changed));
        }
    }
    for (Header& header : headers) {
        Names of_header;
        for (const auto& name : changed) {
            if (header.chains.count(name.first) != 0) of_header.insert(name);
        }
        structure::rename_chains(header.source, of_header);
    }

    write_headers(headers);
    if (attached == AttachedAnnotations::CLEAR) {
        for (OEChem::OEMolBase* molecule : molecules) annotation::clear_annotations(*molecule);
    }
    for (const auto& [molecule, set] : sets) annotation::set_annotations(*molecule, set);
    rename_atoms(*molecules.front(), changed);
}

void remove_chains(OEChem::OEMolBase& mol, const std::set<std::string>& chains) {
    if (chains.empty()) return;
    const std::vector<OEChem::OEMolBase*> molecules = molecules_sharing_atoms(mol);
    std::vector<Header> headers = read_headers(molecules);
    OEChem::OEMolBase& owner = *molecules.front();
    const Chains known = known_chains(owner, headers);
    for (const std::string& chain : chains)
        chem::detail::check_chain_is_known(chain, known, "io: remove_chains");
    for (Header& header : headers) {
        Chains of_header;
        for (const std::string& chain : chains) {
            if (header.chains.count(chain) != 0) of_header.insert(chain);
        }
        structure::remove_chains(header.source, of_header);
    }
    write_headers(headers);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = owner.GetAtoms(); a; ++a) {
        if (chains.count(chain_of(*a)) != 0) owner.DeleteAtom(a);
    }
}

} // namespace vallis::chem::io
