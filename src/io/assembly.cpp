/// \file assembly.cpp
/// \brief list_assemblies and expand_assembly: the assemblies of REMARK 350 and of mmCIF, those
/// with products of operators included, and their copies of chains.

#include "vallis/chem/io/assembly.h"

#include <oechem.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "chain_copies.h"
#include "structure/mmcif_carriers.h"
#include "structure/pdb_format.h"
#include "vallis/chem/io/structure/oemol_bridge.h"

namespace vallis::chem::io {

namespace {

namespace st = structure;
using geometry::RigidTransform;

/// An assembly with the motion of each of its operations; none for one the file does not define.
struct Resolved {
    AssemblyInfo info;
    std::vector<std::vector<std::optional<RigidTransform>>> transforms; ///< by part, by operation
};

RigidTransform rigid(const st::Transform& t) {
    RigidTransform out;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) out.rotation[i][j] = t.m[i][j];
        out.translation[i] = t.t[i];
    }
    return out;
}

/// \p outer after \p inner.
RigidTransform product(const RigidTransform& outer, const RigidTransform& inner) {
    RigidTransform out;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < 3; ++k) sum += outer.rotation[i][k] * inner.rotation[k][j];
            out.rotation[i][j] = sum;
        }
    }
    out.translation = outer.Apply(inner.translation);
    return out;
}

bool is_identity(const RigidTransform& t) {
    constexpr double TOLERANCE = 1e-6;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            if (std::fabs(t.rotation[i][j] - (i == j ? 1.0 : 0.0)) > TOLERANCE) return false;
        }
        if (std::fabs(t.translation[i]) > TOLERANCE) return false;
    }
    return true;
}

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

std::optional<int> integer(const std::string& text) {
    if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos ||
        text.size() > 9) {
        return std::nullopt;
    }
    return std::stoi(text);
}

// --- rows kept whole
// ------------------------------------------------------------------------------

/// The rows of a category kept whole, as maps from item to literal text ("" for a null).
std::vector<std::map<std::string, std::string>> rows_of(const st::Structure& s,
                                                        const std::string& category) {
    std::vector<std::map<std::string, std::string>> out;
    for (const st::RawCategory& raw : s.extra_rows) {
        if (st::lower(raw.name) != category) continue;
        for (const std::vector<std::string>& row : raw.rows) {
            std::map<std::string, std::string> values;
            for (std::size_t i = 0; i < raw.items.size() && i < row.size(); ++i)
                values[st::lower(raw.items[i])] = st::text_from_raw(row[i]);
            out.push_back(std::move(values));
        }
    }
    return out;
}

std::string value_of(const std::map<std::string, std::string>& row, const std::string& item) {
    const auto it = row.find(item);
    return it == row.end() ? std::string() : trimmed(it->second);
}

/// The operators of `_pdbx_struct_oper_list` by id: rows kept whole (ids that are no numbers,
/// such as X0) and those of the model.
std::map<std::string, RigidTransform> cif_operators(const st::Structure& s) {
    std::map<std::string, RigidTransform> out;
    for (const st::Operator& op : s.operators) out.emplace(std::to_string(op.id), rigid(op.op));
    for (const auto& row : rows_of(s, "_pdbx_struct_oper_list")) {
        RigidTransform t;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::string row_number = std::to_string(i + 1);
            for (std::size_t j = 0; j < 3; ++j) {
                const std::string item =
                    "matrix[" + row_number + "][" + std::to_string(j + 1) + "]";
                const std::string value = value_of(row, item);
                if (!value.empty()) t.rotation[i][j] = st::leading_double(value);
            }
            const std::string value = value_of(row, "vector[" + row_number + "]");
            if (!value.empty()) t.translation[i] = st::leading_double(value);
        }
        out.emplace(value_of(row, "id"), t);
    }
    return out;
}

/// The expression \p expression of assembly \p id, refused by \p function: the start of a message.
std::string refusal(const std::string& function, const std::string& expression,
                    const std::string& id) {
    return function + ": the operator expression '" + expression + "' of assembly '" + id + "'";
}

/// The refusal of an expression that gives more than MAX_ASSEMBLY_OPERATIONS operations.
std::invalid_argument too_many_operations(const std::string& function,
                                          const std::string& expression, const std::string& id) {
    return std::invalid_argument(refusal(function, expression, id) + " gives more than " +
                                 std::to_string(st::MAX_ASSEMBLY_OPERATIONS) + " operations");
}

/// The factors of an oper_expression: "1", "1,2,3", "(1-60)" and "(X0)(1-60)" give one list of
/// ids for each pair of parentheses, or one for an expression without them.
///
/// A range names only operators the file defines, so one longer than the \p defined operators,
/// and a factor of more than MAX_ASSEMBLY_OPERATIONS ids, which no product can hold, are refused
/// before they are spelled out; \p function and \p id name the refusal.
std::vector<std::vector<std::string>> expression_factors(const std::string& expression,
                                                         std::size_t defined,
                                                         const std::string& function,
                                                         const std::string& id) {
    std::vector<std::string> groups;
    if (expression.find('(') == std::string::npos) {
        groups.push_back(expression);
    } else {
        std::size_t pos = 0;
        while ((pos = expression.find('(', pos)) != std::string::npos) {
            const std::size_t end = expression.find(')', pos);
            if (end == std::string::npos) break;
            groups.push_back(expression.substr(pos + 1, end - pos - 1));
            pos = end + 1;
        }
    }
    std::vector<std::vector<std::string>> factors;
    for (const std::string& group : groups) {
        std::vector<std::string> ids;
        std::size_t pos = 0;
        while (pos <= group.size()) {
            std::size_t end = group.find(',', pos);
            if (end == std::string::npos) end = group.size();
            const std::string item = trimmed(group.substr(pos, end - pos));
            pos = end + 1;
            if (item.empty()) continue;
            const std::size_t dash = item.find('-');
            const std::optional<int> first =
                dash == std::string::npos ? std::nullopt : integer(item.substr(0, dash));
            const std::optional<int> last =
                dash == std::string::npos ? std::nullopt : integer(item.substr(dash + 1));
            const bool range = first && last && *first <= *last;
            const std::size_t count = range ? static_cast<std::size_t>(*last - *first) + 1 : 1;
            if (range && count > defined) {
                throw std::invalid_argument(
                    refusal(function, expression, id) + " has a range of " + std::to_string(count) +
                    " operators; the file defines " + std::to_string(defined));
            }
            if (count > st::MAX_ASSEMBLY_OPERATIONS - ids.size())
                throw too_many_operations(function, expression, id);
            if (range) {
                for (int n = *first; n <= *last; ++n) ids.push_back(std::to_string(n));
            } else {
                ids.push_back(item);
            }
        }
        if (!ids.empty()) factors.push_back(std::move(ids));
    }
    return factors;
}

/// The operations of the oper_expression \p expression of assembly \p id, with their motions: a
/// product names its factors joined by "-" and applies the right one first. One of more than
/// MAX_ASSEMBLY_OPERATIONS operations is refused, with \p function, before they are built.
void add_operations(const std::string& expression, const std::string& id,
                    const std::string& function,
                    const std::map<std::string, RigidTransform>& operators, AssemblyPart& part,
                    std::vector<std::optional<RigidTransform>>& transforms) {
    const std::vector<std::vector<std::string>> factors =
        expression_factors(expression, operators.size(), function, id);
    std::size_t count = 1;
    for (const std::vector<std::string>& factor : factors) {
        // Each factor holds at most MAX_ASSEMBLY_OPERATIONS ids and count stays at most that, so
        // the product cannot overflow.
        count *= factor.size();
        if (count > st::MAX_ASSEMBLY_OPERATIONS)
            throw too_many_operations(function, expression, id);
    }
    std::vector<std::pair<std::string, std::optional<RigidTransform>>> done = {
        {"", RigidTransform()}};
    for (const std::vector<std::string>& factor : factors) {
        std::vector<std::pair<std::string, std::optional<RigidTransform>>> next;
        for (const auto& [name, transform] : done) {
            for (const std::string& operator_id : factor) {
                const auto op = operators.find(operator_id);
                std::optional<RigidTransform> moved;
                if (transform && op != operators.end()) moved = product(*transform, op->second);
                std::string joined = name;
                if (!joined.empty()) joined += '-';
                joined += operator_id;
                next.emplace_back(std::move(joined), moved);
            }
        }
        done = std::move(next);
    }
    for (auto& [name, transform] : done) {
        if (name.empty()) continue;
        part.operations.push_back(std::move(name));
        transforms.push_back(transform);
    }
}

/// Sub-assemblies of icosahedral, point and helical entries, which REMARK 350 does not list; the
/// rule of the mmCIF reader.
bool is_sub_assembly(const std::string& details) {
    const std::string d = st::lower(details);
    for (const char* prefix : {"icosahedral", "crystal asymmetric unit", "point asymmetric unit",
                               "helical asymmetric unit"}) {
        if (d.starts_with(prefix)) return true;
    }
    return false;
}

/// Parts made from the generator rows kept whole that name the assembly \p id; \p function names
/// a refusal.
void add_kept_parts(const st::Structure& s, const std::string& id, const std::string& function,
                    const std::map<std::string, RigidTransform>& operators,
                    const std::map<std::string, std::string>& label_chains, Resolved& resolved) {
    for (const auto& row : rows_of(s, "_pdbx_struct_assembly_gen")) {
        if (value_of(row, "assembly_id") != id) continue;
        AssemblyPart part;
        part.chains = st::derived_assembly_chains(label_chains, value_of(row, "asym_id_list"));
        std::vector<std::optional<RigidTransform>> transforms;
        add_operations(value_of(row, "oper_expression"), id, function, operators, part, transforms);
        resolved.info.parts.push_back(std::move(part));
        resolved.transforms.push_back(std::move(transforms));
    }
}

std::vector<Resolved> resolve(const st::Structure& s, const std::string& function) {
    std::vector<Resolved> out;
    const std::map<std::string, RigidTransform> operators = cif_operators(s);
    const std::map<std::string, std::string> label_chains = st::label_asym_chains(s);
    for (const st::Assembly& a : s.assemblies) {
        Resolved resolved;
        resolved.info.id = a.id;
        resolved.info.author_unit = a.author_unit;
        resolved.info.software_unit = a.software_unit;
        for (const st::AssemblyGen& gen : a.gens) {
            AssemblyPart part;
            part.chains = gen.chains;
            std::vector<std::optional<RigidTransform>> transforms;
            for (int id : gen.oper_ids) {
                const auto op = std::find_if(s.operators.begin(), s.operators.end(),
                                             [id](const st::Operator& o) { return o.id == id; });
                if (op == s.operators.end()) {
                    part.operations.push_back(std::to_string(id));
                    transforms.emplace_back();
                    continue;
                }
                // REMARK 350 restarts its serials in each biomolecule; the reader keeps the serial
                // where it could not be the id.
                part.operations.push_back(
                    std::to_string(op->pdb_serial != 0 ? op->pdb_serial : id));
                transforms.emplace_back(rigid(op->op));
            }
            resolved.info.parts.push_back(std::move(part));
            resolved.transforms.push_back(std::move(transforms));
        }
        // Generator rows that the model could not hold beside the others.
        add_kept_parts(s, a.id, function, operators, label_chains, resolved);
        out.push_back(std::move(resolved));
    }
    for (const auto& row : rows_of(s, "_pdbx_struct_assembly")) {
        const std::string details = value_of(row, "details");
        if (is_sub_assembly(details)) continue;
        Resolved resolved;
        resolved.info.id = value_of(row, "id");
        const std::string d = st::lower(details);
        if (d.find("author") != std::string::npos)
            resolved.info.author_unit = value_of(row, "oligomeric_details");
        if (d.find("software") != std::string::npos)
            resolved.info.software_unit = value_of(row, "oligomeric_details");
        add_kept_parts(s, resolved.info.id, function, operators, label_chains, resolved);
        out.push_back(std::move(resolved));
    }
    return out;
}

/// Puts \p assemblies, those of the model of \p s and then those kept whole, in the order of the
/// file that \p single, the molecule of \p s, was read from.
///
/// Each kind is in file order already, REMARK 350 and the rows of `_pdbx_struct_assembly` alike.
/// Where both are there, the order between them is that of the MMCIF block when the block is the
/// file, as OEChem's mmCIF reader keeps it with its atom table. The reader of this library keeps
/// the two kinds apart and writes the block without them mixed, so after it the order is not
/// known, and numeric ids are sorted.
void put_in_file_order(std::vector<Resolved>& assemblies, const st::Structure& s,
                       const OEChem::OEMolBase& single) {
    if (s.assemblies.empty() || assemblies.size() == s.assemblies.size()) return;
    if (OEChem::OEHasMMCIFData(single)) {
        const st::ParsedMetadata block(std::string(OEChem::OEGetMMCIFData(single)));
        if (block.HasAtomTable()) {
            const std::vector<std::string> ids = block.AssemblyIds();
            const auto position = [&ids](const Resolved& r) {
                return std::find(ids.begin(), ids.end(), r.info.id) - ids.begin();
            };
            std::stable_sort(assemblies.begin(), assemblies.end(),
                             [&position](const Resolved& a, const Resolved& b) {
                                 return position(a) < position(b);
                             });
            return;
        }
    }
    if (std::all_of(assemblies.begin(), assemblies.end(),
                    [](const Resolved& r) { return integer(r.info.id).has_value(); })) {
        std::stable_sort(assemblies.begin(), assemblies.end(),
                         [](const Resolved& a, const Resolved& b) {
                             return *integer(a.info.id) < *integer(b.info.id);
                         });
    }
}

/// The assemblies of the header of \p mol, in the order of the file; \p function names a
/// refusal.
std::vector<Resolved> resolve(const OEChem::OEMolBase& mol, const std::string& function) {
    OEChem::OEGraphMol single;
    take_snapshot(mol, single);
    const st::Structure s = st::from_oemol(single);
    std::vector<Resolved> out = resolve(s, function);
    put_in_file_order(out, s, single);
    return out;
}

std::string listed(const std::vector<Resolved>& assemblies) {
    std::string out;
    for (const Resolved& r : assemblies) out += (out.empty() ? "" : ", ") + r.info.id;
    return out;
}

} // namespace

std::vector<AssemblyInfo> list_assemblies(const OEChem::OEMolBase& mol) {
    std::vector<AssemblyInfo> out;
    for (Resolved& r : resolve(mol, "io: list_assemblies")) out.push_back(std::move(r.info));
    return out;
}

std::vector<ChainCopy> expand_assembly(const OEChem::OEMolBase& mol, OEChem::OEMolBase& result,
                                       const std::string& id, CopyNames names) {
    const std::string function = "io: expand_assembly";
    if (shares_atoms(mol, result)) {
        throw std::invalid_argument(function +
                                    ": the result cannot be the molecule or share its atoms");
    }
    if (names != CopyNames::NUMBERED && names != CopyNames::SHORT)
        throw std::invalid_argument(function + ": 'names' is no value of CopyNames");
    const std::vector<Resolved> assemblies = resolve(mol, function);
    if (assemblies.empty())
        throw std::invalid_argument(function + ": the molecule has no assemblies");
    const auto assembly = std::find_if(assemblies.begin(), assemblies.end(),
                                       [&id](const Resolved& r) { return r.info.id == id; });
    if (assembly == assemblies.end()) {
        throw std::invalid_argument(function + ": the molecule has no assembly '" + id +
                                    "'; it has " + listed(assemblies));
    }

    // One application for each operation, in the order the parts give them first.
    std::vector<ChainApplication> applications;
    std::map<std::string, std::size_t> index;
    std::set<std::string> assembly_chains;
    for (std::size_t p = 0; p < assembly->info.parts.size(); ++p) {
        const AssemblyPart& part = assembly->info.parts[p];
        assembly_chains.insert(part.chains.begin(), part.chains.end());
        for (std::size_t k = 0; k < part.operations.size(); ++k) {
            const std::string& operation = part.operations[k];
            const std::optional<RigidTransform>& transform = assembly->transforms[p][k];
            if (!transform) {
                std::string message = function;
                message += ": the operation '";
                message += operation;
                message += "' of assembly '";
                message += id;
                message += "' is not defined in the file";
                throw std::invalid_argument(message);
            }
            auto it = index.find(operation);
            if (it == index.end()) {
                it = index.emplace(operation, applications.size()).first;
                applications.push_back({operation, *transform, is_identity(*transform), {}});
            }
            std::vector<std::string>& chains = applications[it->second].chains;
            for (const std::string& chain : part.chains) {
                if (std::find(chains.begin(), chains.end(), chain) == chains.end())
                    chains.push_back(chain);
            }
        }
    }
    bool any = false;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a && !any; ++a) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(a);
        std::string chain = trimmed(residue.GetExtChainID());
        if (chain.empty()) chain = trimmed(std::string(1, residue.GetChainID()));
        any = assembly_chains.count(chain) != 0;
    }
    if (!any || applications.empty()) {
        std::vector<std::string> sorted(assembly_chains.begin(), assembly_chains.end());
        throw std::invalid_argument(function +
                                    ": the molecule has none of the chains of assembly '" + id +
                                    "' (" + st::chain_list(sorted, ", ") + ")");
    }
    return copy_chains(mol, result, applications, names);
}

} // namespace vallis::chem::io
