#include "vallis/chem/MolIO/structure/structure.h"

#include <algorithm>
#include <cmath>
#include <type_traits>

namespace Vallis::MolIO {
namespace structure {

std::string het_key(const ResidueId& id) {
    std::string key = id.chain + " " + std::to_string(id.seq_num);
    if (id.icode != ' ') key += id.icode;
    return key + " " + id.name;
}

bool raw_is_null(std::string_view raw) { return raw == RAW_UNKNOWN || raw == RAW_INAPPLICABLE; }

namespace {

/// A null marker inside k >= 0 pairs of single quotes; \p pairs gets k.
bool quoted_marker(std::string_view s, std::size_t& pairs) {
    if (s.size() % 2 == 0) return false;
    pairs = s.size() / 2;
    for (std::size_t i = 0; i < pairs; ++i) {
        if (s[i] != '\'' || s[s.size() - 1 - i] != '\'') return false;
    }
    return raw_is_null(s.substr(pairs, 1));
}

} // namespace

std::string raw_from_text(std::string_view text) {
    std::size_t pairs = 0;
    return quoted_marker(text, pairs) ? "'" + std::string(text) + "'" : std::string(text);
}

std::string text_from_raw(std::string_view raw) {
    if (raw_is_null(raw)) return {};
    std::size_t pairs = 0;
    return std::string(quoted_marker(raw, pairs) && pairs > 0 ? raw.substr(1, raw.size() - 2)
                                                              : raw);
}

namespace {

// Tolerances match the precision the writers emit (%.3f coordinates, %.2f
// occupancy and B), so a write/read round trip compares equal.
constexpr double COORD_TOLERANCE = 0.0005;
constexpr double OCC_B_TOLERANCE = 0.005;

std::string join(const std::string& path, const char* field) {
    return path.empty() ? std::string(field) : path + "." + field;
}

std::string index_path(const std::string& path, std::size_t i) {
    return path + "[" + std::to_string(i) + "]";
}

bool fail(const std::string& path, std::string* why) {
    if (why) *why = path;
    return false;
}

// All overloads are declared before any definition: the container templates
// call the struct overloads (and each other), and ADL cannot find functions in
// an unnamed namespace.
template <class T>
std::enable_if_t<std::is_arithmetic_v<T> || std::is_enum_v<T>, bool> eq(const std::string& path,
                                                                        T a, T b, std::string* why);
bool eq(const std::string& path, const std::string& a, const std::string& b, std::string* why);
template <class T>
bool eq(const std::string& path, const std::optional<T>& a, const std::optional<T>& b,
        std::string* why);
template <class A, class B>
bool eq(const std::string& path, const std::pair<A, B>& a, const std::pair<A, B>& b,
        std::string* why);
template <class T>
bool eq(const std::string& path, const std::vector<T>& a, const std::vector<T>& b,
        std::string* why);
template <class K, class V>
bool eq(const std::string& path, const std::map<K, V>& a, const std::map<K, V>& b,
        std::string* why);

bool eq(const std::string& path, const Transform& a, const Transform& b, std::string* why);
bool eq(const std::string& path, const ResidueId& a, const ResidueId& b, std::string* why);
bool eq(const std::string& path, const Atom& a, const Atom& b, std::string* why);
bool eq(const std::string& path, const Residue& a, const Residue& b, std::string* why);
bool eq(const std::string& path, const Chain& a, const Chain& b, std::string* why);
bool eq(const std::string& path, const AtomRef& a, const AtomRef& b, std::string* why);
bool eq(const std::string& path, const Bond& a, const Bond& b, std::string* why);
bool eq(const std::string& path, const Model& a, const Model& b, std::string* why);
bool eq(const std::string& path, const ComponentAtom& a, const ComponentAtom& b, std::string* why);
bool eq(const std::string& path, const ComponentBond& a, const ComponentBond& b, std::string* why);
bool eq(const std::string& path, const Component& a, const Component& b, std::string* why);
bool eq(const std::string& path, const DbRef& a, const DbRef& b, std::string* why);
bool eq(const std::string& path, const SeqAdv& a, const SeqAdv& b, std::string* why);
bool eq(const std::string& path, const Entity& a, const Entity& b, std::string* why);
bool eq(const std::string& path, const Helix& a, const Helix& b, std::string* why);
bool eq(const std::string& path, const Strand& a, const Strand& b, std::string* why);
bool eq(const std::string& path, const Sheet& a, const Sheet& b, std::string* why);
bool eq(const std::string& path, const ConnPartner& a, const ConnPartner& b, std::string* why);
bool eq(const std::string& path, const Connection& a, const Connection& b, std::string* why);
bool eq(const std::string& path, const CisPep& a, const CisPep& b, std::string* why);
bool eq(const std::string& path, const ModRes& a, const ModRes& b, std::string* why);
bool eq(const std::string& path, const Site& a, const Site& b, std::string* why);
bool eq(const std::string& path, const AssemblyGen& a, const AssemblyGen& b, std::string* why);
bool eq(const std::string& path, const Assembly& a, const Assembly& b, std::string* why);
bool eq(const std::string& path, const Operator& a, const Operator& b, std::string* why);
bool eq(const std::string& path, const MissingResidue& a, const MissingResidue& b,
        std::string* why);
bool eq(const std::string& path, const MissingAtoms& a, const MissingAtoms& b, std::string* why);
bool eq(const std::string& path, const Crystal::Ncs& a, const Crystal::Ncs& b, std::string* why);
bool eq(const std::string& path, const Crystal& a, const Crystal& b, std::string* why);
bool eq(const std::string& path, const Metadata& a, const Metadata& b, std::string* why);
bool eq(const std::string& path, const RawCategory& a, const RawCategory& b, std::string* why);

// Compares one member in declaration order, returning at the first difference.
#define VALLIS_MOLIO_CMP(member) \
    if (!eq(join(path, #member), a.member, b.member, why)) return false;

template <class T>
std::enable_if_t<std::is_arithmetic_v<T> || std::is_enum_v<T>, bool> eq(const std::string& path,
                                                                        T a, T b,
                                                                        std::string* why) {
    return a == b || fail(path, why);
}

bool eq(const std::string& path, const std::string& a, const std::string& b, std::string* why) {
    return a == b || fail(path, why);
}

bool near(const std::string& path, double a, double b, double tolerance, std::string* why) {
    return std::abs(a - b) <= tolerance || fail(path, why);
}

template <class T>
bool eq(const std::string& path, const std::optional<T>& a, const std::optional<T>& b,
        std::string* why) {
    if (a.has_value() != b.has_value()) return fail(path, why);
    return !a || eq(path, *a, *b, why);
}

template <class A, class B>
bool eq(const std::string& path, const std::pair<A, B>& a, const std::pair<A, B>& b,
        std::string* why) {
    return eq(path + ".first", a.first, b.first, why) &&
           eq(path + ".second", a.second, b.second, why);
}

template <class T>
bool eq(const std::string& path, const std::vector<T>& a, const std::vector<T>& b,
        std::string* why) {
    if (a.size() != b.size()) return fail(path + ".size", why);
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!eq(index_path(path, i), a[i], b[i], why)) return false;
    }
    return true;
}

template <class K, class V>
bool eq(const std::string& path, const std::map<K, V>& a, const std::map<K, V>& b,
        std::string* why) {
    if (a.size() != b.size()) return fail(path + ".size", why);
    auto ia = a.begin();
    auto ib = b.begin();
    for (; ia != a.end(); ++ia, ++ib) {
        if (ia->first != ib->first) return fail(path + "{" + ia->first + "}", why);
        if (!eq(path + "[" + ia->first + "]", ia->second, ib->second, why)) return false;
    }
    return true;
}

bool eq(const std::string& path, const Transform& a, const Transform& b, std::string* why) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (a.m[i][j] != b.m[i][j]) return fail(path + ".m", why);
        }
        if (a.t[i] != b.t[i]) return fail(path + ".t", why);
    }
    return true;
}

bool eq(const std::string& path, const ResidueId& a, const ResidueId& b, std::string* why) {
    VALLIS_MOLIO_CMP(chain)
    VALLIS_MOLIO_CMP(seq_num)
    VALLIS_MOLIO_CMP(icode)
    VALLIS_MOLIO_CMP(name)
    return true;
}

bool eq(const std::string& path, const Atom& a, const Atom& b, std::string* why) {
    VALLIS_MOLIO_CMP(name)
    VALLIS_MOLIO_CMP(element)
    VALLIS_MOLIO_CMP(alt_loc)
    // Reported at "xyz" rather than per axis: the point is the position.
    // Equality is stated positively so NaN and infinite differences fail the check.
    if (!(std::abs(a.xyz.x - b.xyz.x) <= COORD_TOLERANCE &&
          std::abs(a.xyz.y - b.xyz.y) <= COORD_TOLERANCE &&
          std::abs(a.xyz.z - b.xyz.z) <= COORD_TOLERANCE)) {
        return fail(join(path, "xyz"), why);
    }
    if (!near(join(path, "occupancy"), a.occupancy, b.occupancy, OCC_B_TOLERANCE, why)) {
        return false;
    }
    if (!near(join(path, "b_iso"), a.b_iso, b.b_iso, OCC_B_TOLERANCE, why)) return false;
    VALLIS_MOLIO_CMP(charge)
    VALLIS_MOLIO_CMP(serial)
    VALLIS_MOLIO_CMP(label_name)
    return true;
}

bool eq(const std::string& path, const Residue& a, const Residue& b, std::string* why) {
    VALLIS_MOLIO_CMP(name)
    VALLIS_MOLIO_CMP(seq_num)
    VALLIS_MOLIO_CMP(icode)
    VALLIS_MOLIO_CMP(het)
    VALLIS_MOLIO_CMP(label_asym_id)
    VALLIS_MOLIO_CMP(label_seq_id)
    VALLIS_MOLIO_CMP(label_comp_id)
    VALLIS_MOLIO_CMP(entity_id)
    VALLIS_MOLIO_CMP(segment)
    VALLIS_MOLIO_CMP(atoms)
    return true;
}

bool eq(const std::string& path, const Chain& a, const Chain& b, std::string* why) {
    VALLIS_MOLIO_CMP(auth_id)
    VALLIS_MOLIO_CMP(residues)
    return true;
}

bool eq(const std::string& path, const AtomRef& a, const AtomRef& b, std::string* why) {
    VALLIS_MOLIO_CMP(chain)
    VALLIS_MOLIO_CMP(residue)
    VALLIS_MOLIO_CMP(atom)
    return true;
}

bool eq(const std::string& path, const Bond& a, const Bond& b, std::string* why) {
    VALLIS_MOLIO_CMP(a)
    VALLIS_MOLIO_CMP(b)
    VALLIS_MOLIO_CMP(order)
    VALLIS_MOLIO_CMP(aromatic)
    VALLIS_MOLIO_CMP(source)
    return true;
}

bool eq(const std::string& path, const Model& a, const Model& b, std::string* why) {
    VALLIS_MOLIO_CMP(number)
    VALLIS_MOLIO_CMP(chains)
    VALLIS_MOLIO_CMP(bonds)
    return true;
}

bool eq(const std::string& path, const ComponentAtom& a, const ComponentAtom& b, std::string* why) {
    VALLIS_MOLIO_CMP(name)
    VALLIS_MOLIO_CMP(element)
    VALLIS_MOLIO_CMP(charge)
    return true;
}

bool eq(const std::string& path, const ComponentBond& a, const ComponentBond& b, std::string* why) {
    VALLIS_MOLIO_CMP(atom1)
    VALLIS_MOLIO_CMP(atom2)
    VALLIS_MOLIO_CMP(order)
    VALLIS_MOLIO_CMP(aromatic)
    return true;
}

bool eq(const std::string& path, const Component& a, const Component& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(name)
    VALLIS_MOLIO_CMP(type)
    VALLIS_MOLIO_CMP(formula)
    VALLIS_MOLIO_CMP(synonyms)
    VALLIS_MOLIO_CMP(formul_number)
    VALLIS_MOLIO_CMP(has_template)
    VALLIS_MOLIO_CMP(atoms)
    VALLIS_MOLIO_CMP(bonds)
    return true;
}

bool eq(const std::string& path, const DbRef& a, const DbRef& b, std::string* why) {
    VALLIS_MOLIO_CMP(id_code)
    VALLIS_MOLIO_CMP(chain)
    VALLIS_MOLIO_CMP(seq_begin)
    VALLIS_MOLIO_CMP(ins_begin)
    VALLIS_MOLIO_CMP(seq_end)
    VALLIS_MOLIO_CMP(ins_end)
    VALLIS_MOLIO_CMP(db_name)
    VALLIS_MOLIO_CMP(db_accession)
    VALLIS_MOLIO_CMP(db_id_code)
    VALLIS_MOLIO_CMP(db_seq_begin)
    VALLIS_MOLIO_CMP(db_ins_begin)
    VALLIS_MOLIO_CMP(db_seq_end)
    VALLIS_MOLIO_CMP(db_ins_end)
    VALLIS_MOLIO_CMP(long_form)
    return true;
}

bool eq(const std::string& path, const SeqAdv& a, const SeqAdv& b, std::string* why) {
    VALLIS_MOLIO_CMP(id_code)
    VALLIS_MOLIO_CMP(res)
    VALLIS_MOLIO_CMP(db_name)
    VALLIS_MOLIO_CMP(db_accession)
    VALLIS_MOLIO_CMP(db_res)
    VALLIS_MOLIO_CMP(db_seq)
    VALLIS_MOLIO_CMP(conflict)
    return true;
}

bool eq(const std::string& path, const Entity& a, const Entity& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(type)
    VALLIS_MOLIO_CMP(polymer_type)
    VALLIS_MOLIO_CMP(description)
    VALLIS_MOLIO_CMP(sequence)
    VALLIS_MOLIO_CMP(strand_ids)
    VALLIS_MOLIO_CMP(subchains)
    VALLIS_MOLIO_CMP(compnd)
    VALLIS_MOLIO_CMP(source)
    VALLIS_MOLIO_CMP(source_category)
    VALLIS_MOLIO_CMP(source_id)
    return true;
}

bool eq(const std::string& path, const Helix& a, const Helix& b, std::string* why) {
    VALLIS_MOLIO_CMP(serial)
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(begin)
    VALLIS_MOLIO_CMP(end)
    VALLIS_MOLIO_CMP(helix_class)
    VALLIS_MOLIO_CMP(comment)
    VALLIS_MOLIO_CMP(length)
    return true;
}

bool eq(const std::string& path, const Strand& a, const Strand& b, std::string* why) {
    VALLIS_MOLIO_CMP(strand)
    VALLIS_MOLIO_CMP(begin)
    VALLIS_MOLIO_CMP(end)
    VALLIS_MOLIO_CMP(sense)
    VALLIS_MOLIO_CMP(cur_atom)
    VALLIS_MOLIO_CMP(cur)
    VALLIS_MOLIO_CMP(prev_atom)
    VALLIS_MOLIO_CMP(prev)
    return true;
}

bool eq(const std::string& path, const Sheet& a, const Sheet& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(num_strands)
    VALLIS_MOLIO_CMP(strands)
    return true;
}

bool eq(const std::string& path, const ConnPartner& a, const ConnPartner& b, std::string* why) {
    VALLIS_MOLIO_CMP(res)
    VALLIS_MOLIO_CMP(atom)
    VALLIS_MOLIO_CMP(element)
    VALLIS_MOLIO_CMP(alt_loc)
    VALLIS_MOLIO_CMP(symmetry)
    return true;
}

bool eq(const std::string& path, const Connection& a, const Connection& b, std::string* why) {
    VALLIS_MOLIO_CMP(type)
    VALLIS_MOLIO_CMP(serial)
    VALLIS_MOLIO_CMP(p1)
    VALLIS_MOLIO_CMP(p2)
    VALLIS_MOLIO_CMP(distance)
    return true;
}

bool eq(const std::string& path, const CisPep& a, const CisPep& b, std::string* why) {
    VALLIS_MOLIO_CMP(serial)
    VALLIS_MOLIO_CMP(pep1)
    VALLIS_MOLIO_CMP(pep2)
    VALLIS_MOLIO_CMP(model)
    VALLIS_MOLIO_CMP(angle)
    return true;
}

bool eq(const std::string& path, const ModRes& a, const ModRes& b, std::string* why) {
    VALLIS_MOLIO_CMP(id_code)
    VALLIS_MOLIO_CMP(res)
    VALLIS_MOLIO_CMP(std_res)
    VALLIS_MOLIO_CMP(comment)
    return true;
}

bool eq(const std::string& path, const Site& a, const Site& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(evidence)
    VALLIS_MOLIO_CMP(description)
    VALLIS_MOLIO_CMP(residues)
    return true;
}

bool eq(const std::string& path, const AssemblyGen& a, const AssemblyGen& b, std::string* why) {
    VALLIS_MOLIO_CMP(chains)
    VALLIS_MOLIO_CMP(oper_ids)
    return true;
}

bool eq(const std::string& path, const Assembly& a, const Assembly& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(author_unit)
    VALLIS_MOLIO_CMP(software_unit)
    VALLIS_MOLIO_CMP(software)
    VALLIS_MOLIO_CMP(properties)
    VALLIS_MOLIO_CMP(gens)
    return true;
}

bool eq(const std::string& path, const Operator& a, const Operator& b, std::string* why) {
    VALLIS_MOLIO_CMP(id)
    VALLIS_MOLIO_CMP(op)
    VALLIS_MOLIO_CMP(type)
    VALLIS_MOLIO_CMP(pdb_serial)
    return true;
}

bool eq(const std::string& path, const MissingResidue& a, const MissingResidue& b,
        std::string* why) {
    VALLIS_MOLIO_CMP(model)
    VALLIS_MOLIO_CMP(res)
    return true;
}

bool eq(const std::string& path, const MissingAtoms& a, const MissingAtoms& b, std::string* why) {
    VALLIS_MOLIO_CMP(model)
    VALLIS_MOLIO_CMP(res)
    VALLIS_MOLIO_CMP(atoms)
    return true;
}

bool eq(const std::string& path, const Crystal::Ncs& a, const Crystal::Ncs& b, std::string* why) {
    VALLIS_MOLIO_CMP(serial)
    VALLIS_MOLIO_CMP(op)
    VALLIS_MOLIO_CMP(given)
    return true;
}

bool eq(const std::string& path, const Crystal& a, const Crystal& b, std::string* why) {
    VALLIS_MOLIO_CMP(has_cell)
    VALLIS_MOLIO_CMP(a)
    VALLIS_MOLIO_CMP(b)
    VALLIS_MOLIO_CMP(c)
    VALLIS_MOLIO_CMP(alpha)
    VALLIS_MOLIO_CMP(beta)
    VALLIS_MOLIO_CMP(gamma)
    VALLIS_MOLIO_CMP(space_group)
    VALLIS_MOLIO_CMP(z)
    VALLIS_MOLIO_CMP(has_origx)
    VALLIS_MOLIO_CMP(origx)
    VALLIS_MOLIO_CMP(has_scale)
    VALLIS_MOLIO_CMP(scale)
    VALLIS_MOLIO_CMP(ncs)
    return true;
}

bool eq(const std::string& path, const Metadata& a, const Metadata& b, std::string* why) {
    VALLIS_MOLIO_CMP(id_code)
    VALLIS_MOLIO_CMP(entry_id)
    VALLIS_MOLIO_CMP(deposition_date)
    VALLIS_MOLIO_CMP(classification)
    VALLIS_MOLIO_CMP(title)
    VALLIS_MOLIO_CMP(keywords)
    VALLIS_MOLIO_CMP(methods)
    VALLIS_MOLIO_CMP(authors)
    VALLIS_MOLIO_CMP(resolution)
    VALLIS_MOLIO_CMP(resolution_not_applicable)
    VALLIS_MOLIO_CMP(model_numbers_explicit)
    VALLIS_MOLIO_CMP(pdb_text_upper)
    VALLIS_MOLIO_CMP(headerless)
    VALLIS_MOLIO_CMP(pdb_title_without_molecule)
    VALLIS_MOLIO_CMP(het_absent)
    VALLIS_MOLIO_CMP(header_verbatim)
    VALLIS_MOLIO_CMP(water_formul_absent)
    VALLIS_MOLIO_CMP(labels_derived)
    VALLIS_MOLIO_CMP(molecule_title)
    // seqres_names is not compared: only from_oemol sets it and no file
    // carries it, so a Structure would differ from its own round trip
    // (spec 10.5).
    return true;
}

bool eq(const std::string& path, const RawCategory& a, const RawCategory& b, std::string* why) {
    VALLIS_MOLIO_CMP(name)
    VALLIS_MOLIO_CMP(items)
    VALLIS_MOLIO_CMP(rows)
    return true;
}

} // namespace

bool structures_equal(const Structure& a, const Structure& b, std::string* why) {
    const std::string path;
    VALLIS_MOLIO_CMP(block_name)
    VALLIS_MOLIO_CMP(meta)
    VALLIS_MOLIO_CMP(crystal)
    VALLIS_MOLIO_CMP(models)
    VALLIS_MOLIO_CMP(components)
    VALLIS_MOLIO_CMP(entities)
    VALLIS_MOLIO_CMP(dbrefs)
    VALLIS_MOLIO_CMP(seqadvs)
    VALLIS_MOLIO_CMP(modres)
    VALLIS_MOLIO_CMP(het_text)
    VALLIS_MOLIO_CMP(het_atom_counts)
    VALLIS_MOLIO_CMP(helices)
    VALLIS_MOLIO_CMP(sheets)
    VALLIS_MOLIO_CMP(connections)
    VALLIS_MOLIO_CMP(cispeps)
    VALLIS_MOLIO_CMP(sites)
    VALLIS_MOLIO_CMP(assemblies)
    VALLIS_MOLIO_CMP(operators)
    VALLIS_MOLIO_CMP(missing_residues)
    VALLIS_MOLIO_CMP(missing_atoms)
    VALLIS_MOLIO_CMP(extra_categories)
    VALLIS_MOLIO_CMP(extra_items)
    VALLIS_MOLIO_CMP(extra_rows)
    VALLIS_MOLIO_CMP(extra_pdb_records)
    // A missing entry means the same as -1 (position unknown).
    const auto positions = [](const Structure& s) {
        std::vector<int> p = s.extra_pdb_positions;
        p.resize(std::max(p.size(), s.extra_pdb_records.size()), -1);
        return p;
    };
    if (positions(a) != positions(b)) return fail("extra_pdb_positions", why);
    return true;
}

#undef VALLIS_MOLIO_CMP

} // namespace structure
} // namespace Vallis::MolIO
