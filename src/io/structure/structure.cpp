#include "vallis/chem/io/structure/structure.h"

#include <algorithm>
#include <cmath>
#include <type_traits>

namespace vallis::chem::io::structure {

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
#define VALLIS_IO_CMP(member) \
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
    VALLIS_IO_CMP(chain)
    VALLIS_IO_CMP(seq_num)
    VALLIS_IO_CMP(icode)
    VALLIS_IO_CMP(name)
    return true;
}

bool eq(const std::string& path, const Atom& a, const Atom& b, std::string* why) {
    VALLIS_IO_CMP(name)
    VALLIS_IO_CMP(element)
    VALLIS_IO_CMP(alt_loc)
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
    VALLIS_IO_CMP(charge)
    VALLIS_IO_CMP(serial)
    VALLIS_IO_CMP(label_name)
    return true;
}

bool eq(const std::string& path, const Residue& a, const Residue& b, std::string* why) {
    VALLIS_IO_CMP(name)
    VALLIS_IO_CMP(seq_num)
    VALLIS_IO_CMP(icode)
    VALLIS_IO_CMP(het)
    VALLIS_IO_CMP(label_asym_id)
    VALLIS_IO_CMP(label_seq_id)
    VALLIS_IO_CMP(label_comp_id)
    VALLIS_IO_CMP(entity_id)
    VALLIS_IO_CMP(segment)
    VALLIS_IO_CMP(atoms)
    return true;
}

bool eq(const std::string& path, const Chain& a, const Chain& b, std::string* why) {
    VALLIS_IO_CMP(auth_id)
    VALLIS_IO_CMP(residues)
    return true;
}

bool eq(const std::string& path, const AtomRef& a, const AtomRef& b, std::string* why) {
    VALLIS_IO_CMP(chain)
    VALLIS_IO_CMP(residue)
    VALLIS_IO_CMP(atom)
    return true;
}

bool eq(const std::string& path, const Bond& a, const Bond& b, std::string* why) {
    VALLIS_IO_CMP(a)
    VALLIS_IO_CMP(b)
    VALLIS_IO_CMP(order)
    VALLIS_IO_CMP(aromatic)
    VALLIS_IO_CMP(source)
    return true;
}

bool eq(const std::string& path, const Model& a, const Model& b, std::string* why) {
    VALLIS_IO_CMP(number)
    VALLIS_IO_CMP(chains)
    VALLIS_IO_CMP(bonds)
    return true;
}

bool eq(const std::string& path, const ComponentAtom& a, const ComponentAtom& b, std::string* why) {
    VALLIS_IO_CMP(name)
    VALLIS_IO_CMP(element)
    VALLIS_IO_CMP(charge)
    return true;
}

bool eq(const std::string& path, const ComponentBond& a, const ComponentBond& b, std::string* why) {
    VALLIS_IO_CMP(atom1)
    VALLIS_IO_CMP(atom2)
    VALLIS_IO_CMP(order)
    VALLIS_IO_CMP(aromatic)
    return true;
}

bool eq(const std::string& path, const Component& a, const Component& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(name)
    VALLIS_IO_CMP(type)
    VALLIS_IO_CMP(formula)
    VALLIS_IO_CMP(synonyms)
    VALLIS_IO_CMP(formul_number)
    VALLIS_IO_CMP(has_template)
    VALLIS_IO_CMP(atoms)
    VALLIS_IO_CMP(bonds)
    return true;
}

bool eq(const std::string& path, const DbRef& a, const DbRef& b, std::string* why) {
    VALLIS_IO_CMP(id_code)
    VALLIS_IO_CMP(chain)
    VALLIS_IO_CMP(seq_begin)
    VALLIS_IO_CMP(ins_begin)
    VALLIS_IO_CMP(seq_end)
    VALLIS_IO_CMP(ins_end)
    VALLIS_IO_CMP(db_name)
    VALLIS_IO_CMP(db_accession)
    VALLIS_IO_CMP(db_id_code)
    VALLIS_IO_CMP(db_seq_begin)
    VALLIS_IO_CMP(db_ins_begin)
    VALLIS_IO_CMP(db_seq_end)
    VALLIS_IO_CMP(db_ins_end)
    VALLIS_IO_CMP(long_form)
    return true;
}

bool eq(const std::string& path, const SeqAdv& a, const SeqAdv& b, std::string* why) {
    VALLIS_IO_CMP(id_code)
    VALLIS_IO_CMP(res)
    VALLIS_IO_CMP(db_name)
    VALLIS_IO_CMP(db_accession)
    VALLIS_IO_CMP(db_res)
    VALLIS_IO_CMP(db_seq)
    VALLIS_IO_CMP(conflict)
    return true;
}

bool eq(const std::string& path, const Entity& a, const Entity& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(type)
    VALLIS_IO_CMP(polymer_type)
    VALLIS_IO_CMP(description)
    VALLIS_IO_CMP(sequence)
    VALLIS_IO_CMP(strand_ids)
    VALLIS_IO_CMP(subchains)
    VALLIS_IO_CMP(compnd)
    VALLIS_IO_CMP(source)
    VALLIS_IO_CMP(source_category)
    VALLIS_IO_CMP(source_id)
    return true;
}

bool eq(const std::string& path, const Helix& a, const Helix& b, std::string* why) {
    VALLIS_IO_CMP(serial)
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(begin)
    VALLIS_IO_CMP(end)
    VALLIS_IO_CMP(helix_class)
    VALLIS_IO_CMP(comment)
    VALLIS_IO_CMP(length)
    return true;
}

bool eq(const std::string& path, const Strand& a, const Strand& b, std::string* why) {
    VALLIS_IO_CMP(strand)
    VALLIS_IO_CMP(begin)
    VALLIS_IO_CMP(end)
    VALLIS_IO_CMP(sense)
    VALLIS_IO_CMP(cur_atom)
    VALLIS_IO_CMP(cur)
    VALLIS_IO_CMP(prev_atom)
    VALLIS_IO_CMP(prev)
    return true;
}

bool eq(const std::string& path, const Sheet& a, const Sheet& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(num_strands)
    VALLIS_IO_CMP(strands)
    return true;
}

bool eq(const std::string& path, const ConnPartner& a, const ConnPartner& b, std::string* why) {
    VALLIS_IO_CMP(res)
    VALLIS_IO_CMP(atom)
    VALLIS_IO_CMP(element)
    VALLIS_IO_CMP(alt_loc)
    VALLIS_IO_CMP(symmetry)
    return true;
}

bool eq(const std::string& path, const Connection& a, const Connection& b, std::string* why) {
    VALLIS_IO_CMP(type)
    VALLIS_IO_CMP(serial)
    VALLIS_IO_CMP(p1)
    VALLIS_IO_CMP(p2)
    VALLIS_IO_CMP(distance)
    return true;
}

bool eq(const std::string& path, const CisPep& a, const CisPep& b, std::string* why) {
    VALLIS_IO_CMP(serial)
    VALLIS_IO_CMP(pep1)
    VALLIS_IO_CMP(pep2)
    VALLIS_IO_CMP(model)
    VALLIS_IO_CMP(angle)
    return true;
}

bool eq(const std::string& path, const ModRes& a, const ModRes& b, std::string* why) {
    VALLIS_IO_CMP(id_code)
    VALLIS_IO_CMP(res)
    VALLIS_IO_CMP(std_res)
    VALLIS_IO_CMP(comment)
    return true;
}

bool eq(const std::string& path, const Site& a, const Site& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(evidence)
    VALLIS_IO_CMP(description)
    VALLIS_IO_CMP(residues)
    return true;
}

bool eq(const std::string& path, const AssemblyGen& a, const AssemblyGen& b, std::string* why) {
    VALLIS_IO_CMP(chains)
    VALLIS_IO_CMP(oper_ids)
    return true;
}

bool eq(const std::string& path, const Assembly& a, const Assembly& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(author_unit)
    VALLIS_IO_CMP(software_unit)
    VALLIS_IO_CMP(software)
    VALLIS_IO_CMP(properties)
    VALLIS_IO_CMP(gens)
    return true;
}

bool eq(const std::string& path, const Operator& a, const Operator& b, std::string* why) {
    VALLIS_IO_CMP(id)
    VALLIS_IO_CMP(op)
    VALLIS_IO_CMP(type)
    VALLIS_IO_CMP(pdb_serial)
    return true;
}

bool eq(const std::string& path, const MissingResidue& a, const MissingResidue& b,
        std::string* why) {
    VALLIS_IO_CMP(model)
    VALLIS_IO_CMP(res)
    return true;
}

bool eq(const std::string& path, const MissingAtoms& a, const MissingAtoms& b, std::string* why) {
    VALLIS_IO_CMP(model)
    VALLIS_IO_CMP(res)
    VALLIS_IO_CMP(atoms)
    return true;
}

bool eq(const std::string& path, const Crystal::Ncs& a, const Crystal::Ncs& b, std::string* why) {
    VALLIS_IO_CMP(serial)
    VALLIS_IO_CMP(op)
    VALLIS_IO_CMP(given)
    return true;
}

bool eq(const std::string& path, const Crystal& a, const Crystal& b, std::string* why) {
    VALLIS_IO_CMP(has_cell)
    VALLIS_IO_CMP(a)
    VALLIS_IO_CMP(b)
    VALLIS_IO_CMP(c)
    VALLIS_IO_CMP(alpha)
    VALLIS_IO_CMP(beta)
    VALLIS_IO_CMP(gamma)
    VALLIS_IO_CMP(space_group)
    VALLIS_IO_CMP(z)
    VALLIS_IO_CMP(has_origx)
    VALLIS_IO_CMP(origx)
    VALLIS_IO_CMP(has_scale)
    VALLIS_IO_CMP(scale)
    VALLIS_IO_CMP(ncs)
    return true;
}

bool eq(const std::string& path, const Metadata& a, const Metadata& b, std::string* why) {
    VALLIS_IO_CMP(id_code)
    VALLIS_IO_CMP(entry_id)
    VALLIS_IO_CMP(deposition_date)
    VALLIS_IO_CMP(classification)
    VALLIS_IO_CMP(title)
    VALLIS_IO_CMP(keywords)
    VALLIS_IO_CMP(methods)
    VALLIS_IO_CMP(authors)
    VALLIS_IO_CMP(resolution)
    VALLIS_IO_CMP(resolution_not_applicable)
    VALLIS_IO_CMP(model_numbers_explicit)
    VALLIS_IO_CMP(pdb_text_upper)
    VALLIS_IO_CMP(headerless)
    VALLIS_IO_CMP(pdb_title_without_molecule)
    VALLIS_IO_CMP(het_absent)
    VALLIS_IO_CMP(header_verbatim)
    VALLIS_IO_CMP(water_formul_absent)
    VALLIS_IO_CMP(labels_derived)
    VALLIS_IO_CMP(molecule_title)
    // seqres_names is not compared: only from_oemol sets it and no file
    // carries it, so a Structure would differ from its own round trip
    // (spec 10.5).
    return true;
}

bool eq(const std::string& path, const RawCategory& a, const RawCategory& b, std::string* why) {
    VALLIS_IO_CMP(name)
    VALLIS_IO_CMP(items)
    VALLIS_IO_CMP(rows)
    return true;
}

} // namespace

bool structures_equal(const Structure& a, const Structure& b, std::string* why) {
    const std::string path;
    VALLIS_IO_CMP(block_name)
    VALLIS_IO_CMP(meta)
    VALLIS_IO_CMP(crystal)
    VALLIS_IO_CMP(models)
    VALLIS_IO_CMP(components)
    VALLIS_IO_CMP(entities)
    VALLIS_IO_CMP(dbrefs)
    VALLIS_IO_CMP(seqadvs)
    VALLIS_IO_CMP(modres)
    VALLIS_IO_CMP(het_text)
    VALLIS_IO_CMP(het_atom_counts)
    VALLIS_IO_CMP(helices)
    VALLIS_IO_CMP(sheets)
    VALLIS_IO_CMP(connections)
    VALLIS_IO_CMP(cispeps)
    VALLIS_IO_CMP(sites)
    VALLIS_IO_CMP(assemblies)
    VALLIS_IO_CMP(operators)
    VALLIS_IO_CMP(missing_residues)
    VALLIS_IO_CMP(missing_atoms)
    VALLIS_IO_CMP(extra_categories)
    VALLIS_IO_CMP(extra_items)
    VALLIS_IO_CMP(extra_rows)
    VALLIS_IO_CMP(extra_pdb_records)
    // A missing entry means the same as -1 (position unknown).
    const auto positions = [](const Structure& s) {
        std::vector<int> p = s.extra_pdb_positions;
        p.resize(std::max(p.size(), s.extra_pdb_records.size()), -1);
        return p;
    };
    if (positions(a) != positions(b)) return fail("extra_pdb_positions", why);
    return true;
}

#undef VALLIS_IO_CMP

} // namespace vallis::chem::io::structure
