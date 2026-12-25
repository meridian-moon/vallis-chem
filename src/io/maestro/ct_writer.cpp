#include "ct_writer.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <exception>
#include <fstream>
#include <ios>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "streams.h"
#include "vallis/chem/io/exceptions.h"

// maeparser builds with hidden visibility, but its headers define inline members and
// templates, and include Boost's; code instantiated from them in this file would
// otherwise be exported from libvallis_chem with default visibility.
#if defined(__GNUC__)
#pragma GCC visibility push(hidden)
#endif
#include <MaeBlock.hpp>
#include <MaeConstants.hpp>
#include <Writer.hpp>
#if defined(__GNUC__)
#pragma GCC visibility pop
#endif

namespace mae = schrodinger::mae;

namespace vallis::chem::io::maestro::detail {

namespace {

/// Replace whitespace in a Maestro property key with underscores.
///
/// Maestro/m2io property keys are whitespace-delimited tokens of the form
/// ``<type>_<owner>_<name>``. A key containing whitespace (e.g. a POSIT SD tag
/// such as ``POSIT receptor filename``) is rejected both by the legacy MMCT
/// m2io reader (structconvert, Maestro import) and by maeparser. Whitespace is
/// never valid inside a key, so substituting underscores is a safe repair that
/// never alters an already-valid key.
std::string sanitize_maestro_key(const std::string& key) {
    std::string out = key;
    for (char& c : out) {
        if (std::isspace(static_cast<unsigned char>(c))) c = '_';
    }
    return out;
}

/// Build a maeparser Block from a Mol.
std::shared_ptr<mae::Block> BuildBlock(const Mol& mol) {
    auto block = std::make_shared<mae::Block>(mae::CT_BLOCK);

    // Set title
    block->setStringProperty(mae::CT_TITLE, mol.title);

    // Set CT-level properties (type-aware based on t_o_d prefix)
    for (const auto& [raw_key, val] : mol.ct_properties) {
        const std::string key = sanitize_maestro_key(raw_key);
        if (key.size() >= 4 && key[1] == '_') {
            char type_char = key[0];
            switch (type_char) {
                case 'i': {
                    try {
                        block->setIntProperty(key, std::stoi(val));
                    } catch (...) {
                        block->setStringProperty(key, val);
                    }
                    break;
                }
                case 'r': {
                    try {
                        block->setRealProperty(key, std::stod(val));
                    } catch (...) {
                        block->setStringProperty(key, val);
                    }
                    break;
                }
                case 'b': {
                    try {
                        block->setBoolProperty(key, std::stoi(val) != 0);
                    } catch (...) {
                        block->setStringProperty(key, val);
                    }
                    break;
                }
                default:
                    block->setStringProperty(key, val);
                    break;
            }
        } else {
            block->setStringProperty(key, val);
        }
    }

    auto ibm = std::make_shared<mae::IndexedBlockMap>();

    // Build atom indexed block
    if (!mol.atoms.empty()) {
        std::size_t n = mol.atoms.size();
        auto atom_block = std::make_shared<mae::IndexedBlock>(mae::ATOM_BLOCK);

        std::vector<int> atomic_nums(n);
        std::vector<double> x_coords(n), y_coords(n), z_coords(n);
        std::vector<int> formal_charges(n);
        std::vector<std::string> atom_names(n);
        std::vector<std::string> residue_names(n);
        std::vector<int> residue_numbers(n);
        std::vector<std::string> chain_names(n);
        std::vector<std::string> insertion_codes(n);
        std::vector<double> bfactors(n);
        std::vector<double> occupancies(n);
        std::vector<int> secondary_structures(n);
        std::vector<int> isotopes(n);
        std::vector<double> partial_charges(n);

        bool has_residue_info = false;
        bool has_isotope = false;
        bool has_partial_charge = false;
        bool has_secondary_structure = false;

        for (std::size_t i = 0; i < n; ++i) {
            const auto& a = mol.atoms[i];
            atomic_nums[i] = a.atomic_number;
            x_coords[i] = a.x;
            y_coords[i] = a.y;
            z_coords[i] = a.z;
            formal_charges[i] = a.formal_charge;
            atom_names[i] = a.atom_name;
            residue_names[i] = a.residue_name;
            residue_numbers[i] = a.residue_number;
            chain_names[i] = a.chain_id;
            insertion_codes[i] = a.insert_code;
            bfactors[i] = a.bfactor;
            occupancies[i] = a.occupancy;
            secondary_structures[i] = a.secondary_structure;
            isotopes[i] = a.isotope;
            partial_charges[i] = a.partial_charge;

            if (!a.residue_name.empty()) has_residue_info = true;
            if (a.isotope != 0) has_isotope = true;
            if (a.partial_charge != 0.0) has_partial_charge = true;
            if (a.secondary_structure >= 0) has_secondary_structure = true;
        }

        // Required properties
        atom_block->setIntProperty(mae::ATOM_ATOMIC_NUM,
                                   std::make_shared<mae::IndexedIntProperty>(atomic_nums));
        atom_block->setRealProperty(mae::ATOM_X_COORD,
                                    std::make_shared<mae::IndexedRealProperty>(x_coords));
        atom_block->setRealProperty(mae::ATOM_Y_COORD,
                                    std::make_shared<mae::IndexedRealProperty>(y_coords));
        atom_block->setRealProperty(mae::ATOM_Z_COORD,
                                    std::make_shared<mae::IndexedRealProperty>(z_coords));
        atom_block->setIntProperty(mae::ATOM_FORMAL_CHARGE,
                                   std::make_shared<mae::IndexedIntProperty>(formal_charges));
        atom_block->setStringProperty("s_m_pdb_atom_name",
                                      std::make_shared<mae::IndexedStringProperty>(atom_names));

        // Optional residue properties
        if (has_residue_info) {
            atom_block->setStringProperty(
                "s_m_pdb_residue_name",
                std::make_shared<mae::IndexedStringProperty>(residue_names));
            atom_block->setIntProperty("i_m_residue_number",
                                       std::make_shared<mae::IndexedIntProperty>(residue_numbers));
            atom_block->setStringProperty(
                "s_m_chain_name", std::make_shared<mae::IndexedStringProperty>(chain_names));
            atom_block->setStringProperty(
                "s_m_pdb_insertion_code",
                std::make_shared<mae::IndexedStringProperty>(insertion_codes));
            atom_block->setRealProperty("r_m_pdb_tfactor",
                                        std::make_shared<mae::IndexedRealProperty>(bfactors));
            atom_block->setRealProperty("r_m_pdb_occupancy",
                                        std::make_shared<mae::IndexedRealProperty>(occupancies));
        }

        if (has_secondary_structure) {
            atom_block->setIntProperty(
                "i_m_secondary_structure",
                std::make_shared<mae::IndexedIntProperty>(secondary_structures));
        }

        if (has_isotope) {
            atom_block->setIntProperty("i_m_isotope",
                                       std::make_shared<mae::IndexedIntProperty>(isotopes));
        }

        if (has_partial_charge) {
            atom_block->setRealProperty(
                "r_m_charge1", std::make_shared<mae::IndexedRealProperty>(partial_charges));
        }

        // Non-structural atom properties
        // Collect all unique property keys across atoms
        std::map<std::string, bool> prop_keys;
        for (const auto& a : mol.atoms) {
            for (const auto& [k, v] : a.properties) {
                prop_keys[k] = true;
            }
        }

        for (const auto& [key, _] : prop_keys) {
            // Look up per-atom values under the original key, but emit a
            // whitespace-free key (see sanitize_maestro_key).
            const std::string ekey = sanitize_maestro_key(key);
            char type_char = (key.size() >= 4 && key[1] == '_') ? key[0] : 's';
            switch (type_char) {
                case 'i':
                case 'b': {
                    std::vector<int> vals(n, 0);
                    for (std::size_t i = 0; i < n; ++i) {
                        auto it = mol.atoms[i].properties.find(key);
                        if (it != mol.atoms[i].properties.end()) {
                            try {
                                vals[i] = std::stoi(it->second);
                            } catch (const std::logic_error&) {
                                // An unparsable value keeps the column default.
                                vals[i] = 0;
                            }
                        }
                    }
                    atom_block->setIntProperty(ekey,
                                               std::make_shared<mae::IndexedIntProperty>(vals));
                    break;
                }
                case 'r': {
                    std::vector<double> vals(n, 0.0);
                    for (std::size_t i = 0; i < n; ++i) {
                        auto it = mol.atoms[i].properties.find(key);
                        if (it != mol.atoms[i].properties.end()) {
                            try {
                                vals[i] = std::stod(it->second);
                            } catch (const std::logic_error&) {
                                // An unparsable value keeps the column default.
                                vals[i] = 0.0;
                            }
                        }
                    }
                    atom_block->setRealProperty(ekey,
                                                std::make_shared<mae::IndexedRealProperty>(vals));
                    break;
                }
                default: {
                    std::vector<std::string> vals(n);
                    for (std::size_t i = 0; i < n; ++i) {
                        auto it = mol.atoms[i].properties.find(key);
                        if (it != mol.atoms[i].properties.end()) vals[i] = it->second;
                    }
                    atom_block->setStringProperty(
                        ekey, std::make_shared<mae::IndexedStringProperty>(vals));
                    break;
                }
            }
        }

        ibm->addIndexedBlock(mae::ATOM_BLOCK, atom_block);
    }

    // Build bond indexed block
    if (!mol.bonds.empty()) {
        std::size_t nb = mol.bonds.size();
        auto bond_block = std::make_shared<mae::IndexedBlock>(mae::BOND_BLOCK);

        std::vector<int> from_indices(nb), to_indices(nb), orders(nb);
        for (std::size_t i = 0; i < nb; ++i) {
            // Maestro uses 1-based indices. The legacy MMCT m2io reader
            // (structconvert, Maestro import) requires i_m_from < i_m_to, so
            // emit the lower atom index as the "from" endpoint regardless of
            // the source bond's begin/end ordering.
            int a1 = mol.bonds[i].atom1_index + 1;
            int a2 = mol.bonds[i].atom2_index + 1;
            from_indices[i] = std::min(a1, a2);
            to_indices[i] = std::max(a1, a2);
            orders[i] = mol.bonds[i].order;
        }

        bond_block->setIntProperty(mae::BOND_ATOM_1,
                                   std::make_shared<mae::IndexedIntProperty>(from_indices));
        bond_block->setIntProperty(mae::BOND_ATOM_2,
                                   std::make_shared<mae::IndexedIntProperty>(to_indices));
        bond_block->setIntProperty(mae::BOND_ORDER,
                                   std::make_shared<mae::IndexedIntProperty>(orders));

        ibm->addIndexedBlock(mae::BOND_BLOCK, bond_block);
    }

    block->setIndexedBlockMap(ibm);
    return block;
}

// maeparser's Writer dereferences the stream it is given without a null check, and a
// failed stream silently discards whatever is written to it.
void require_usable_stream(const std::ios* stream, const std::string& message) {
    if (stream == nullptr || stream->fail()) {
        throw io::FileError(message);
    }
}

} // anonymous namespace

// Impl holds maeparser types, which are hidden above; GCC warns (-Wattributes) when a
// class is more visible than the types of its fields.
#if defined(__GNUC__)
#define VALLIS_MAESTRO_IMPL_HIDDEN __attribute__((visibility("hidden")))
#else
#define VALLIS_MAESTRO_IMPL_HIDDEN
#endif

struct VALLIS_MAESTRO_IMPL_HIDDEN CtWriter::Impl {
    // Kept in both modes: maeparser's Writer does not expose its stream, and Write and
    // Close must inspect it to report failed writes and flushes.
    std::shared_ptr<std::ostream> stream;
    std::unique_ptr<mae::Writer> writer; // CREATE mode only; APPEND writes blocks directly
    bool closed = false;

    Impl(const std::string& filename, WriteMode mode) {
        const bool append = mode == WRITE_APPEND;
        if (append && is_gzip_filename(filename)) {
            throw io::Error("APPEND mode is not supported for compressed files");
        }
        const std::string message =
            (append ? "Failed to open file for append: " : "Failed to open file for writing: ") +
            filename;
        // Opening the file here, not through maeparser's filename constructor, keeps the
        // stream for Write and Close and lets both constructors share one check.
        std::shared_ptr<std::ostream> s;
        try {
            if (append) {
                s = std::make_shared<std::ofstream>(filename, std::ios::out | std::ios::app);
            } else if (is_gzip_filename(filename)) {
                s = make_gzip_ostream(filename);
            } else {
                s = std::make_shared<std::ofstream>(filename, std::ios::out | std::ios::binary);
            }
        } catch (const std::exception& e) {
            throw io::FileError(message + ": " + e.what());
        }
        require_usable_stream(s.get(), message);
        Open(std::move(s), mode);
    }

    Impl(std::shared_ptr<std::ostream> s, WriteMode mode) {
        require_usable_stream(s.get(),
                              "Cannot write Maestro output: the stream is null or has failed");
        Open(std::move(s), mode);
    }

    void Open(std::shared_ptr<std::ostream> s, WriteMode mode) {
        stream = std::move(s);
        if (mode == WRITE_CREATE) {
            try {
                writer = std::make_unique<mae::Writer>(stream);
            } catch (const std::exception& e) {
                throw io::FileError(std::string("Failed to create writer from stream: ") +
                                    e.what());
            }
        }
    }

    bool Write(
        const Mol& mol) { // NOLINT(readability-make-member-function-const) -- mutates writer state
        if (closed) {
            throw io::Error("Cannot write to a closed Maestro writer");
        }

        auto block = BuildBlock(mol);

        if (writer) {
            writer->write(block);
        } else {
            block->write(*stream);
        }

        return !stream->fail();
    }

    bool Close() {
        if (closed) return true;
        writer.reset();
        stream->flush();
        // flush stops at the gzip and oeofstream adapters' backends, which buffer again;
        // Finish writes their data through, so a full disk is seen here and not lost.
        if (auto* finishable = dynamic_cast<FinishableOutput*>(stream.get())) {
            (void)finishable->Finish();
        }
        // A stream that failed during an earlier Write stays failed, so Close reports it too.
        const bool ok = !stream->fail();
        stream.reset();
        closed = true;
        return ok;
    }
};

CtWriter::CtWriter(const std::string& filename, WriteMode mode)
    : impl_(std::make_unique<Impl>(filename, mode)) {}

CtWriter::CtWriter(std::shared_ptr<std::ostream> stream, WriteMode mode)
    : impl_(std::make_unique<Impl>(std::move(stream), mode)) {}

CtWriter::~CtWriter() = default;
CtWriter::CtWriter(CtWriter&&) noexcept = default;
CtWriter& CtWriter::operator=(CtWriter&&) noexcept = default;

bool CtWriter::Write(const Mol& mol) { return impl_->Write(mol); }
bool CtWriter::Close() { return impl_->Close(); }

} // namespace vallis::chem::io::maestro::detail
