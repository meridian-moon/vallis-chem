#include "ct_reader.h"

#include <cstddef>
#include <exception>
#include <fstream>
#include <ios>
#include <istream>
#include <memory>
#include <string>
#include <unordered_set>
#include <utility>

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
#include <Reader.hpp>
#if defined(__GNUC__)
#pragma GCC visibility pop
#endif

namespace vallis::chem::io::maestro::detail {

namespace {

// Structural property keys that get mapped to Atom fields (not stored in properties map).
// Function-local statics: a namespace-scope set could throw during static initialization.
const std::unordered_set<std::string>& structural_atom_props() {
    static const std::unordered_set<std::string> props = {"i_m_atomic_number",
                                                          "r_m_x_coord",
                                                          "r_m_y_coord",
                                                          "r_m_z_coord",
                                                          "i_m_formal_charge",
                                                          "s_m_pdb_atom_name",
                                                          "s_m_pdb_residue_name",
                                                          "i_m_residue_number",
                                                          "s_m_chain_name",
                                                          "s_m_pdb_insertion_code",
                                                          "r_m_pdb_tfactor",
                                                          "r_m_pdb_occupancy",
                                                          "i_m_secondary_structure",
                                                          "i_psp_ligand_atom",
                                                          "i_m_isotope",
                                                          "r_m_charge1",
                                                          "r_m_partial_charge"};
    return props;
}

// CT-level structural properties to skip in data tags
const std::unordered_set<std::string>& structural_ct_props() {
    static const std::unordered_set<std::string> props = {"s_m_title", "s_m_entry_name",
                                                          "s_m_entry_id"};
    return props;
}

// maeparser dereferences the stream it is given without a null check, and reads a
// failed stream as an empty file, so an unusable stream is rejected before it gets there.
void require_usable_stream(const std::ios* stream, const std::string& message) {
    if (stream == nullptr || stream->fail()) {
        throw io::FileError(message);
    }
}

} // namespace

// Impl holds maeparser types, which are hidden above; GCC warns (-Wattributes) when a
// class is more visible than the types of its fields.
#if defined(__GNUC__)
#define VALLIS_MAESTRO_IMPL_HIDDEN __attribute__((visibility("hidden")))
#else
#define VALLIS_MAESTRO_IMPL_HIDDEN
#endif

struct VALLIS_MAESTRO_IMPL_HIDDEN CtReader::Impl {
    std::unique_ptr<schrodinger::mae::Reader> reader;
    // The gzip stream this reader opened, if any. maeparser sees its failures only as
    // end of file, so Read checks it whenever maeparser stops.
    std::shared_ptr<GzipInputStream> gzip;

    explicit Impl(const std::string& filename) {
        // Opening the file here, not through maeparser's filename constructor, lets the
        // path and stream constructors share one usability check.
        std::shared_ptr<std::istream> stream;
        try {
            if (is_gzip_filename(filename)) {
                gzip = make_gzip_istream(filename);
                stream = gzip;
            } else {
                stream = std::make_shared<std::ifstream>(filename, std::ios::in | std::ios::binary);
            }
        } catch (const std::exception& e) {
            throw io::FileError("Failed to open Maestro file '" + filename + "': " + e.what());
        }
        require_usable_stream(stream.get(), "Failed to open Maestro file '" + filename + "'");
        Open(stream);
    }

    explicit Impl(const std::shared_ptr<std::istream>& stream) {
        require_usable_stream(stream.get(),
                              "Cannot read Maestro input: the stream is null or has failed");
        Open(stream);
    }

    void Open(const std::shared_ptr<std::istream>& stream) {
        try {
            reader = std::make_unique<schrodinger::mae::Reader>(stream);
        } catch (const std::exception& e) {
            throw io::FileError(std::string("Failed to create Maestro reader from stream: ") +
                                e.what());
        }
    }

    // A failed gzip read is the cause of whatever maeparser then reports: a block cut
    // short, or an end of file where the file does not end.
    void ThrowIfInputFailed() const {
        if (gzip && gzip->Failed()) throw io::FormatError(gzip->Error());
    }

    bool Read(Mol& mol) { // NOLINT(readability-make-member-function-const) -- advances reader state
        std::shared_ptr<schrodinger::mae::Block> block;
        try {
            block = reader->next(schrodinger::mae::CT_BLOCK);
        } catch (const std::exception& e) {
            ThrowIfInputFailed();
            throw io::FormatError(std::string("Error reading CT block: ") + e.what());
        }

        if (!block) {
            ThrowIfInputFailed();
            return false;
        }

        mol.Clear();

        // Extract title
        if (block->hasStringProperty(schrodinger::mae::CT_TITLE)) {
            mol.title = block->getStringProperty(schrodinger::mae::CT_TITLE);
        } else if (block->hasStringProperty("s_m_entry_name")) {
            mol.title = block->getStringProperty("s_m_entry_name");
        }

        // Extract CT-level properties (non-structural ones go to ct_properties)
        for (const auto& [key, val] : block->getProperties<std::string>()) {
            if (structural_ct_props().count(key) == 0) {
                mol.ct_properties[key] = val;
            }
        }
        for (const auto& [key, val] : block->getProperties<int>()) {
            if (structural_ct_props().count(key) == 0) {
                mol.ct_properties[key] = std::to_string(val);
            }
        }
        for (const auto& [key, val] : block->getProperties<double>()) {
            if (structural_ct_props().count(key) == 0) {
                mol.ct_properties[key] = std::to_string(val);
            }
        }
        for (const auto& [key, val] : block->getProperties<schrodinger::mae::BoolProperty>()) {
            if (structural_ct_props().count(key) == 0) {
                mol.ct_properties[key] = (val == 1u) ? "1" : "0";
            }
        }

        // Extract atoms
        if (block->hasIndexedBlock(schrodinger::mae::ATOM_BLOCK)) {
            auto atom_block = block->getIndexedBlock(schrodinger::mae::ATOM_BLOCK);
            std::size_t num_atoms = atom_block->size();
            mol.atoms.resize(num_atoms);

            // Get structural property columns
            auto z_prop = atom_block->getIntProperty(schrodinger::mae::ATOM_ATOMIC_NUM);
            auto x_prop = atom_block->getRealProperty(schrodinger::mae::ATOM_X_COORD);
            auto y_prop = atom_block->getRealProperty(schrodinger::mae::ATOM_Y_COORD);
            auto z_coord = atom_block->getRealProperty(schrodinger::mae::ATOM_Z_COORD);
            auto fc_prop = atom_block->getIntProperty(schrodinger::mae::ATOM_FORMAL_CHARGE);
            auto aname_prop = atom_block->getStringProperty("s_m_pdb_atom_name");
            auto rname_prop = atom_block->getStringProperty("s_m_pdb_residue_name");
            auto rnum_prop = atom_block->getIntProperty("i_m_residue_number");
            auto chain_prop = atom_block->getStringProperty("s_m_chain_name");
            auto icode_prop = atom_block->getStringProperty("s_m_pdb_insertion_code");
            auto bfac_prop = atom_block->getRealProperty("r_m_pdb_tfactor");
            auto occ_prop = atom_block->getRealProperty("r_m_pdb_occupancy");
            auto ss_prop = atom_block->getIntProperty("i_m_secondary_structure");
            auto ligand_prop = atom_block->getIntProperty("i_psp_ligand_atom");
            auto isotope_prop = atom_block->getIntProperty("i_m_isotope");
            // Schrodinger's files and CtWriter carry partial charges as r_m_charge1;
            // r_m_partial_charge is the older key, read only where the first is absent.
            auto partial_charge_prop = atom_block->getRealProperty("r_m_charge1");
            auto legacy_partial_charge_prop = atom_block->getRealProperty("r_m_partial_charge");

            for (std::size_t i = 0; i < num_atoms; ++i) {
                auto& atom = mol.atoms[i];
                if (z_prop && z_prop->isDefined(i)) atom.atomic_number = (*z_prop)[i];
                if (x_prop && x_prop->isDefined(i)) atom.x = (*x_prop)[i];
                if (y_prop && y_prop->isDefined(i)) atom.y = (*y_prop)[i];
                if (z_coord && z_coord->isDefined(i)) atom.z = (*z_coord)[i];
                if (fc_prop && fc_prop->isDefined(i)) atom.formal_charge = (*fc_prop)[i];
                if (aname_prop && aname_prop->isDefined(i)) atom.atom_name = (*aname_prop)[i];
                if (rname_prop && rname_prop->isDefined(i)) atom.residue_name = (*rname_prop)[i];
                if (rnum_prop && rnum_prop->isDefined(i)) atom.residue_number = (*rnum_prop)[i];
                if (chain_prop && chain_prop->isDefined(i)) atom.chain_id = (*chain_prop)[i];
                if (icode_prop && icode_prop->isDefined(i)) atom.insert_code = (*icode_prop)[i];
                if (bfac_prop && bfac_prop->isDefined(i)) atom.bfactor = (*bfac_prop)[i];
                if (occ_prop && occ_prop->isDefined(i)) atom.occupancy = (*occ_prop)[i];
                if (ss_prop && ss_prop->isDefined(i)) atom.secondary_structure = (*ss_prop)[i];
                if (ligand_prop && ligand_prop->isDefined(i))
                    atom.is_ligand_atom = ((*ligand_prop)[i] == 1);
                if (isotope_prop && isotope_prop->isDefined(i)) atom.isotope = (*isotope_prop)[i];
                if (partial_charge_prop && partial_charge_prop->isDefined(i)) {
                    atom.partial_charge = (*partial_charge_prop)[i];
                } else if (legacy_partial_charge_prop && legacy_partial_charge_prop->isDefined(i)) {
                    atom.partial_charge = (*legacy_partial_charge_prop)[i];
                }
            }

            // Extract non-structural atom properties
            for (const auto& [key, prop] : atom_block->getProperties<int>()) {
                if (structural_atom_props().count(key)) continue;
                for (std::size_t i = 0; i < num_atoms; ++i) {
                    if (prop->isDefined(i)) {
                        mol.atoms[i].properties[key] = std::to_string((*prop)[i]);
                    }
                }
            }
            for (const auto& [key, prop] : atom_block->getProperties<double>()) {
                if (structural_atom_props().count(key)) continue;
                for (std::size_t i = 0; i < num_atoms; ++i) {
                    if (prop->isDefined(i)) {
                        mol.atoms[i].properties[key] = std::to_string((*prop)[i]);
                    }
                }
            }
            for (const auto& [key, prop] : atom_block->getProperties<std::string>()) {
                if (structural_atom_props().count(key)) continue;
                for (std::size_t i = 0; i < num_atoms; ++i) {
                    if (prop->isDefined(i)) {
                        mol.atoms[i].properties[key] = (*prop)[i];
                    }
                }
            }
        }

        // Extract bonds
        if (block->hasIndexedBlock(schrodinger::mae::BOND_BLOCK)) {
            auto bond_block = block->getIndexedBlock(schrodinger::mae::BOND_BLOCK);
            std::size_t num_bonds = bond_block->size();
            mol.bonds.resize(num_bonds);

            auto from_prop = bond_block->getIntProperty(schrodinger::mae::BOND_ATOM_1);
            auto to_prop = bond_block->getIntProperty(schrodinger::mae::BOND_ATOM_2);
            auto order_prop = bond_block->getIntProperty(schrodinger::mae::BOND_ORDER);

            if (!from_prop || !to_prop || !order_prop) {
                throw io::FormatError("Bond block missing required property column(s): " +
                                      std::string(!from_prop ? "bond_atom_1 " : "") +
                                      std::string(!to_prop ? "bond_atom_2 " : "") +
                                      std::string(!order_prop ? "bond_order" : ""));
            }

            for (std::size_t i = 0; i < num_bonds; ++i) {
                auto& bond = mol.bonds[i];
                // Convert from 1-based to 0-based
                bond.atom1_index = (*from_prop)[i] - 1;
                bond.atom2_index = (*to_prop)[i] - 1;
                bond.order = (*order_prop)[i];
            }
        }

        return true;
    }
};

CtReader::CtReader(const std::string& filename) : pimpl_(std::make_unique<Impl>(filename)) {}

// By value to match CtWriter's stream constructor; maeparser copies the pointer it keeps.
CtReader::CtReader(
    std::shared_ptr<std::istream> stream) // NOLINT(performance-unnecessary-value-param)
    : pimpl_(std::make_unique<Impl>(stream)) {}

bool CtReader::Read(Mol& mol) { return pimpl_->Read(mol); }

CtReader::~CtReader() = default;
CtReader::CtReader(CtReader&&) noexcept = default;
CtReader& CtReader::operator=(CtReader&&) noexcept = default;

} // namespace vallis::chem::io::maestro::detail
