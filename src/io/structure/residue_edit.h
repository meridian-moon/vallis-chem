#pragma once

/// \file residue_edit.h
/// \brief The traversal of every header record that names a residue, shared by renumber_residues
/// and the functions that rename and remove chains.

#include <map>
#include <optional>
#include <string>
#include <vector>

#include "vallis/chem/io/structure/pdb_records.h"
#include "vallis/chem/io/structure/renumber.h"
#include "vallis/chem/io/structure/structure.h"

namespace vallis::chem::io::structure {

/// \brief Where an edit puts a residue; the name stays.
struct ResiduePlace {
    std::string chain;
    int number = 0;
    char icode = ' ';
};

/// \brief An edit of residues, as the records that name them see it.
class ResidueMap {
public:
    ResidueMap() = default;
    ResidueMap(const ResidueMap&) = delete;
    ResidueMap& operator=(const ResidueMap&) = delete;
    virtual ~ResidueMap() = default;

    /// \brief The new place of \p id, or nothing when the records that name it lose it.
    virtual std::optional<ResiduePlace> Place(const ResidueId& id) const = 0;

    /// \brief The new id of a chain, or nothing when it goes, for a field that names a chain and no
    /// residue number (a SEQADV deletion, a residue without a number in the sequence scheme).
    virtual std::optional<std::string> PlaceChain(const std::string& chain) const { return chain; }

    /// \brief The chains that \p column can stand for in a HET record kept verbatim, whose column
    /// holds the first character of a longer id; never empty.
    virtual std::vector<std::string> ChainsOfColumn(const std::string& column) const {
        return {column};
    }

    /// \brief False when that column would name another chain for the new id \p chain, so that the
    /// record goes.
    virtual bool ColumnNames(const std::string& /*chain*/) const { return true; }
};

/// \brief The residue that a HET record names, with the chain as its column has it; nothing for
/// another record and for one without a number.
std::optional<ResidueId> het_record_residue(const PdbRecord& record);

/// \brief The residues with atoms that _pdbx_poly_seq_scheme lists, by
/// "label_asym_id|label_seq_id".
using ObservedResidues = std::map<std::string, ResidueId>;

/// \brief Each residue with atoms by the start of its row key in _pdbx_poly_seq_scheme.
///
/// The first model's, and the first at a position, as for the writer of that category.
ObservedResidues observed_positions(const Structure& s);

/// \brief Applies \p f to each header family edit_header_residues changes, in \p a and \p b.
template <typename A, typename B, typename F>
void for_each_family(A& a, B& b, F f) {
    f(a.missing_residues, b.missing_residues);
    f(a.missing_atoms, b.missing_atoms);
    f(a.dbrefs, b.dbrefs);
    f(a.seqadvs, b.seqadvs);
    f(a.modres, b.modres);
    f(a.het_text, b.het_text);
    f(a.het_atom_counts, b.het_atom_counts);
    f(a.helices, b.helices);
    f(a.sheets, b.sheets);
    f(a.connections, b.connections);
    f(a.cispeps, b.cispeps);
    f(a.sites, b.sites);
    f(a.extra_items, b.extra_items);
    f(a.extra_rows, b.extra_rows);
    f(a.extra_pdb_records, b.extra_pdb_records);
    f(a.extra_pdb_positions, b.extra_pdb_positions);
}

/// \brief Applies \p map to every record of \p header that names a residue, with the rules of
/// renumber_residues for one that loses it.
///
/// \param header A Structure with the header families of for_each_family. Its models are not used.
/// \param map The edit.
/// \param het_keys The new het_key of each residue of the models by its old one, empty for a
///     residue that goes.
/// \param observed observed_positions of the models, before the edit.
/// \returns The records removed, in the order of the families in a PDB file.
/// \throws std::invalid_argument when HET data of two residues would get one het_key; \p header is
///     then partly changed.
std::vector<DroppedRecord> edit_header_residues(Structure& header, const ResidueMap& map,
                                                std::map<std::string, std::string> het_keys,
                                                ObservedResidues observed);

/// \brief The fingerprints of Metadata that match the residues of a Structure before an edit.
///
/// A fingerprint says that its residues are the ones that were read. It moves with them only while
/// that holds.
class ResidueFingerprints {
public:
    explicit ResidueFingerprints(const Structure& s);

    /// \brief Makes the fingerprints that matched match the residues of \p s again, which has the
    /// models it had, edited.
    void Update(Structure& s) const;

private:
    bool het_absent_ = false;
    bool water_formul_absent_ = false;
    std::optional<std::size_t> labelled_; ///< the model Metadata::labels_derived describes
};

} // namespace vallis::chem::io::structure
