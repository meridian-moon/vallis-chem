#ifndef VALLIS_MMPA_FRAGMENTATION_SETTINGS_H
#define VALLIS_MMPA_FRAGMENTATION_SETTINGS_H

#include "vallis/chem/mmpa/fragmenter.h"
#include "vallis/chem/mmpa/ring_perception.h"

#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief Every fragmentation option an analyzer applies, in a form a store can record.
///
/// The fragmenter keeps its cut strategy as an opaque polymorphic object with
/// no getter, so the analyzer owns this snapshot instead: every fragmentation
/// update changes it beside the fragmenter it configures, the store records it
/// as dataset.fragment_options, and the auxiliary series pass of an MCS
/// analysis is built from it. Every cut configuration the analyzer accepts is
/// the default (RDKit-compatible) strategy or SMARTS, so cut_smarts can
/// represent all of them. The binding never sees this header; Python reads the
/// recorded JSON instead.
struct FragmentationSettings {
    unsigned int min_cuts = 0;
    unsigned int max_cuts = 0;
    unsigned int max_cut_bonds = 0;
    unsigned int max_up_enumerations = 0;
    std::optional<unsigned int> max_heavy_atoms;
    std::optional<unsigned int> max_rotatable_bonds;
    std::string rotatable_smarts;
    /// std::nullopt for the default strategy; otherwise its SMARTS queries in order.
    std::optional<std::vector<std::string>> cut_smarts;
    RingPerceptionPolicy ring_perception = RingPerceptionPolicy::CONSULTED;
};

/// \brief A change to some of an analyzer's fragmentation settings.
///
/// Analyzer::ConfigureFragmentation applies it all or nothing. An empty field
/// leaves its setting as it is. The two optional bounds are int, not unsigned,
/// so one field can carry all three intents a caller has: leave the bound
/// (empty), clear it (-1) or set it (>= 0).
struct FragmentationUpdate {
    /// \brief Minimum cut count, at least 1 and at most the resulting max_cuts.
    std::optional<unsigned int> min_cuts;
    /// \brief Maximum cut count, at least 1 and at least the resulting min_cuts.
    std::optional<unsigned int> max_cuts;
    /// \brief Candidate cut-bond guard.
    ///
    /// Molecules with more eligible cut bonds are skipped; 0 means no limit.
    std::optional<unsigned int> max_cut_bonds;
    /// \brief Cap on the up-enumerations one role assignment may attempt.
    ///
    /// Forwards to Fragmenter::SetMaxUpEnumerations. The cap is per role
    /// assignment (one constant/variable orientation of one cut combination)
    /// and counts the attempts made beyond that assignment's baseline record:
    /// N permits the baseline plus N further attempted emissions, and the
    /// (N+2)th attempt throws. Attempts are charged before deduplication, so a
    /// configuration later discarded as a duplicate still consumes budget; 0
    /// permits the baseline record alone. Every unsigned int value is honoured,
    /// and the default of 1000 matches mmpdb. Without this the cap is
    /// unreachable from the public API, because the fragmenter accessors are
    /// private.
    std::optional<unsigned int> max_up_enumerations;
    /// \brief Maximum molecule heavy atom count: -1 clears the bound, >= 0 sets it.
    std::optional<int> max_heavy_atoms;
    /// \brief Maximum rotatable bond count: -1 clears the bound, >= 0 sets it.
    std::optional<int> max_rotatable_bonds;
    /// \brief SMARTS used to count rotatable bonds.
    std::optional<std::string> rotatable_smarts;
    /// \brief SMARTS used to select cut bonds; it replaces the default strategy.
    std::optional<std::string> cut_smarts;

    /// \brief Check the values that are invalid whatever the analyzer's current settings.
    ///
    /// Only the bounds' sign is checked here. The cut-count order and the
    /// SMARTS depend on, or need, the fragmenter, so
    /// Analyzer::ConfigureFragmentation checks those before it changes anything.
    ///
    /// \throws std::invalid_argument When max_heavy_atoms or
    ///         max_rotatable_bonds is negative but not -1.
    void Validate() const;
};

/// \brief The settings of a default-constructed Fragmenter: an analyzer's starting point.
FragmentationSettings default_fragmentation_settings();

/// \brief Read every option a fragmenter exposes.
///
/// \param fragmenter The configured fragmenter.
/// \param cut_smarts The SMARTS of its cut strategy, or std::nullopt for the
///        default strategy. The strategy has no getter, so the caller that set
///        it supplies it.
FragmentationSettings capture_fragmentation_settings(
    const Fragmenter& fragmenter, std::optional<std::vector<std::string>> cut_smarts);

/// \brief Build a fragmenter configured exactly as the settings say.
///
/// \throws FragmentationError or InvalidQueryError When the settings are ones
///         no fragmenter accepts (for example min_cuts above max_cuts).
Fragmenter make_fragmenter(const FragmentationSettings& settings);

/// \brief The dataset.fragment_options record of the settings (seams spec 7.2).
///
/// JSON with sorted keys and compact separators: cut_smarts (array of strings,
/// or null for the default strategy), max_cut_bonds, max_cuts, max_heavy_atoms
/// and max_rotatable_bonds (integer, or null when unset), max_up_enumerations,
/// min_cuts, ring_perception ("consulted" or "strict", the CLI spellings) and
/// rotatable_smarts. Strings are escaped the way Python's json.dumps escapes
/// ASCII text (0x00 to 0x7f), so for ASCII settings json.loads reads the record
/// back and json.dumps with sort_keys=True and separators=(",", ":")
/// reproduces it byte for byte. Bytes from 0x80 up pass through unescaped
/// (FragmentationUpdate's SMARTS fields accept text after whitespace, which
/// OEChem ignores), so a non-ASCII value still gives valid JSON when it is
/// UTF-8, but not json.dumps's \\u-escaped bytes.
std::string fragment_options_json(const FragmentationSettings& settings);

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_FRAGMENTATION_SETTINGS_H
