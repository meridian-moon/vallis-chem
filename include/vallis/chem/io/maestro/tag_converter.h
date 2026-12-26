#pragma once

/// \file tag_converter.h
/// \brief Conversion between Maestro t_o_d property keys and formatted data tags.

#include <string>

#include "vallis/chem/io/maestro/config.h"

namespace vallis::chem::io::maestro {

/// Bidirectional data tag key conversion utility.
///
/// Handles conversion between full Maestro t_o_d keys (e.g., ``r_m_x_coord``)
/// and formatted keys controlled by the Tag bitmask.
class TagConverter {
public:
    /// Construct with tag format bitmask and default owner for inference.
    ///
    /// :param tags: Bitmask controlling which key components to include.
    /// :param default_owner: Owner used when reconstructing keys missing an owner.
    explicit TagConverter(Tag tags = TAG_ALL, std::string default_owner = "user");

    /// Convert a full Maestro key (t_o_d) to a formatted key per the tag bitmask.
    ///
    /// :param maestro_key: Full Maestro key (e.g., ``r_m_x_coord``).
    /// :returns: Formatted key. Non-t_o_d keys returned as-is.
    std::string ToFormatted(const std::string& maestro_key) const;

    /// Convert a formatted key back to a full Maestro t_o_d key.
    ///
    /// If the key is already in full t_o_d format, returns as-is.
    /// If the type prefix is missing, uses type_hint (defaults to 's').
    /// If the owner is missing, uses the default_owner.
    ///
    /// :param formatted_key: The formatted key to reconstruct.
    /// :param type_hint: OE data type char ('i','r','s','b') for inference.
    /// :returns: Full Maestro t_o_d key.
    std::string ToMaestroTag(const std::string& formatted_key, char type_hint = '\0') const;

    /// Check if a key matches the full Maestro t_o_d format.
    ///
    /// :param key: The key to check.
    /// :returns: True if the key has a valid type prefix, underscore, owner, underscore, name.
    static bool IsFullMaestroKey(const std::string& key);

    /// :returns: The ``TAG_*`` flags in use.
    Tag GetTags() const;
    /// Sets the key components that formatted keys include.
    ///
    /// :param tags: ``TAG_*`` flags.
    void SetTags(Tag tags);
    /// :returns: The owner given to keys that name none.
    const std::string& GetDefaultOwner() const;
    /// Sets the owner given to keys that name none.
    ///
    /// :param owner: Owner component, such as ``user``.
    void SetDefaultOwner(const std::string& owner);

private:
    Tag tags_;
    std::string default_owner_;

    /// Check if a character is a valid Maestro type prefix.
    static bool IsValidTypePrefix(char c);
};

} // namespace vallis::chem::io::maestro
