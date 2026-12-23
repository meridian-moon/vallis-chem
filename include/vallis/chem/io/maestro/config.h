#pragma once

/// \file config.h
/// \brief Tag, perception and write-mode bitmasks and the Maestro reader and
/// writer configurations.

#include <algorithm>
#include <stdexcept>
#include <string>
#include <thread>

#include "vallis/chem/io/oechem_config.h"

namespace vallis::chem::io::maestro {

/// Bitmask controlling data tag name formatting from Maestro t_o_d keys.
enum Tag : unsigned int {
    TAG_NONE = 0x0,
    TAG_TYPE = 0x1,
    TAG_OWNER = 0x2,
    TAG_NAME = 0x4,
    TAG_ALL = TAG_TYPE | TAG_OWNER | TAG_NAME
};

inline Tag operator|(const Tag a, const Tag b) {
    return static_cast<Tag>(static_cast<unsigned>(a) | static_cast<unsigned>(b));
}
inline Tag operator&(const Tag a, const Tag b) {
    return static_cast<Tag>(static_cast<unsigned>(a) & static_cast<unsigned>(b));
}
inline Tag operator^(const Tag a, const Tag b) {
    return static_cast<Tag>(static_cast<unsigned>(a) ^ static_cast<unsigned>(b));
}
inline Tag operator~(const Tag a) { return static_cast<Tag>(~static_cast<unsigned>(a)); }

/// Bitmask controlling post-parse perception steps.
///
/// Steps execute in the listed order; steps not in the mask are skipped.
enum Perception : unsigned int {
    PERCEPTION_NONE = 0x0,
    PERCEPTION_CONNECTIVITY = 0x1,
    PERCEPTION_RINGS = 0x2,
    PERCEPTION_BOND_ORDERS = 0x4,
    PERCEPTION_IMPLICIT_HYDROGENS = 0x8,
    PERCEPTION_FORMAL_CHARGES = 0x10,
    PERCEPTION_ALL = PERCEPTION_CONNECTIVITY | PERCEPTION_RINGS | PERCEPTION_BOND_ORDERS |
        PERCEPTION_IMPLICIT_HYDROGENS | PERCEPTION_FORMAL_CHARGES,
    PERCEPTION_DEFAULT = PERCEPTION_RINGS | PERCEPTION_IMPLICIT_HYDROGENS |
        PERCEPTION_FORMAL_CHARGES
};

inline Perception operator|(const Perception a, const Perception b) {
    return static_cast<Perception>(static_cast<unsigned>(a) | static_cast<unsigned>(b));
}
inline Perception operator&(const Perception a, const Perception b) {
    return static_cast<Perception>(static_cast<unsigned>(a) & static_cast<unsigned>(b));
}
inline Perception operator^(const Perception a, const Perception b) {
    return static_cast<Perception>(static_cast<unsigned>(a) ^ static_cast<unsigned>(b));
}
inline Perception operator~(const Perception a) {
    return static_cast<Perception>(~static_cast<unsigned>(a));
}

namespace detail {

/// Default reader thread count.
///
/// :returns: min(2, hardware threads), or 1 when the hardware thread count is unknown.
inline unsigned int default_num_threads() {
    const unsigned int hw = std::thread::hardware_concurrency();
    return (hw == 0) ? 1 : std::min(hw, 2U);
}

} // namespace detail

/// Reader configuration combining tag format, perception, thread count and
/// conformer test.
class ReaderConfig {
public:
    ReaderConfig() = default;

    ReaderConfig(const Tag tags, const Perception perception,
                 const unsigned int num_threads = detail::default_num_threads())
        : tags_(tags), perception_(perception), num_threads_(num_threads) {}

    void SetTags(const Tag tags) { tags_ = tags; }
    [[nodiscard]] Tag GetTags() const { return tags_; }

    void SetPerception(const Perception perception) { perception_ = perception; }
    [[nodiscard]] Perception GetPerception() const { return perception_; }

    void SetNumThreads(const unsigned int num_threads) { num_threads_ = num_threads; }
    [[nodiscard]] unsigned int GetNumThreads() const { return num_threads_; }

    /// Sets how consecutive CT blocks group into one multi-conformer molecule.
    ///
    /// :param conf_test: One of the ``oechem::CONF_TEST_*`` constants.
    /// :raises std::invalid_argument: When ``conf_test`` names no conformer test.
    void SetConfTest(const unsigned int conf_test) {
        if (conf_test > oechem::CONF_TEST_ABS_CANONICAL) {
            throw std::invalid_argument("unknown conformer test " + std::to_string(conf_test));
        }
        conf_test_ = conf_test;
    }
    [[nodiscard]] unsigned int GetConfTest() const { return conf_test_; }

private:
    Tag tags_ = TAG_ALL;
    Perception perception_ = PERCEPTION_DEFAULT;
    unsigned int num_threads_ = detail::default_num_threads();
    unsigned int conf_test_ = oechem::CONF_TEST_DEFAULT;
};

/// Write mode for the Maestro writers.
enum WriteMode : unsigned int {
    WRITE_CREATE = 0, ///< Overwrite or create a new file (writes the header block).
    WRITE_APPEND = 1  ///< Append CT blocks to an existing file (no header).
};

/// Writer configuration combining tag format, write mode and default owner.
class WriterConfig {
public:
    WriterConfig() = default;

    WriterConfig(const Tag tags, const WriteMode mode,
                 const std::string& default_owner = "user") // NOLINT(*-pass-by-value)
        : tags_(tags), mode_(mode), default_owner_(default_owner) {}

    void SetTags(const Tag tags) { tags_ = tags; }
    [[nodiscard]] Tag GetTags() const { return tags_; }

    void SetMode(const WriteMode mode) { mode_ = mode; }
    [[nodiscard]] WriteMode GetMode() const { return mode_; }

    void SetDefaultOwner(const std::string& owner) { default_owner_ = owner; }
    [[nodiscard]] const std::string& GetDefaultOwner() const { return default_owner_; }

private:
    Tag tags_ = TAG_ALL;
    WriteMode mode_ = WRITE_CREATE;
    std::string default_owner_ = "user";
};

} // namespace vallis::chem::io::maestro
