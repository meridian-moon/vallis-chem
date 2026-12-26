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

    /// Sets the parts of a Maestro property key that the data tags carry.
    ///
    /// :param tags: ``TAG_*`` flags.
    void SetTags(const Tag tags) { tags_ = tags; }
    /// :returns: The ``TAG_*`` flags; ``TAG_ALL`` by default.
    [[nodiscard]] Tag GetTags() const { return tags_; }

    /// Sets the perception steps that run on each molecule after it is read.
    ///
    /// :param perception: ``PERCEPTION_*`` flags.
    void SetPerception(const Perception perception) { perception_ = perception; }
    /// :returns: The ``PERCEPTION_*`` flags; ``PERCEPTION_DEFAULT`` by default.
    [[nodiscard]] Perception GetPerception() const { return perception_; }

    /// Sets the number of reader threads.
    ///
    /// :param num_threads: With 0 or 1 the reader reads on the calling thread.
    void SetNumThreads(const unsigned int num_threads) { num_threads_ = num_threads; }
    /// :returns: The number of reader threads; by default 2, or 1 on a single-core machine.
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
    /// :returns: The ``oechem::CONF_TEST_*`` constant in use.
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

    /// Sets the ``TAG_*`` flags. MaestroWriter does not use them: it writes every data
    /// tag, under its whole key, whatever the flags are.
    ///
    /// :param tags: ``TAG_*`` flags.
    void SetTags(const Tag tags) { tags_ = tags; }
    /// :returns: The flags set; ``TAG_ALL`` by default.
    [[nodiscard]] Tag GetTags() const { return tags_; }

    /// Sets whether the writer creates the file or appends to it.
    ///
    /// :param mode: ``WRITE_CREATE`` or ``WRITE_APPEND``.
    void SetMode(const WriteMode mode) { mode_ = mode; }
    /// :returns: The write mode; ``WRITE_CREATE`` by default.
    [[nodiscard]] WriteMode GetMode() const { return mode_; }

    /// Sets the owner that MaestroWriter gives a data tag that names none: with the
    /// owner ``acme``, it writes the tag ``foo`` as ``s_acme_foo``.
    ///
    /// :param owner: Owner component of a Maestro property key.
    void SetDefaultOwner(const std::string& owner) { default_owner_ = owner; }
    /// :returns: The owner set; ``user`` by default.
    [[nodiscard]] const std::string& GetDefaultOwner() const { return default_owner_; }

private:
    Tag tags_ = TAG_ALL;
    WriteMode mode_ = WRITE_CREATE;
    std::string default_owner_ = "user";
};

} // namespace vallis::chem::io::maestro
