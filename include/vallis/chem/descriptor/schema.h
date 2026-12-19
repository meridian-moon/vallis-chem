#ifndef VALLIS_DESCRIPTOR_SCHEMA_H
#define VALLIS_DESCRIPTOR_SCHEMA_H

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::descriptor {

enum class ValueKind {
    Bool = 0,
    Int = 1,
    Float = 2,
    String = 3,
    FloatVector = 4,
    IntVector = 5,
    FloatMatrix = 6,
    IntMatrix = 7,
    CountedStringKeys = 8,
    CountedIntegerKeys = 9,
    CountedFloatKeys = 10,
    DenseBinaryFingerprint = 11,
    SparseBinaryFingerprint = 12,
    DenseCountFingerprint = 13,
    SparseCountFingerprint = 14,
};

struct Shape {
    std::vector<std::uint64_t> dimensions;
};

/// \brief Bitmap describing molecule prerequisites required by a descriptor.
using Prerequisites = std::uint32_t;

/// \brief Descriptor has no special input prerequisites.
inline constexpr Prerequisites PREREQUISITE_NONE = 0u;

/// \brief Descriptor requires a molecular graph.
inline constexpr Prerequisites PREREQUISITE_GRAPH = 1u << 0u;

/// \brief Descriptor requires existing 2D coordinates on the input molecule.
inline constexpr Prerequisites PREREQUISITE_COORDINATES_2D = 1u << 1u;

/// \brief Descriptor requires existing 3D coordinates on the input molecule.
inline constexpr Prerequisites PREREQUISITE_COORDINATES_3D = 1u << 2u;

/// \brief Treat every currently representable prerequisite bit as available.
inline constexpr Prerequisites PREREQUISITE_ALL = std::numeric_limits<Prerequisites>::max();

/// \brief Return prerequisite bits that are not present in an input.
Prerequisites missing_prerequisites(Prerequisites required, Prerequisites available);

/// \brief Return whether an input satisfies all required prerequisite bits.
bool prerequisites_satisfied(Prerequisites required, Prerequisites available);

struct Definition {
    std::string name;
    ValueKind value_kind = ValueKind::Float;
    std::string group;
    std::string source_name;
    std::string source_type;
    std::string source_version;
    std::string parameters;
    std::string units;
    std::string description;
    /// \brief Bitmap of input prerequisites required to compute this descriptor.
    ///
    /// Descriptor factories use this metadata to leave values missing when an
    /// input molecule does not already satisfy the requirement. Coordinate
    /// prerequisites are declarative; descriptor calculators do not generate
    /// coordinates implicitly.
    Prerequisites prerequisites = PREREQUISITE_NONE;
    std::optional<descriptor::Shape> shape;
    /// \brief Curated cross-source identity for deduplication.
    ///
    /// A non-empty namespaced string (e.g. "quantity:exact_molecular_weight")
    /// marks descriptors that run the same computation and therefore produce
    /// provably identical values. Empty means the descriptor has no known
    /// cross-source equivalent and is never deduplicated.
    std::string canonical_id;
};

class Schema {
public:
    explicit Schema(std::vector<descriptor::Definition> definitions);

    std::size_t Size() const;
    const std::string& SchemaId() const;
    const descriptor::Definition& Definition(std::size_t index) const;
    std::size_t IndexOf(const std::string& name) const;
    bool Contains(const std::string& name) const;
    std::vector<std::size_t> IndicesForGroup(const std::string& group) const;
    std::shared_ptr<const descriptor::Schema> Project(const std::vector<std::string>& names) const;
    const std::vector<descriptor::Definition>& Definitions() const;

private:
    std::vector<descriptor::Definition> definitions_;
    std::unordered_map<std::string, std::size_t> index_by_name_;
    std::unordered_map<std::string, std::vector<std::size_t>> indices_by_group_;
    std::string schema_id_;
};

class SchemaBuilder {
public:
    void Add(descriptor::Definition definition);
    std::shared_ptr<const descriptor::Schema> Build() const;

private:
    std::vector<descriptor::Definition> definitions_;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_SCHEMA_H
