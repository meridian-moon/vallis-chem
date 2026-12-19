#ifndef VALLIS_DESCRIPTOR_ROW_H
#define VALLIS_DESCRIPTOR_ROW_H

#include "vallis/chem/descriptor/schema.h"
#include "vallis/chem/descriptor/value.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::descriptor {

class Selection;

enum class ValueType {
    INTEGER,
    FLOAT,
    STRING,
};

enum class ComparisonMode {
    COUNT_OVERLAP,
    EXACT_COUNT,
    PRESENCE,
};

struct Spec {
    descriptor::ValueType value_type = descriptor::ValueType::STRING;
    std::string source_name;
    std::string source_type;
    std::string source_version;
    std::string parameters;
};

bool operator==(const descriptor::Spec& lhs, const descriptor::Spec& rhs);
bool operator!=(const descriptor::Spec& lhs, const descriptor::Spec& rhs);

class Row {
public:
    Row() = default;
    Row(descriptor::Spec spec, std::vector<std::string> keys, std::vector<std::uint32_t> counts);
    Row(descriptor::Spec spec, std::vector<std::int64_t> keys, std::vector<std::uint32_t> counts);
    Row(descriptor::Spec spec, std::vector<double> keys, std::vector<std::uint32_t> counts);
    Row(std::shared_ptr<const descriptor::Schema> schema,
        std::vector<std::optional<descriptor::Value>> values, std::string row_id = "");

    static Row FromStrings(descriptor::Spec spec, const std::vector<std::string>& keys);
    static Row FromIntegers(descriptor::Spec spec, const std::vector<std::int64_t>& keys);
    static Row FromFloats(descriptor::Spec spec, const std::vector<double>& keys);
    static Row FromStringCounts(descriptor::Spec spec, const std::vector<std::string>& keys,
                                const std::vector<std::uint32_t>& counts);
    static Row FromIntegerCounts(descriptor::Spec spec, const std::vector<std::int64_t>& keys,
                                 const std::vector<std::uint32_t>& counts);
    static Row FromFloatCounts(descriptor::Spec spec, const std::vector<double>& keys,
                               const std::vector<std::uint32_t>& counts);

    const descriptor::Spec& Spec() const;
    descriptor::ValueType ValueType() const;
    std::size_t Size() const;
    std::uint64_t TotalCount() const;

    const std::vector<std::string>& StringKeys() const;
    const std::vector<std::int64_t>& IntegerKeys() const;
    const std::vector<double>& FloatKeys() const;
    const std::vector<std::uint32_t>& Counts() const;

    const std::uint32_t* CountData() const;
    std::uint64_t CountDataAddress() const;
    const std::int64_t* IntegerKeyData() const;
    std::uint64_t IntegerKeyDataAddress() const;
    const double* FloatKeyData() const;
    std::uint64_t FloatKeyDataAddress() const;

    const descriptor::Schema& Schema() const;
    std::shared_ptr<const descriptor::Schema> SchemaPtr() const;
    const std::string& RowId() const;
    bool Has(const std::string& name) const;
    bool Has(std::size_t index) const;
    const descriptor::Value& Value(const std::string& name) const;
    const descriptor::Value& Value(std::size_t index) const;
    const std::vector<std::optional<descriptor::Value>>& Values() const;
    bool Bool(const std::string& name) const;
    std::int64_t Int(const std::string& name) const;
    double Float(const std::string& name) const;
    const std::string& String(const std::string& name) const;
    Row Subset(const std::vector<std::string>& names) const;
    Row Subset(const Selection& selection) const;

private:
    descriptor::Spec spec_;
    std::vector<std::string> string_keys_;
    std::vector<std::int64_t> integer_keys_;
    std::vector<double> float_keys_;
    std::vector<std::uint32_t> counts_;
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::optional<descriptor::Value>> values_;
    std::string row_id_;

    void ValidateStorage() const;
    void ValidateTypedStorage() const;
};

bool operator==(const Row& lhs, const Row& rhs);
bool operator!=(const Row& lhs, const Row& rhs);

class RowBuilder {
public:
    /// \brief Build a schema-backed descriptor row.
    ///
    /// \param schema Shared descriptor schema for the row.
    /// \param available_prerequisites Bitmap of prerequisites available on the
    ///     input used to compute this row. Values set for descriptors whose
    ///     required bits are absent are ignored and remain missing.
    /// \throws std::invalid_argument: When the schema is null.
    explicit RowBuilder(std::shared_ptr<const descriptor::Schema> schema,
                        Prerequisites available_prerequisites = PREREQUISITE_ALL);

    /// \brief Set one descriptor value when its prerequisites are available.
    ///
    /// When the descriptor definition has prerequisite bits that are not
    /// present in ``AvailablePrerequisites()``, the value is left missing.
    ///
    /// \throws std::out_of_range: When the descriptor name is not in the schema.
    /// \throws std::invalid_argument: When the value kind or shape does not
    ///     match the descriptor definition.
    void Set(const std::string& name, descriptor::Value value);

    /// \brief Set one descriptor value by its resolved schema index.
    ///
    /// Behaves exactly like the name overload but skips the name-to-index
    /// lookup. Prefer this on hot paths where the caller has already resolved
    /// the index (for example, after a request-membership check).
    ///
    /// \throws std::out_of_range: When the index is outside the schema.
    /// \throws std::invalid_argument: When the value kind or shape does not
    ///     match the descriptor definition.
    void Set(std::size_t index, descriptor::Value value);

    /// \brief Return prerequisite bits available for this row.
    Prerequisites AvailablePrerequisites() const;

    /// \brief Return the completed schema-backed descriptor row.
    Row Build(std::string row_id = "") const;

private:
    std::shared_ptr<const descriptor::Schema> schema_;
    std::vector<std::optional<descriptor::Value>> values_;
    Prerequisites available_prerequisites_ = PREREQUISITE_ALL;
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_ROW_H
