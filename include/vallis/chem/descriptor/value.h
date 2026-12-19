#ifndef VALLIS_DESCRIPTOR_VALUE_H
#define VALLIS_DESCRIPTOR_VALUE_H

#include "vallis/chem/descriptor/schema.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <variant>
#include <vector>

namespace vallis::chem::descriptor {

struct CountedStringKeys {
    std::vector<std::string> keys;
    std::vector<std::uint32_t> counts;

    std::size_t size() const;
};

struct CountedIntegerKeys {
    std::vector<std::int64_t> keys;
    std::vector<std::uint32_t> counts;

    std::size_t size() const;
};

bool operator==(const descriptor::CountedStringKeys& lhs, const descriptor::CountedStringKeys& rhs);
bool operator!=(const descriptor::CountedStringKeys& lhs, const descriptor::CountedStringKeys& rhs);
bool operator==(const descriptor::CountedIntegerKeys& lhs,
                const descriptor::CountedIntegerKeys& rhs);
bool operator!=(const descriptor::CountedIntegerKeys& lhs,
                const descriptor::CountedIntegerKeys& rhs);

namespace detail {
using ScalarStorage = std::variant<bool, std::int64_t, double, std::string,
                                   std::vector<std::int64_t>, std::vector<double>,
                                   descriptor::CountedStringKeys, descriptor::CountedIntegerKeys>;
} // namespace detail

class Value {
public:
    static descriptor::Value Bool(bool value);
    static descriptor::Value Int(std::int64_t value);
    static descriptor::Value Float(double value);
    static descriptor::Value String(std::string value);
    static descriptor::Value IntVector(std::vector<std::int64_t> values);
    static descriptor::Value FloatVector(std::vector<double> values);
    static descriptor::Value IntMatrix(std::vector<std::uint64_t> shape,
                                       std::vector<std::int64_t> values);
    static descriptor::Value FloatMatrix(std::vector<std::uint64_t> shape,
                                         std::vector<double> values);
    static descriptor::Value CountedStringKeys(std::vector<std::string> keys,
                                               std::vector<std::uint32_t> counts);
    static descriptor::Value CountedIntegerKeys(std::vector<std::int64_t> keys,
                                                std::vector<std::uint32_t> counts);

    ValueKind Kind() const;
    const std::vector<std::uint64_t>& Shape() const;

    bool AsBool() const;
    std::int64_t AsInt() const;
    double AsFloat() const;
    const std::string& AsString() const;
    const std::vector<std::int64_t>& AsIntVector() const;
    const std::vector<double>& AsFloatVector() const;
    const descriptor::CountedStringKeys& CountedStringKeys() const;
    const descriptor::CountedIntegerKeys& CountedIntegerKeys() const;

    bool operator==(const descriptor::Value& other) const;
    bool operator!=(const descriptor::Value& other) const;

private:
    ValueKind kind_ = ValueKind::Float;
    detail::ScalarStorage storage_ = 0.0;
    std::vector<std::uint64_t> shape_;

    Value(ValueKind kind, detail::ScalarStorage storage, std::vector<std::uint64_t> shape = {});
};

} // namespace vallis::chem::descriptor

#endif // VALLIS_DESCRIPTOR_VALUE_H
