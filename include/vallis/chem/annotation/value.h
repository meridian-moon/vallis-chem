/// \file value.h
/// \brief Plain value types shared by structure annotations.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <variant>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace vallis::chem::annotation {

/// \brief A position in the molecule's coordinate frame.
struct Point3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    bool operator==(const Point3& other) const {
        return x == other.x && y == other.y && z == other.z;
    }
};

/// \brief Binary data tagged with its media type.
struct Blob {
    std::string bytes;     ///< Raw content; may contain NUL bytes.
    std::string mime_type; ///< Media type such as ``image/png``.
    /// Marks a value the JSON writer left out rather than an empty blob.
    bool omitted = false;

    bool operator==(const Blob& other) const {
        return bytes == other.bytes && mime_type == other.mime_type && omitted == other.omitted;
    }
};

/// \brief The kind of data a Value holds.
enum class ValueKind { BOOL, INTEGER, REAL, STRING, LIST, POINT, MOLECULE, BLOB };

/// \brief Lower-case name of a kind, as used in error messages and JSON.
std::string KindName(ValueKind kind);

/// \brief A property value: a scalar, string, list, point, molecule or blob.
///
/// Integers and reals are distinct kinds, so ``3`` and ``3.0`` are different
/// values. A molecule is stored as an immutable copy that copies of the Value
/// share, so copying a Value never copies the molecule.
class Value {
public:
    /// \brief The default value is ``false``.
    Value() = default;

    static Value FromBool(bool value);
    static Value FromInt(std::int64_t value);
    static Value FromReal(double value);
    static Value FromString(std::string value);
    static Value FromList(std::vector<Value> items);
    static Value FromPoint(Point3 point);
    /// \brief Store a copy of ``mol``; later changes to ``mol`` do not affect the value.
    /// \throws std::invalid_argument for a query molecule or a molecule without atoms.
    static Value FromMolecule(const OEChem::OEMolBase& mol);
    static Value FromBlob(Blob blob);

    ValueKind Kind() const;

    /// \name Accessors
    /// Each throws ``std::invalid_argument`` ("value is <actual>, not
    /// <expected>") when the value is of another kind.
    /// @{
    bool AsBool() const;
    std::int64_t AsInt() const;
    double AsReal() const;
    const std::string& AsString() const;
    const std::vector<Value>& AsList() const;
    Point3 AsPoint() const;
    const Blob& AsBlob() const;
    /// @}

    /// \brief Clear ``out`` and copy the stored molecule into it.
    /// \returns true on success; throws when the value is not a molecule.
    bool GetMolecule(OEChem::OEMolBase& out) const;

    /// \brief The shared stored molecule (C++ only).
    std::shared_ptr<const OEChem::OEMolBase> MoleculePtr() const;

    /// \brief Equality by kind and content; molecules compare by OEB bytes and
    /// two NaN reals are equal.
    bool operator==(const Value& other) const;

private:
    using Molecule = std::shared_ptr<const OEChem::OEMolBase>;
    std::variant<bool, std::int64_t, double, std::string, std::vector<Value>, Point3, Molecule,
                 Blob>
        data_{false};
};

} // namespace vallis::chem::annotation
