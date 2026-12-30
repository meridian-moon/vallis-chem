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
    double x = 0.0; ///< Angstroms.
    double y = 0.0; ///< Angstroms.
    double z = 0.0; ///< Angstroms.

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

    /// \brief Store a boolean.
    static Value FromBool(bool value);
    /// \brief Store an integer.
    static Value FromInt(std::int64_t value);
    /// \brief Store a real number.
    static Value FromReal(double value);
    /// \brief Store a string.
    static Value FromString(std::string value);
    /// \brief Store a list of values.
    static Value FromList(std::vector<Value> items);
    /// \brief Store a position.
    static Value FromPoint(Point3 point);
    /// \brief Store a copy of ``mol``; later changes to ``mol`` do not affect the value.
    /// \throws std::invalid_argument for a query molecule or a molecule without atoms.
    static Value FromMolecule(const OEChem::OEMolBase& mol);
    /// \brief Store binary data.
    static Value FromBlob(Blob blob);

    /// \brief The kind of data the value holds.
    ValueKind Kind() const;

    // A wrong kind throws with the message "value is <actual>, not <expected>".
    /// \name Accessors
    /// @{
    /// \brief The boolean.
    /// \throws std::invalid_argument when the value is of another kind.
    bool AsBool() const;
    /// \brief The integer.
    /// \throws std::invalid_argument when the value is of another kind.
    std::int64_t AsInt() const;
    /// \brief The real number.
    /// \throws std::invalid_argument when the value is of another kind.
    double AsReal() const;
    /// \brief The string.
    /// \throws std::invalid_argument when the value is of another kind.
    const std::string& AsString() const;
    /// \brief The list.
    /// \throws std::invalid_argument when the value is of another kind.
    const std::vector<Value>& AsList() const;
    /// \brief The position.
    /// \throws std::invalid_argument when the value is of another kind.
    Point3 AsPoint() const;
    /// \brief The binary data.
    /// \throws std::invalid_argument when the value is of another kind.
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
