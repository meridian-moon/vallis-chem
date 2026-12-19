#include "vallis/chem/annotation/value.h"

#include <oechem.h>

#include <cmath>
#include <memory>
#include <stdexcept>
#include <type_traits>

namespace vallis::chem::annotation {

namespace {

/// OEB bytes of a molecule, the form molecule equality compares.
std::string oeb_bytes(const OEChem::OEMolBase& mol) {
    OEChem::oemolostream out;
    out.SetFormat(OEChem::OEFormat::OEB);
    out.openstring();
    // OEWriteMolecule takes a mutable molecule but does not modify it. The
    // multi-conformer overload keeps every conformer in the bytes.
    auto& writable = const_cast<OEChem::OEMolBase&>(mol);
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&writable)) {
        OEChem::OEWriteMolecule(out, *mc);
    } else {
        OEChem::OEWriteMolecule(out, writable);
    }
    return out.GetString();
}

[[noreturn]] void throw_wrong_kind(ValueKind actual, ValueKind expected) {
    throw std::invalid_argument("value is " + KindName(actual) + ", not " + KindName(expected));
}

} // namespace

// NOLINTNEXTLINE(modernize-use-string-view): the interface returns std::string.
std::string KindName(ValueKind kind) {
    switch (kind) {
        case ValueKind::BOOL:
            return "bool";
        case ValueKind::INTEGER:
            return "integer";
        case ValueKind::REAL:
            return "real";
        case ValueKind::STRING:
            return "string";
        case ValueKind::LIST:
            return "list";
        case ValueKind::POINT:
            return "point";
        case ValueKind::MOLECULE:
            return "molecule";
        case ValueKind::BLOB:
            return "blob";
    }
    throw std::invalid_argument("unknown value kind");
}

Value Value::FromBool(bool value) {
    Value v;
    v.data_ = value;
    return v;
}

Value Value::FromInt(std::int64_t value) {
    Value v;
    v.data_ = value;
    return v;
}

Value Value::FromReal(double value) {
    Value v;
    v.data_ = value;
    return v;
}

Value Value::FromString(std::string value) {
    Value v;
    v.data_ = std::move(value);
    return v;
}

Value Value::FromList(std::vector<Value> items) {
    Value v;
    v.data_ = std::move(items);
    return v;
}

Value Value::FromPoint(Point3 point) {
    Value v;
    v.data_ = point;
    return v;
}

Value Value::FromMolecule(const OEChem::OEMolBase& mol) {
    // A value is a plain molecule copy; a query molecule would silently lose
    // its query semantics, so it is refused.
    if (dynamic_cast<const OEChem::OEQMolBase*>(&mol) != nullptr) {
        throw std::invalid_argument("query molecules are not supported as values");
    }
    // The molecule codec cannot read back a zero-atom molecule, so such a value
    // could not round-trip through a document.
    if (mol.NumAtoms() == 0) {
        throw std::invalid_argument("empty molecules are not supported as values");
    }
    Value v;
    // CreateCopy keeps the dynamic type, so a multi-conformer molecule keeps
    // its conformers. The unique_ptr frees the copy if the cast fails.
    std::unique_ptr<OESystem::OEBase> base(mol.CreateCopy());
    if (dynamic_cast<OEChem::OEMolBase*>(base.get()) == nullptr) {
        throw std::runtime_error("could not copy the molecule");
    }
    v.data_ = Molecule(static_cast<OEChem::OEMolBase*>(base.release()));
    return v;
}

Value Value::FromBlob(Blob blob) {
    Value v;
    v.data_ = std::move(blob);
    return v;
}

ValueKind Value::Kind() const {
    // The variant alternatives are declared in ValueKind order.
    return static_cast<ValueKind>(data_.index());
}

bool Value::AsBool() const {
    if (const auto* p = std::get_if<bool>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::BOOL);
}

std::int64_t Value::AsInt() const {
    if (const auto* p = std::get_if<std::int64_t>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::INTEGER);
}

double Value::AsReal() const {
    if (const auto* p = std::get_if<double>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::REAL);
}

const std::string& Value::AsString() const {
    if (const auto* p = std::get_if<std::string>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::STRING);
}

const std::vector<Value>& Value::AsList() const {
    if (const auto* p = std::get_if<std::vector<Value>>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::LIST);
}

Point3 Value::AsPoint() const {
    if (const auto* p = std::get_if<Point3>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::POINT);
}

const Blob& Value::AsBlob() const {
    if (const auto* p = std::get_if<Blob>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::BLOB);
}

std::shared_ptr<const OEChem::OEMolBase> Value::MoleculePtr() const {
    if (const auto* p = std::get_if<Molecule>(&data_)) return *p;
    throw_wrong_kind(Kind(), ValueKind::MOLECULE);
}

bool Value::GetMolecule(OEChem::OEMolBase& out) const {
    const Molecule mol = MoleculePtr();
    out.Clear();
    const auto* mc_src = dynamic_cast<const OEChem::OEMCMolBase*>(mol.get());
    if (auto* mc_dst = dynamic_cast<OEChem::OEMCMolBase*>(&out); mc_dst && mc_src) {
        OEChem::OECopyMol(*mc_dst, *mc_src);
    } else {
        OEChem::OECopyMol(out, *mol);
    }
    return true;
}

bool Value::operator==(const Value& other) const {
    if (data_.index() != other.data_.index()) return false;
    switch (Kind()) {
        case ValueKind::REAL: {
            const double a = std::get<double>(data_);
            const double b = std::get<double>(other.data_);
            return a == b || (std::isnan(a) && std::isnan(b));
        }
        case ValueKind::MOLECULE: {
            const auto& a = std::get<Molecule>(data_);
            const auto& b = std::get<Molecule>(other.data_);
            return a == b || oeb_bytes(*a) == oeb_bytes(*b);
        }
        default:
            return data_ == other.data_;
    }
}

} // namespace vallis::chem::annotation
