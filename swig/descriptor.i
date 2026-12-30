// swig/descriptor.i
// SWIG interface file for the vallis.chem.descriptor Python bindings
%module(package="vallis.chem") _descriptor

// C++ methods are PascalCase; Python sees them as snake_case.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

// The numpy views' StorageBuffer and the batch builds from Arrow capsules.
// Both come before %import "fingerprint.i", which includes them too: SWIG
// reads each file once, and a file first read under %import would contribute
// no code here. storage_buffer.i's %begin block must also precede Python.h.
%include "storage_buffer.i"
%include "arrow_in.i"

%{
#include "vallis/chem/descriptor.h"
#include "vallis/chem/descriptor/detail/batch_columns.h"
#include "vallis/chem/descriptor/detail/build.h"
#include "vallis/chem/fingerprint.h"
#include <oechem.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
%}

// ============================================================================
// Cross-runtime OpenEye typemaps (shared with the other vallis modules)
// ============================================================================
%include "openeye_typemaps.i"

// ============================================================================
// Library typemaps
// ============================================================================
// These come before the %import lines so their support code is emitted into
// this module. No std::vector is wrapped as a
// class: the typemaps below copy Python iterables in and return Python lists,
// so no Python object ever refers into a C++ vector's buffer.
#define SWIG_NO_EXPORT_ITERATOR_METHODS
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_shared_ptr.i"
%include "std_string_view.i"
%include "sequence_in.i"
// Before %import "fingerprint.i", which includes it too, so its support code is
// emitted here.
%include "build_in.i"
%include "common_in.i"

// Schemas are shared between rows, batches and calculators, and the sources
// are polymorphic, so Python holds both through shared pointers.
%shared_ptr(vallis::chem::descriptor::Schema)
%shared_ptr(vallis::chem::descriptor::Source)
%shared_ptr(vallis::chem::descriptor::MordredSource)
%shared_ptr(vallis::chem::descriptor::PropertySource)
%shared_ptr(vallis::chem::descriptor::RDKitSource)

// ============================================================================
// io and fingerprint types
// ============================================================================
// fingerprint.i provides the Morgan, Atom Pair and Topological Torsion option
// structs that the counted-key functions take.
%import "io.i"
%import "fingerprint.i"

// ============================================================================
// Exception handling
// ============================================================================
// std::invalid_argument (bad values, mismatched schemas) becomes ValueError;
// every other C++ exception becomes RuntimeError. Defined after the imports so
// this module does not pick up their exception handlers.
VALLIS_DEFAULT_EXCEPTION

// Descriptor computation reads only C++ data, so it runs without the GIL and
// other Python threads can compute at the same time. Each released function
// reads data no other thread can change: a molecule, a batch it takes by value
// (a copy that shares the caller's copy-on-write storage, made while the GIL is
// held, so an append on another thread copies the storage rather than write
// under the computation), or numpy buffers the package allocated and owns.
VALLIS_RELEASE_GIL(vallis::chem::descriptor::mordred)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::rdkit)
VALLIS_RELEASE_GIL(vallis_descriptor_morgan)
VALLIS_RELEASE_GIL(vallis_descriptor_atom_pair)
VALLIS_RELEASE_GIL(vallis_descriptor_topological_torsion)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::kallisto_atoms)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::kallisto_bonds)
VALLIS_RELEASE_GIL(vallis_descriptor_kallisto_sterimol)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::Source::Compute)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::MordredSource::Compute)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::PropertySource::Compute)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::RDKitSource::Compute)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::Calculator::Compute)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::column_statistics)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::covariance_matrix)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::inverse_covariance_matrix)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::detail::column_statistics_address)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::detail::covariance_matrix_address)
VALLIS_RELEASE_GIL(vallis::chem::descriptor::detail::inverse_covariance_matrix_address)

// ============================================================================
// Sequence conversion
// ============================================================================
// sequence_in.i provides the iterable-in, list-out conversions; the integer
// readers below are the ones only this module needs.
%{
namespace {

// Integers go through __index__, so numpy integers convert like Python ints;
// a float is refused rather than truncated.
bool vallis_int64_from(PyObject* item, std::int64_t& out) {
    PyObject* index = PyNumber_Index(item);
    if (!index) {
        PyErr_Clear();
        return false;
    }
    const long long value = PyLong_AsLongLong(index);
    Py_DECREF(index);
    if (value == -1 && PyErr_Occurred()) {
        return false;
    }
    out = static_cast<std::int64_t>(value);
    return true;
}

bool vallis_uint64_from(PyObject* item, unsigned long long maximum, unsigned long long& out) {
    PyObject* index = PyNumber_Index(item);
    if (!index) {
        PyErr_Clear();
        return false;
    }
    const unsigned long long value = PyLong_AsUnsignedLongLong(index);
    Py_DECREF(index);
    if (PyErr_Occurred()) {
        return false;
    }
    if (value > maximum) {
        PyErr_Format(PyExc_OverflowError, "%llu is larger than %llu", value, maximum);
        return false;
    }
    out = value;
    return true;
}

}  // namespace
%}

VALLIS_VALUE_VECTOR(std::string, "str", vallis_string_from(item, value), vallis_str(value))
VALLIS_VALUE_VECTOR(std::int64_t, "int", vallis_int64_from(item, value),
                    PyLong_FromLongLong(static_cast<long long>(value)))
VALLIS_VALUE_VECTOR(double, "float", vallis_double_from(item, value), PyFloat_FromDouble(value))

// The unsigned vectors only travel C++ to Python apart from the counts and
// column indices, whose conversion checks the range.
%{
namespace {
bool vallis_uint32_from(PyObject* item, std::uint32_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint32_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint32_t>(value);
    return true;
}

bool vallis_size_from(PyObject* item, std::size_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::size_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::size_t>(value);
    return true;
}

bool vallis_uint8_from(PyObject* item, std::uint8_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint8_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint8_t>(value);
    return true;
}

bool vallis_uint64_value_from(PyObject* item, std::uint64_t& out) {
    unsigned long long value = 0;
    if (!vallis_uint64_from(item, std::numeric_limits<std::uint64_t>::max(), value)) {
        return false;
    }
    out = static_cast<std::uint64_t>(value);
    return true;
}
}  // namespace
%}

VALLIS_VALUE_VECTOR(std::uint32_t, "int", vallis_uint32_from(item, value),
                    PyLong_FromUnsignedLongLong(value))
VALLIS_VALUE_VECTOR(std::size_t, "int", vallis_size_from(item, value), PyLong_FromSize_t(value))
VALLIS_VALUE_VECTOR(std::uint8_t, "int", vallis_uint8_from(item, value),
                    PyLong_FromUnsignedLong(value))
VALLIS_VALUE_VECTOR(std::uint64_t, "int", vallis_uint64_value_from(item, value),
                    PyLong_FromUnsignedLongLong(value))

// A vector of wrapped objects is copied in item by item.
VALLIS_OBJECT_VECTOR_IN(vallis::chem::descriptor::Definition, "Definition")
VALLIS_OBJECT_VECTOR_IN(vallis::chem::descriptor::Row, "Row")
VALLIS_OBJECT_VECTOR_IN(vallis::chem::descriptor::SourceEntry, "SourceEntry")

%typemap(out) const std::vector< vallis::chem::descriptor::Definition >& {
    $result = vallis_list_from(*$1, [](const vallis::chem::descriptor::Definition& value) {
        return SWIG_NewPointerObj(new vallis::chem::descriptor::Definition(value),
                                  $descriptor(vallis::chem::descriptor::Definition*),
                                  SWIG_POINTER_OWN);
    });
    if (!$result) {
        SWIG_fail;
    }
}

// A schema-backed row's values: a Value or None per column, in schema order.
%typemap(in) std::vector< std::optional< vallis::chem::descriptor::Value > > {
    std::vector< std::optional< vallis::chem::descriptor::Value > > items;
    if (!vallis_sequence_in($input, "$symname", $argnum, "Value or None", [&](PyObject* item) {
            if (item == Py_None) {
                items.emplace_back(std::nullopt);
                return true;
            }
            void* element = nullptr;
            if (!SWIG_IsOK(SWIG_ConvertPtr(item, &element,
                                           $descriptor(vallis::chem::descriptor::Value*), 0)) ||
                !element) {
                return false;
            }
            items.emplace_back(*static_cast<vallis::chem::descriptor::Value*>(element));
            return true;
        })) {
        SWIG_fail;
    }
    $1 = std::move(items);
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_VECTOR)
    std::vector< std::optional< vallis::chem::descriptor::Value > > {
    $1 = vallis_is_sequence_argument($input);
}

// The kallisto atom functions take an optional total charge: None or an int.
%typemap(in, fragment=SWIG_AsVal_frag(long)) std::optional<int> {
    if ($input == Py_None) {
        $1 = std::nullopt;
    } else {
        long value = 0;
        const int res = SWIG_AsVal_long($input, &value);
        if (!SWIG_IsOK(res) || value < std::numeric_limits<int>::min() ||
            value > std::numeric_limits<int>::max()) {
            SWIG_exception_fail(SWIG_TypeError, "charge must be None or an int.");
        }
        $1 = static_cast<int>(value);
    }
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_INTEGER) std::optional<int> {
    $1 = ($input == Py_None || PyLong_Check($input)) ? 1 : 0;
}

// A kallisto value: a float, or None when missing.
%typemap(out) std::optional<double> {
    if ($1.has_value()) {
        $result = PyFloat_FromDouble(*$1);
    } else {
        $result = SWIG_Py_Void();
    }
}

// ============================================================================
// Ownership
// ============================================================================
// Member variables are read by value, so a field read from a definition or a
// spec stays valid after the struct it came from is collected.
%feature("naturalvar", "1");

// These accessors return references into their owner; Python gets copies,
// because a view would dangle once Python collects the owner.
VALLIS_RETURN_COPY(
    vallis::chem::descriptor::Definition,
    vallis::chem::descriptor::Spec,
    vallis::chem::descriptor::Value)

// Value, Selection and the kallisto results are built only by their factories
// and functions. They have no default constructor, so the wrappers hold
// returned values through SwigValueWrapper.
%feature("valuewrapper") vallis::chem::descriptor::Value;
%feature("valuewrapper") vallis::chem::descriptor::Selection;
%feature("valuewrapper") vallis::chem::descriptor::AtomRow;
%feature("valuewrapper") vallis::chem::descriptor::BondRow;
%feature("valuewrapper") vallis::chem::descriptor::SourceEntry;
%nodefaultctor vallis::chem::descriptor::Value;
%nodefaultctor vallis::chem::descriptor::Selection;
%nodefaultctor vallis::chem::descriptor::AtomRow;
%nodefaultctor vallis::chem::descriptor::BondRow;
%nodefaultctor vallis::chem::descriptor::AtomBatch;
%nodefaultctor vallis::chem::descriptor::BondBatch;
%nodefaultctor vallis::chem::descriptor::Source;

// ============================================================================
// Python presentation
// ============================================================================
// oefp's Python API presented these accessors as attributes (row.schema,
// batch.size, spec.value_type), so the methods are wrapped under private
// names and the package (vallis/chem/descriptor/__init__.py) adds the
// properties, with oefp's errors for the wrong row or batch mode.
%rename(_schema_id) vallis::chem::descriptor::Schema::SchemaId;
%rename(_definitions) vallis::chem::descriptor::Schema::Definitions;
%rename(_spec) vallis::chem::descriptor::Row::Spec;
%rename(_value_type) vallis::chem::descriptor::Row::ValueType;
%rename(_size) vallis::chem::descriptor::Row::Size;
%rename(_total_count) vallis::chem::descriptor::Row::TotalCount;
%rename(_string_keys) vallis::chem::descriptor::Row::StringKeys;
%rename(_integer_keys) vallis::chem::descriptor::Row::IntegerKeys;
%rename(_float_keys) vallis::chem::descriptor::Row::FloatKeys;
%rename(_schema_ptr) vallis::chem::descriptor::Row::SchemaPtr;
%rename(_row_id) vallis::chem::descriptor::Row::RowId;
%rename(_subset) vallis::chem::descriptor::Row::Subset;
// The package's from_strings, from_integers and from_floats take oefp's
// keyword arguments and pick the counted form when counts are given.
%rename(_from_strings) vallis::chem::descriptor::Row::FromStrings;
%rename(_from_integers) vallis::chem::descriptor::Row::FromIntegers;
%rename(_from_floats) vallis::chem::descriptor::Row::FromFloats;
%rename(_from_string_counts) vallis::chem::descriptor::Row::FromStringCounts;
%rename(_from_integer_counts) vallis::chem::descriptor::Row::FromIntegerCounts;
%rename(_from_float_counts) vallis::chem::descriptor::Row::FromFloatCounts;
%rename(_spec) vallis::chem::descriptor::Batch::Spec;
%rename(_value_type) vallis::chem::descriptor::Batch::ValueType;
%rename(_size) vallis::chem::descriptor::Batch::Size;
%rename(_row_ids) vallis::chem::descriptor::Batch::RowIds;
%rename(_entry_count) vallis::chem::descriptor::Batch::EntryCount;
%rename(_string_keys) vallis::chem::descriptor::Batch::StringKeys;
%rename(_subset) vallis::chem::descriptor::Batch::Subset;
%rename(_to_numeric_matrix) vallis::chem::descriptor::Batch::ToNumericMatrix;
// The typed column copies store a placeholder for a missing value; the
// package's float_column, int_column and the rest return oefp's NaN and None.
%rename(_float_column) vallis::chem::descriptor::Batch::FloatColumn;
%rename(_int_column) vallis::chem::descriptor::Batch::IntColumn;
%rename(_bool_column) vallis::chem::descriptor::Batch::BoolColumn;
%rename(_string_column) vallis::chem::descriptor::Batch::StringColumn;
%rename(_column_validity) vallis::chem::descriptor::Batch::ColumnValidity;
%rename(_schema_ptr) vallis::chem::descriptor::Calculator::SchemaPtr;
%rename(_schema) vallis::chem::descriptor::Source::Schema;
%rename(_schema) vallis::chem::descriptor::MordredSource::Schema;
%rename(_schema) vallis::chem::descriptor::PropertySource::Schema;
%rename(_schema) vallis::chem::descriptor::RDKitSource::Schema;
%rename(_atom_count) vallis::chem::descriptor::AtomRow::AtomCount;
%rename(_atom_indices) vallis::chem::descriptor::AtomRow::AtomIndices;
%rename(_bond_count) vallis::chem::descriptor::BondRow::BondCount;
%rename(_size) vallis::chem::descriptor::AtomBatch::Size;
%rename(_atom_count) vallis::chem::descriptor::AtomBatch::AtomCount;
%rename(_size) vallis::chem::descriptor::BondBatch::Size;
%rename(_bond_count) vallis::chem::descriptor::BondBatch::BondCount;
// The statistics come back as numpy arrays and a square matrix.
%rename(_names) vallis::chem::descriptor::ColumnStatistics::names;
%rename(_mean) vallis::chem::descriptor::ColumnStatistics::mean;
%rename(_variance) vallis::chem::descriptor::ColumnStatistics::variance;
%rename(_minimum) vallis::chem::descriptor::ColumnStatistics::minimum;
%rename(_maximum) vallis::chem::descriptor::ColumnStatistics::maximum;
%rename(_present_count) vallis::chem::descriptor::ColumnStatistics::present_count;
%rename(_matrix) vallis::chem::descriptor::Covariance::matrix;
%rename(_matrix) vallis::chem::descriptor::InverseCovariance::matrix;
%rename(_values) vallis::chem::descriptor::NumericMatrix::values;
%rename(_validity) vallis::chem::descriptor::NumericMatrix::validity;
// Python exports a batch through __arrow_c_stream__ and builds one through
// from_arrow (see the Arrow section below).
%rename(_to_arrow) vallis::chem::descriptor::Batch::ToArrow;
%rename(_to_arrow) vallis::chem::descriptor::AtomBatch::ToArrow;
%rename(_to_arrow) vallis::chem::descriptor::BondBatch::ToArrow;

// The Sterimol helper below replaces the C++ form for Python: its result
// arrives as a list the package turns into a NamedTuple.
%rename(_morgan) vallis_descriptor_morgan;
%rename(_atom_pair) vallis_descriptor_atom_pair;
%rename(_topological_torsion) vallis_descriptor_topological_torsion;
%rename(_kallisto_sterimol) vallis_descriptor_kallisto_sterimol;

// ============================================================================
// Python helpers
// ============================================================================
// The %extend methods below are emitted where their class is declared, so
// the helpers they call come first.
%{
namespace {

PyObject* vallis_value_object(const vallis::chem::descriptor::Value& value) {
    using vallis::chem::descriptor::ValueKind;
    switch (value.Kind()) {
    case ValueKind::BOOL:
        return PyBool_FromLong(value.AsBool() ? 1 : 0);
    case ValueKind::INT:
        return PyLong_FromLongLong(static_cast<long long>(value.AsInt()));
    case ValueKind::FLOAT:
        return PyFloat_FromDouble(value.AsFloat());
    case ValueKind::STRING:
        return vallis_str(value.AsString());
    default:
        PyErr_SetString(PyExc_TypeError, "Descriptor value is not a bool, int, float or string.");
        return nullptr;
    }
}

std::size_t vallis_kallisto_count(const vallis::chem::descriptor::AtomRow& row) {
    return row.AtomCount();
}

std::size_t vallis_kallisto_count(const vallis::chem::descriptor::BondRow& row) {
    return row.BondCount();
}

}  // namespace
%}

// ============================================================================
// Wrapped API
// ============================================================================
// The declarations below are the Python surface, written out rather than
// %include-d from the headers. The headers also declare what Python must not
// reach (raw pointers and storage addresses, ComputeContext and ColumnRequest
// overloads, vector and matrix values, the kallisto source classes and detail
// kernels, FromArrow, which takes an rvalue stream), and listing the wrapped members is shorter than
// ignoring the rest. The generated wrappers call the real declarations, so a
// signature that drifts from its header fails to compile.
namespace vallis {
namespace chem {
namespace descriptor {

typedef std::uint32_t Prerequisites;

enum class ValueKind {
    BOOL,
    INT,
    FLOAT,
    STRING,
    FLOAT_VECTOR,
    INT_VECTOR,
    FLOAT_MATRIX,
    INT_MATRIX,
    COUNTED_STRING_KEYS,
    COUNTED_INTEGER_KEYS,
    COUNTED_FLOAT_KEYS,
    DENSE_BINARY_FINGERPRINT,
    SPARSE_BINARY_FINGERPRINT,
    DENSE_COUNT_FINGERPRINT,
    SPARSE_COUNT_FINGERPRINT,
};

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

Prerequisites missing_prerequisites(Prerequisites required, Prerequisites available);
bool prerequisites_satisfied(Prerequisites required, Prerequisites available);

/// \brief One descriptor column: its name, value kind and metadata.
struct Definition {
    /// Column name, unique within a schema.
    std::string name;
    /// Kind of value the column holds, one of the ``ValueKind_*`` constants.
    vallis::chem::descriptor::ValueKind value_kind;
    /// Group the column belongs to, which ``Selection.group`` selects.
    std::string group;
    /// Name of the source that defines the column.
    std::string source_name;
    /// Type of that source.
    std::string source_type;
    /// Version of that source.
    std::string source_version;
    /// Parameters the values depend on, as text.
    std::string parameters;
    /// Units of the values; empty when none are given.
    std::string units;
    /// What the column measures.
    std::string description;
    /// ``PREREQUISITE_*`` bits that a molecule must satisfy.
    ///
    /// A value whose prerequisites a molecule lacks stays missing: no
    /// coordinates are generated for it.
    vallis::chem::descriptor::Prerequisites prerequisites;
    /// Identity shared by columns that run the same computation.
    ///
    /// A calculator keeps the first of the columns that share a non-empty
    /// identity. A column with an empty one is never treated as a duplicate.
    std::string canonical_id;
};

/// \brief An ordered, immutable list of column definitions.
///
/// Column names are not empty and are unique. ``schema_id`` is a hash over
/// every field of every definition, so two schemas with the same id describe
/// the same columns.
class Schema {
public:
    explicit Schema(std::vector<vallis::chem::descriptor::Definition> definitions);
    /// \brief Return the number of columns.
    std::size_t Size() const;
    const std::string& SchemaId() const;
    /// \brief Return one definition by its position (a copy).
    ///
    /// \param index Column position.
    /// \throws RuntimeError: When the index is out of range.
    const vallis::chem::descriptor::Definition& Definition(std::size_t index) const;
    /// \brief Return the position of a column.
    ///
    /// \param name Column name.
    /// \throws RuntimeError: When the schema has no such column.
    std::size_t IndexOf(const std::string& name) const;
    /// \brief Return whether the schema has a column of this name.
    ///
    /// \param name Column name.
    bool Contains(const std::string& name) const;
    /// \brief Return the positions of a group's columns.
    ///
    /// \param group Group name.
    /// \returns The positions in schema order; empty for an unknown group.
    std::vector<std::size_t> IndicesForGroup(const std::string& group) const;
    /// \brief Return a schema of the named columns.
    ///
    /// \param names Column names, in the order the new schema should have.
    /// \returns A new schema.
    /// \throws RuntimeError: When a name is not in the schema.
    std::shared_ptr<const vallis::chem::descriptor::Schema>
    Project(const std::vector<std::string>& names) const;
    const std::vector<vallis::chem::descriptor::Definition>& Definitions() const;
};

/// \brief Collects definitions one at a time and builds a schema from them.
class SchemaBuilder {
public:
    /// \brief Add one column definition.
    ///
    /// \param definition The definition to add after those already added.
    void Add(vallis::chem::descriptor::Definition definition);
    /// \brief Return a new schema of the definitions added so far.
    ///
    /// \throws ValueError: When a name is empty or used twice.
    std::shared_ptr<const vallis::chem::descriptor::Schema> Build() const;
};

/// \brief One typed descriptor value: a bool, int, float or string.
///
/// A value is made by the factory for its kind. The missing values of a row
/// are not values of this class: they have no value at all.
class Value {
public:
    /// \brief Make a bool value.
    static vallis::chem::descriptor::Value Bool(bool value);
    /// \brief Make an int value.
    static vallis::chem::descriptor::Value Int(std::int64_t value);
    /// \brief Make a float value.
    static vallis::chem::descriptor::Value Float(double value);
    /// \brief Make a string value.
    static vallis::chem::descriptor::Value String(std::string value);
    /// \brief Return the value's kind, one of the ``ValueKind_*`` constants.
    vallis::chem::descriptor::ValueKind Kind() const;
    /// \brief Return a bool value.
    ///
    /// \throws ValueError: When the value is of another kind.
    bool AsBool() const;
    /// \brief Return an int value.
    ///
    /// \throws ValueError: When the value is of another kind.
    std::int64_t AsInt() const;
    /// \brief Return a float value.
    ///
    /// \throws ValueError: When the value is of another kind.
    double AsFloat() const;
    /// \brief Return a string value.
    ///
    /// \throws ValueError: When the value is of another kind.
    const std::string& AsString() const;
};

/// \brief Chooses columns of a schema by name, by group or by position.
class Selection {
public:
    /// \brief Select columns by name.
    ///
    /// \param names Column names, in the order the result should have.
    static vallis::chem::descriptor::Selection Names(std::vector<std::string> names);
    /// \brief Select every column of a group.
    ///
    /// \param group Group name.
    static vallis::chem::descriptor::Selection Group(std::string group);
    /// \brief Select columns by position.
    ///
    /// \param indices Column positions, in the order the result should have.
    static vallis::chem::descriptor::Selection Indices(std::vector<std::size_t> indices);
    /// \brief Return the positions this selection names in a schema.
    ///
    /// \param schema The schema to look the columns up in.
    /// \returns Column positions; empty for a group the schema does not have.
    /// \throws RuntimeError: When a name is not in the schema or a position is
    ///     out of range.
    std::vector<std::size_t> Resolve(const vallis::chem::descriptor::Schema& schema) const;
};

/// \brief Metadata of a counted-key row or batch: what its keys are and where they come from.
struct Spec {
    /// Type of the keys, one of the ``ValueType_*`` constants.
    vallis::chem::descriptor::ValueType value_type;
    /// Name of the source that made the keys.
    std::string source_name;
    /// Type of that source.
    std::string source_type;
    /// Version of that source.
    std::string source_version;
    /// Parameters the keys depend on, as text.
    std::string parameters;
};

/// \brief The descriptors of one molecule.
///
/// A schema-backed row holds one value per column of its schema, any of which
/// may be missing. A counted-key row, which ``morgan``, ``atom_pair`` and
/// ``topological_torsion`` return, holds sorted keys with a count for each,
/// and a ``Spec`` in place of a schema. The properties of one form raise
/// ``TypeError`` on the other, except ``row_id``, which is empty on a
/// counted-key row. There ``has`` returns ``False``, and ``value``, ``bool``,
/// ``int``, ``float`` and ``string`` raise ``ValueError``.
class Row {
public:
    Row(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
        std::vector<std::optional<vallis::chem::descriptor::Value>> values,
        std::string row_id = "");

    static vallis::chem::descriptor::Row FromStrings(vallis::chem::descriptor::Spec spec,
                                                     const std::vector<std::string>& keys);
    static vallis::chem::descriptor::Row FromIntegers(vallis::chem::descriptor::Spec spec,
                                                      const std::vector<std::int64_t>& keys);
    static vallis::chem::descriptor::Row FromFloats(vallis::chem::descriptor::Spec spec,
                                                    const std::vector<double>& keys);
    static vallis::chem::descriptor::Row
    FromStringCounts(vallis::chem::descriptor::Spec spec, const std::vector<std::string>& keys,
                     const std::vector<std::uint32_t>& counts);
    static vallis::chem::descriptor::Row
    FromIntegerCounts(vallis::chem::descriptor::Spec spec, const std::vector<std::int64_t>& keys,
                      const std::vector<std::uint32_t>& counts);
    static vallis::chem::descriptor::Row
    FromFloatCounts(vallis::chem::descriptor::Spec spec, const std::vector<double>& keys,
                    const std::vector<std::uint32_t>& counts);

    const vallis::chem::descriptor::Spec& Spec() const;
    vallis::chem::descriptor::ValueType ValueType() const;
    std::size_t Size() const;
    std::uint64_t TotalCount() const;
    const std::vector<std::string>& StringKeys() const;
    const std::vector<std::int64_t>& IntegerKeys() const;
    const std::vector<double>& FloatKeys() const;

    std::shared_ptr<const vallis::chem::descriptor::Schema> SchemaPtr() const;
    const std::string& RowId() const;
    /// \brief Return whether a column has a value.
    ///
    /// ``False`` for a column that the row does not have.
    bool Has(const std::string& name) const;
    bool Has(std::size_t index) const;
    /// \brief Return one value as a typed ``Value``.
    ///
    /// ``row[name]`` returns the plain Python value, or ``None`` when it is missing.
    ///
    /// \throws ValueError: When the value is missing or the row has no schema.
    /// \throws RuntimeError: When the schema has no column of this name.
    const vallis::chem::descriptor::Value& Value(const std::string& name) const;
    const vallis::chem::descriptor::Value& Value(std::size_t index) const;
    /// \brief Return the value of a bool column.
    ///
    /// \throws ValueError: When the value is missing or of another kind.
    /// \throws RuntimeError: When the schema has no column of this name.
    bool Bool(const std::string& name) const;
    /// \brief Return the value of an int column.
    ///
    /// \throws ValueError: When the value is missing or of another kind.
    /// \throws RuntimeError: When the schema has no column of this name.
    std::int64_t Int(const std::string& name) const;
    /// \brief Return the value of a float column.
    ///
    /// \throws ValueError: When the value is missing or of another kind.
    /// \throws RuntimeError: When the schema has no column of this name.
    double Float(const std::string& name) const;
    /// \brief Return the value of a string column.
    ///
    /// \throws ValueError: When the value is missing or of another kind.
    /// \throws RuntimeError: When the schema has no column of this name.
    const std::string& String(const std::string& name) const;
    vallis::chem::descriptor::Row Subset(const std::vector<std::string>& names) const;
    vallis::chem::descriptor::Row Subset(const vallis::chem::descriptor::Selection& selection) const;
};

/// \brief Fills a row of a schema one value at a time.
///
/// A column that is never set stays missing.
class RowBuilder {
public:
    /// \param schema The schema of the row.
    /// \param available_prerequisites ``PREREQUISITE_*`` bits the molecule
    ///     satisfies. All are taken as satisfied by default.
    /// \throws ValueError: When the schema is ``None``.
    explicit RowBuilder(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
                        vallis::chem::descriptor::Prerequisites available_prerequisites =
                            vallis::chem::descriptor::PREREQUISITE_ALL);
    /// \brief Set one column, given by name or position.
    ///
    /// A value whose column needs a prerequisite that is not available is
    /// ignored, so the column stays missing.
    ///
    /// \throws ValueError: When the value's kind is not the column's.
    /// \throws RuntimeError: When the schema has no such column.
    void Set(const std::string& name, vallis::chem::descriptor::Value value);
    void Set(std::size_t index, vallis::chem::descriptor::Value value);
    /// \brief Return the ``PREREQUISITE_*`` bits the builder was given.
    vallis::chem::descriptor::Prerequisites AvailablePrerequisites() const;
    /// \brief Return a row of the values set so far.
    ///
    /// \param row_id Optional identifier of the row.
    vallis::chem::descriptor::Row Build(std::string row_id = "") const;
};

/// \brief The names and extents of a numeric matrix.
///
/// ``Batch.to_numeric_matrix`` returns the values and the validity mask of a
/// batch's columns as numpy arrays.
struct NumericMatrix {
    std::vector<double> values;
    std::vector<std::uint8_t> validity;
    /// Column names, in column order.
    std::vector<std::string> names;
    /// Number of rows.
    std::size_t rows;
    /// Number of columns.
    std::size_t columns;
};

/// \brief The descriptors of many molecules, one row each.
///
/// A schema-backed batch stores one typed column per definition. A
/// counted-key batch stores the keys and counts of all its rows one after
/// another, with ``offsets`` marking where each row starts.
///
/// The properties and methods of one form raise ``TypeError`` on the other,
/// with these exceptions. On a counted-key batch ``column_names`` is empty, and
/// an Arrow export raises ``ValueError``. On a schema-backed batch
/// ``row_offset`` and ``row_entry_count`` raise ``ValueError``.
///
/// A numpy view or an Arrow export keeps the rows it was made from when the
/// batch grows.
class Batch {
public:
    static vallis::chem::descriptor::Batch
    FromDescriptorSets(const std::vector<vallis::chem::descriptor::Row>& descriptors);
    static vallis::chem::descriptor::Batch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    /// \brief Append one row, with an optional title and record index.
    ///
    /// Without them the title is empty and the record index is the row's
    /// position.
    ///
    /// \throws ValueError: When the row does not have the batch's schema or spec.
    void Append(const vallis::chem::descriptor::Row& descriptors);
    void Append(const vallis::chem::descriptor::Row& descriptors, std::string_view title,
                std::uint64_t record_index);
    /// \brief Return each row's title, in row order.
    ///
    /// A batch built from molecules holds their titles. A row added without a
    /// title has an empty one.
    std::vector<std::string> Titles() const;
    /// \brief Return each row's record index, in row order.
    ///
    /// It is the position of the row's record in the input, so a record that was
    /// skipped leaves a gap.
    const std::vector<std::uint64_t>& RecordIndices() const;
    const vallis::chem::descriptor::Spec& Spec() const;
    vallis::chem::descriptor::ValueType ValueType() const;
    std::size_t Size() const;
    const std::vector<std::string>& RowIds() const;
    std::vector<double> FloatColumn(const std::string& name) const;
    std::vector<std::int64_t> IntColumn(const std::string& name) const;
    std::vector<std::uint8_t> BoolColumn(const std::string& name) const;
    std::vector<std::string> StringColumn(const std::string& name) const;
    std::vector<std::uint8_t> ColumnValidity(const std::string& name) const;
    vallis::chem::descriptor::Batch Subset(const vallis::chem::descriptor::Selection& selection) const;
    vallis::chem::descriptor::NumericMatrix
    ToNumericMatrix(const vallis::chem::descriptor::Selection& selection) const;
    std::size_t EntryCount() const;
    /// \brief Return where a row's keys start in a counted-key batch.
    ///
    /// \param row Row position; the number of rows gives the end of the last row.
    /// \throws ValueError: When the batch has a schema.
    /// \throws RuntimeError: When the row is out of range.
    std::uint64_t RowOffset(std::size_t row) const;
    /// \brief Return the number of keys in one row of a counted-key batch.
    ///
    /// \param row Row position.
    /// \throws ValueError: When the batch has a schema.
    /// \throws RuntimeError: When the row is out of range.
    std::size_t RowEntryCount(std::size_t row) const;
    const std::vector<std::string>& StringKeys() const;
    vallis::chem::io::ArrowStream ToArrow() const;
};

/// \brief Computes the descriptors of one family for a molecule.
///
/// This is the base class of the sources that a ``Calculator`` combines. It
/// is not created or subclassed in Python.
class Source {
public:
    virtual ~Source();
    virtual std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const = 0;
    /// \brief Compute the descriptors of one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns A row with the source's schema.
    virtual vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const = 0;
};

/// \brief Computes descriptors compatible with Mordred 1.2.0.
///
/// Its schema lists every Mordred descriptor. The families that are not
/// implemented here stay missing.
class MordredSource : public vallis::chem::descriptor::Source {
public:
    MordredSource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    /// \brief Compute the descriptors of one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns A row with the source's schema.
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

/// \brief Computes molecular properties with OpenEye.
///
/// Seven of its eleven columns run the same computation as a Mordred column
/// and share its ``canonical_id``, so a calculator given both keeps only the
/// first. The other four have no counterpart.
class PropertySource : public vallis::chem::descriptor::Source {
public:
    PropertySource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    /// \brief Compute the descriptors of one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns A row with the source's schema.
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

/// \brief Computes 213 of RDKit's 2D descriptors with OpenEye.
///
/// RDKit itself is not used. The values agree with RDKit's within a tolerance
/// that depends on the descriptor.
class RDKitSource : public vallis::chem::descriptor::Source {
public:
    RDKitSource();
    std::shared_ptr<const vallis::chem::descriptor::Schema> Schema() const;
    /// \brief Compute the descriptors of one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns A row with the source's schema.
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

/// \brief A source for a calculator, with an optional choice of its columns.
///
/// \code
/// SourceEntry(source)
/// SourceEntry(source, selection)
/// \endcode
///
/// A selection is applied before duplicate columns are removed.
struct SourceEntry {
    SourceEntry(std::shared_ptr<const vallis::chem::descriptor::Source> source);
    SourceEntry(std::shared_ptr<const vallis::chem::descriptor::Source> source,
                vallis::chem::descriptor::Selection selection);
};

/// \brief Combines several sources into one schema and computes their rows.
///
/// A column that shares its ``canonical_id`` with an earlier column is left
/// out, so the order of the sources decides which one is kept.
class Calculator {
public:
    explicit Calculator(const std::vector<vallis::chem::descriptor::SourceEntry>& entries);
    std::shared_ptr<const vallis::chem::descriptor::Schema> SchemaPtr() const;
    /// \brief Compute the merged descriptors of one molecule.
    ///
    /// \param mol Molecule to describe.
    /// \returns A row with the calculator's schema.
    vallis::chem::descriptor::Row Compute(const OEChem::OEMolBase& mol) const;
};

/// \brief Return the schema of the Mordred 1.2.0 descriptors, in Mordred's order.
std::shared_ptr<const vallis::chem::descriptor::Schema> mordred_schema();
/// \brief Compute Mordred-compatible descriptors for one molecule.
///
/// A descriptor stays missing when its family is not implemented here, or when
/// it needs 3D coordinates that the molecule does not have. No coordinates are
/// generated.
///
/// \param mol Molecule to describe.
/// \returns A row with ``mordred_schema()``.
vallis::chem::descriptor::Row mordred(const OEChem::OEMolBase& mol);
/// \brief Return the schema of the 213 RDKit 2D descriptors, in RDKit's order.
///
/// RDKit's ``SMR_VSA8``, ``SlogP_VSA9``, ``EState_VSA11`` and ``SPS`` are left out.
std::shared_ptr<const vallis::chem::descriptor::Schema> rdkit_schema();
/// \brief Compute RDKit-compatible 2D descriptors for one molecule.
///
/// \param mol Molecule to describe.
/// \returns A row with ``rdkit_schema()``.
vallis::chem::descriptor::Row rdkit(const OEChem::OEMolBase& mol);

/// \brief The kallisto values of one molecule, one entry per atom.
///
/// It is empty for a molecule that kallisto cannot describe. A column is read
/// as ``row[name]`` or as an attribute.
class AtomRow {
public:
    static vallis::chem::descriptor::AtomRow
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    std::size_t AtomCount() const;
    const std::vector<std::uint32_t>& AtomIndices() const;
    /// \brief Return one value, by atom position and column name or position.
    ///
    /// The position counts entries from 0; it is not an OpenEye index.
    ///
    /// \returns The value, or ``None`` when it is missing.
    /// \throws RuntimeError: When either position is out of range, or there is
    ///     no such column.
    std::optional<double> Value(std::size_t atom, const std::string& name) const;
    std::optional<double> Value(std::size_t atom, std::size_t column) const;
};

/// \brief The kallisto values of one molecule, one entry per directed bond.
///
/// It is empty for a molecule that kallisto cannot describe. A column is read
/// as ``row[name]`` or as an attribute.
class BondRow {
public:
    static vallis::chem::descriptor::BondRow
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    std::size_t BondCount() const;
    /// \brief Return one value, by bond position and column name or position.
    ///
    /// The position counts entries from 0; it is not an OpenEye index.
    ///
    /// \returns The value, or ``None`` when it is missing.
    /// \throws RuntimeError: When either position is out of range, or there is
    ///     no such column.
    std::optional<double> Value(std::size_t bond, const std::string& name) const;
    std::optional<double> Value(std::size_t bond, std::size_t column) const;
};

/// \brief The kallisto values of many molecules, one segment each.
///
/// The columns hold the values of all molecules one after another. A molecule
/// that kallisto cannot describe has an empty segment.
class AtomBatch {
public:
    static vallis::chem::descriptor::AtomBatch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    /// \brief Append one molecule's values, with an optional title and record index.
    ///
    /// Without them the title is empty and the record index is the molecule's
    /// position.
    ///
    /// \throws ValueError: When the row does not have the batch's schema.
    void Append(const vallis::chem::descriptor::AtomRow& set);
    void Append(const vallis::chem::descriptor::AtomRow& set, std::string_view title,
                std::uint64_t record_index);
    /// \brief Return each molecule's title, in molecule order.
    std::vector<std::string> Titles() const;
    /// \brief Return each molecule's record index, in molecule order.
    ///
    /// It is the position of the molecule's record in the input, so a record that
    /// was skipped leaves a gap.
    const std::vector<std::uint64_t>& RecordIndices() const;
    std::size_t Size() const;
    std::size_t AtomCount() const;
    /// \brief Return the number of atoms in one molecule's segment.
    ///
    /// \param molecule Molecule position.
    /// \throws RuntimeError: When the position is out of range.
    std::size_t SegmentAtomCount(std::size_t molecule) const;
    vallis::chem::io::ArrowStream ToArrow() const;
};

/// \brief The kallisto values of many molecules, one segment each.
///
/// The columns hold the values of all molecules one after another. A molecule
/// that kallisto cannot describe has an empty segment.
class BondBatch {
public:
    static vallis::chem::descriptor::BondBatch
    Empty(std::shared_ptr<const vallis::chem::descriptor::Schema> schema);
    /// \brief Append one molecule's values, with an optional title and record index.
    ///
    /// Without them the title is empty and the record index is the molecule's
    /// position.
    ///
    /// \throws ValueError: When the row does not have the batch's schema.
    void Append(const vallis::chem::descriptor::BondRow& set);
    void Append(const vallis::chem::descriptor::BondRow& set, std::string_view title,
                std::uint64_t record_index);
    /// \brief Return each molecule's title, in molecule order.
    std::vector<std::string> Titles() const;
    /// \brief Return each molecule's record index, in molecule order.
    ///
    /// It is the position of the molecule's record in the input, so a record that
    /// was skipped leaves a gap.
    const std::vector<std::uint64_t>& RecordIndices() const;
    std::size_t Size() const;
    std::size_t BondCount() const;
    /// \brief Return the number of bonds in one molecule's segment.
    ///
    /// \param molecule Molecule position.
    /// \throws RuntimeError: When the position is out of range.
    std::size_t SegmentBondCount(std::size_t molecule) const;
    vallis::chem::io::ArrowStream ToArrow() const;
};

/// \brief Return the schema of the kallisto atom descriptors.
///
/// The columns are ``cn_erf``, ``cn_cov`` and ``cn_exp`` (coordination
/// numbers), ``prox`` (proximity shell), ``eeq`` (atomic charge), ``alp``
/// (polarizability), and ``vdw_rahm`` and ``vdw_truhlar`` (van der Waals radii).
std::shared_ptr<const vallis::chem::descriptor::Schema> kallisto_atom_schema();
/// \brief Return the schema of the kallisto bond descriptors.
///
/// The columns are ``sterimol_L``, ``sterimol_B1`` and ``sterimol_B5``, in Bohr.
std::shared_ptr<const vallis::chem::descriptor::Schema> kallisto_bond_schema();
vallis::chem::descriptor::AtomRow kallisto_atoms(const OEChem::OEMolBase& mol,
                                                 std::optional<int> charge);
/// \brief Compute kallisto bond descriptors for a 3D molecule.
///
/// Every bond that is not in a ring gives two entries, one per direction. The
/// molecule needs 3D coordinates and atoms with Z <= 86; otherwise the result
/// is empty.
///
/// \param mol Molecule to describe.
/// \returns The Sterimol parameters of each directed bond.
vallis::chem::descriptor::BondRow kallisto_bonds(const OEChem::OEMolBase& mol);

/// \brief Summary statistics of numeric columns, over the present values of each.
///
/// A column without present values has a NaN mean, minimum and maximum. One
/// with fewer than two has a NaN variance.
struct ColumnStatistics {
    std::vector<std::string> names;
    std::vector<double> mean;
    std::vector<double> variance;
    std::vector<double> minimum;
    std::vector<double> maximum;
    std::vector<std::uint64_t> present_count;
};

/// \brief Sample covariance of numeric columns, over the rows that have every value.
struct Covariance {
    std::vector<double> matrix;
    /// Number of complete rows used.
    std::uint64_t row_count;
};

/// \brief Moore-Penrose pseudo-inverse of the covariance of numeric columns.
struct InverseCovariance {
    std::vector<double> matrix;
    /// Number of complete rows used.
    std::uint64_t row_count;
    /// Number of eigenvalues kept.
    std::size_t rank;
};

// These run without the GIL, so the batch is taken by value: the copy shares
// the caller's storage, and an append on another thread copies it rather than
// write under the computation.
vallis::chem::descriptor::ColumnStatistics
column_statistics(vallis::chem::descriptor::Batch batch,
                  const vallis::chem::descriptor::Selection& columns);
vallis::chem::descriptor::Covariance
covariance_matrix(vallis::chem::descriptor::Batch batch,
                  const vallis::chem::descriptor::Selection& columns);
vallis::chem::descriptor::InverseCovariance
inverse_covariance_matrix(vallis::chem::descriptor::Batch batch,
                          const vallis::chem::descriptor::Selection& columns,
                          double rcond = 0.0);

// The address forms take caller-pinned NumPy buffers (see statistics.h for
// the contract); the package passes them the arrays of to_numeric_matrix.
namespace detail {
vallis::chem::descriptor::ColumnStatistics
column_statistics_address(std::uint64_t values_address, std::uint64_t validity_address,
                          std::size_t rows, std::size_t columns);
vallis::chem::descriptor::Covariance
covariance_matrix_address(std::uint64_t values_address, std::uint64_t validity_address,
                          std::size_t rows, std::size_t columns);
vallis::chem::descriptor::InverseCovariance
inverse_covariance_matrix_address(std::uint64_t values_address, std::uint64_t validity_address,
                                  std::size_t rows, std::size_t columns, double rcond = 0.0);
}  // namespace detail

}  // namespace descriptor
}  // namespace chem
}  // namespace vallis

%constant unsigned int PREREQUISITE_NONE = vallis::chem::descriptor::PREREQUISITE_NONE;
%constant unsigned int PREREQUISITE_GRAPH = vallis::chem::descriptor::PREREQUISITE_GRAPH;
%constant unsigned int PREREQUISITE_COORDINATES_2D = vallis::chem::descriptor::PREREQUISITE_COORDINATES_2D;
%constant unsigned int PREREQUISITE_COORDINATES_3D = vallis::chem::descriptor::PREREQUISITE_COORDINATES_3D;
%constant unsigned int PREREQUISITE_ALL = vallis::chem::descriptor::PREREQUISITE_ALL;
%constant unsigned int ATOM_PAIR_PREREQUISITES = vallis::chem::descriptor::ATOM_PAIR_PREREQUISITES;
%constant unsigned int TOPOLOGICAL_TORSION_PREREQUISITES = vallis::chem::descriptor::TOPOLOGICAL_TORSION_PREREQUISITES;

%{
namespace {

// The C++ counted-key functions return a schema-backed row with one counted
// column, which the Row accessors also read as counted keys. oefp's Python
// functions returned the legacy form, which Batch.from_descriptors and the
// similarity functions take, so Python gets that form.
vallis::chem::descriptor::Row vallis_legacy_counted_row(const vallis::chem::descriptor::Row& row) {
    using vallis::chem::descriptor::Row;
    switch (row.ValueType()) {
    case vallis::chem::descriptor::ValueType::STRING:
        return Row::FromStringCounts(row.Spec(), row.StringKeys(), row.Counts());
    case vallis::chem::descriptor::ValueType::INTEGER:
        return Row::FromIntegerCounts(row.Spec(), row.IntegerKeys(), row.Counts());
    case vallis::chem::descriptor::ValueType::FLOAT:
        break;
    }
    throw std::invalid_argument("Counted descriptor row does not hold string or integer keys.");
}

}  // namespace
%}

%inline %{
vallis::chem::descriptor::Row
vallis_descriptor_morgan(const OEChem::OEMolBase& mol,
                         const vallis::chem::fingerprint::MorganOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::morgan(mol, options));
}

vallis::chem::descriptor::Row
vallis_descriptor_atom_pair(const OEChem::OEMolBase& mol,
                            const vallis::chem::fingerprint::AtomPairOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::atom_pair(mol, options));
}

vallis::chem::descriptor::Row vallis_descriptor_topological_torsion(
    const OEChem::OEMolBase& mol,
    const vallis::chem::fingerprint::TopologicalTorsionOptions& options) {
    return vallis_legacy_counted_row(vallis::chem::descriptor::topological_torsion(mol, options));
}

// Returns [L, B1, B5] for positional atom indices, or an empty list when the
// C++ returns no result.
std::vector<double> vallis_descriptor_kallisto_sterimol(const OEChem::OEMolBase& mol,
                                                        std::size_t origin, std::size_t partner) {
    const auto result = vallis::chem::descriptor::kallisto_sterimol(mol, origin, partner);
    if (!result) {
        return {};
    }
    return {result->l, result->b1, result->b5};
}
%}

// ============================================================================
// Batch builds from readers and iterables
// ============================================================================
// Calculator.calculate_batch, kallisto_atom_batch and kallisto_bond_batch call
// these with the source vallis/chem/_build.py prepares: a producer capsule for an
// io Reader, or the iterable itself. They replace the C++ molecule-vector
// overloads for Python, which have no on_error choice. Python reaches the
// kallisto sources only through these functions, as oefp's batch functions did.
VALLIS_BUILD_EXCEPTION(vallis::chem::descriptor::Calculator::_calculate_from_source)
VALLIS_BUILD_EXCEPTION(_kallisto_atom_batch_from_source)
VALLIS_BUILD_EXCEPTION(_kallisto_bond_batch_from_source)

%extend vallis::chem::descriptor::Calculator {
    vallis::chem::descriptor::Batch _calculate_from_source(PyObject* source, std::size_t threads,
                                                           std::size_t chunk_size,
                                                           bool raise_errors) const {
        return vallis_build_from_source(
            source, threads, chunk_size, raise_errors,
            [$self](auto& producer, const auto& options, const auto& checkpoint) {
                return vallis::chem::descriptor::detail::calculate_from_producer(
                    *$self, producer, options, checkpoint);
            });
    }
}

%inline %{
vallis::chem::descriptor::AtomBatch
_kallisto_atom_batch_from_source(PyObject* source, std::optional<int> charge,
                                 std::size_t threads, std::size_t chunk_size, bool raise_errors) {
    const vallis::chem::descriptor::KallistoAtomSource kallisto(charge);
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&kallisto](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::descriptor::detail::kallisto_atoms_from_producer(
                kallisto, producer, options, checkpoint);
        });
}

vallis::chem::descriptor::BondBatch
_kallisto_bond_batch_from_source(PyObject* source, std::size_t threads, std::size_t chunk_size,
                                 bool raise_errors) {
    const vallis::chem::descriptor::KallistoBondSource kallisto;
    return vallis_build_from_source(
        source, threads, chunk_size, raise_errors,
        [&kallisto](auto& producer, const auto& options, const auto& checkpoint) {
            return vallis::chem::descriptor::detail::kallisto_bonds_from_producer(
                kallisto, producer, options, checkpoint);
        });
}
%}

%extend vallis::chem::descriptor::Definition {
    bool _equals(const vallis::chem::descriptor::Definition& other) const {
        return $self->name == other.name && $self->value_kind == other.value_kind &&
               $self->group == other.group && $self->source_name == other.source_name &&
               $self->source_type == other.source_type &&
               $self->source_version == other.source_version &&
               $self->parameters == other.parameters && $self->units == other.units &&
               $self->description == other.description &&
               $self->prerequisites == other.prerequisites &&
               $self->canonical_id == other.canonical_id;
    }
}

%extend vallis::chem::descriptor::Spec {
    bool _equals(const vallis::chem::descriptor::Spec& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Value {
    bool _equals(const vallis::chem::descriptor::Value& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Row {
    // One schema-backed value as a Python object: None when missing, else a
    // bool, int, float or str. An unknown name raises KeyError, as oefp did.
    PyObject* _value_object(const std::string& name) const {
        const auto schema = $self->SchemaPtr();
        if (!schema) {
            PyErr_SetString(PyExc_TypeError,
                            "Legacy descriptor sets do not support named value access.");
            return nullptr;
        }
        if (!schema->Contains(name)) {
            PyObject* key = vallis_str(name);
            if (key) {
                PyErr_SetObject(PyExc_KeyError, key);
                Py_DECREF(key);
            }
            return nullptr;
        }
        const std::size_t index = schema->IndexOf(name);
        if (!$self->Has(index)) {
            return SWIG_Py_Void();
        }
        return vallis_value_object($self->Value(index));
    }

    bool _equals(const vallis::chem::descriptor::Row& other) const {
        return *$self == other;
    }
}

%extend vallis::chem::descriptor::Batch {
    // Builds a schema-backed batch from rows of that schema.
    Batch(std::shared_ptr<const vallis::chem::descriptor::Schema> schema,
          const std::vector<vallis::chem::descriptor::Row>& rows) {
        auto batch = vallis::chem::descriptor::Batch::Empty(std::move(schema));
        for (const auto& row : rows) {
            batch.Append(row);
        }
        return new vallis::chem::descriptor::Batch(std::move(batch));
    }

    bool _is_schema_backed() const {
        try {
            (void)$self->Schema();
            return true;
        } catch (const std::invalid_argument&) {
            return false;
        }
    }

    // A copy of the batch's schema; the batch keeps no shared pointer Python
    // could share.
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }

    // One schema-backed column as Python objects, with None for missing
    // values: the typed copies store a placeholder there.
    PyObject* _column_values(const std::string& name) const {
        using vallis::chem::descriptor::ValueKind;
        const auto& schema = $self->Schema();
        const auto kind = schema.Definition(schema.IndexOf(name)).value_kind;
        const auto validity = $self->ColumnValidity(name);
        auto present = [&](std::size_t row) { return validity[row] != 0; };
        PyObject* list = nullptr;
        switch (kind) {
        case ValueKind::BOOL: {
            const auto values = $self->BoolColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](std::uint8_t value) {
                return present(row++) ? PyBool_FromLong(value ? 1 : 0) : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::INT: {
            const auto values = $self->IntColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](std::int64_t value) {
                return present(row++) ? PyLong_FromLongLong(static_cast<long long>(value))
                                      : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::FLOAT: {
            const auto values = $self->FloatColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](double value) {
                return present(row++) ? PyFloat_FromDouble(value) : SWIG_Py_Void();
            });
            break;
        }
        case ValueKind::STRING: {
            const auto values = $self->StringColumn(name);
            std::size_t row = 0;
            list = vallis_list_from(values, [&](const std::string& value) {
                return present(row++) ? vallis_str(value) : SWIG_Py_Void();
            });
            break;
        }
        default:
            PyErr_SetString(PyExc_TypeError,
                            "Descriptor column is not a bool, int, float or string column.");
            break;
        }
        return list;
    }

    // One schema-backed row as Python objects in column order, with None for
    // missing values. Indexing a batch uses this rather than _column_values,
    // which would copy every column to read a single row.
    PyObject* _row_values(std::size_t row) const {
        return vallis_list_from($self->RowValues(row),
                                [](const std::optional<vallis::chem::descriptor::Value>& value) {
                                    return value ? vallis_value_object(*value) : SWIG_Py_Void();
                                });
    }

    bool _equals(const vallis::chem::descriptor::Batch& other) const {
        return *$self == other;
    }
}

%define VALLIS_DESCRIPTOR_KALLISTO_ROW(CLASS)
%extend vallis::chem::descriptor::CLASS {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }

    std::vector<double> _column_values(std::size_t column) const {
        const std::size_t count = vallis_kallisto_count(*$self);
        std::vector<double> values(count, 0.0);
        for (std::size_t index = 0; index < count; ++index) {
            values[index] = $self->Value(index, column).value_or(0.0);
        }
        return values;
    }

    std::vector<std::uint8_t> _column_validity(std::size_t column) const {
        const std::size_t count = vallis_kallisto_count(*$self);
        std::vector<std::uint8_t> validity(count, 0u);
        for (std::size_t index = 0; index < count; ++index) {
            validity[index] = $self->Value(index, column).has_value() ? 1u : 0u;
        }
        return validity;
    }
}
%enddef


VALLIS_DESCRIPTOR_KALLISTO_ROW(AtomRow)
VALLIS_DESCRIPTOR_KALLISTO_ROW(BondRow)

%extend vallis::chem::descriptor::BondRow {
    std::vector<std::uint32_t> _bond_begin() const {
        std::vector<std::uint32_t> begin;
        begin.reserve($self->BondCount());
        for (const auto& endpoints : $self->BondEndpoints()) {
            begin.push_back(endpoints.first);
        }
        return begin;
    }

    std::vector<std::uint32_t> _bond_end() const {
        std::vector<std::uint32_t> end;
        end.reserve($self->BondCount());
        for (const auto& endpoints : $self->BondEndpoints()) {
            end.push_back(endpoints.second);
        }
        return end;
    }
}

%extend vallis::chem::descriptor::AtomBatch {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }
}

%extend vallis::chem::descriptor::BondBatch {
    std::shared_ptr<const vallis::chem::descriptor::Schema> _schema_ptr() const {
        return std::make_shared<const vallis::chem::descriptor::Schema>($self->Schema());
    }
}

// ============================================================================
// numpy view sources and snapshots
// ============================================================================
// Each _*_view method returns (StorageBuffer, shape) for the package's numpy
// views (see storage_buffer.i). A batch's buffer holds a copy of the batch,
// which shares its copy-on-write storage, so the view reads that storage in
// place and stays a snapshot across later appends; a row's buffer holds a copy
// of the row.
%define VALLIS_DESCRIPTOR_VIEW(METHOD, CLASS, VALUES)
    PyObject* METHOD() const {
        auto snapshot = std::make_shared<const vallis::chem::descriptor::CLASS>(*$self);
        const auto& values = VALUES;
        return vallis_storage_view(snapshot, values.data(), values.size(), {values.size()});
    }
%enddef

%define VALLIS_DESCRIPTOR_COLUMN_VIEW(METHOD, CLASS, KEY, VALUES)
    PyObject* METHOD(KEY) const {
        auto snapshot = std::make_shared<const vallis::chem::descriptor::CLASS>(*$self);
        const auto& values = VALUES;
        return vallis_storage_view(snapshot, values.data(), values.size(), {values.size()});
    }
%enddef

%extend vallis::chem::descriptor::Row {
    VALLIS_DESCRIPTOR_VIEW(_counts_view, Row, snapshot->Counts())
}

%extend vallis::chem::descriptor::Batch {
    VALLIS_DESCRIPTOR_VIEW(_counts_view, Batch, snapshot->Counts())
    VALLIS_DESCRIPTOR_VIEW(_row_offsets_view, Batch, snapshot->RowOffsets())
    VALLIS_DESCRIPTOR_VIEW(_integer_keys_view, Batch, snapshot->IntegerKeys())
    VALLIS_DESCRIPTOR_VIEW(_float_keys_view, Batch, snapshot->FloatKeys())
    VALLIS_DESCRIPTOR_COLUMN_VIEW(_float_column_view, Batch, const std::string& name,
        vallis::chem::descriptor::detail::float_column_values(*snapshot, name))
    VALLIS_DESCRIPTOR_COLUMN_VIEW(_validity_view, Batch, const std::string& name,
        vallis::chem::descriptor::detail::column_validity_values(*snapshot, name))

    // A copy that shares the batch's storage, for the similarity package's
    // GIL-released kernels to read (see vallis/chem/similarity/__init__.py).
    vallis::chem::descriptor::Batch _snapshot() const { return *$self; }
}

%define VALLIS_DESCRIPTOR_SEGMENT_BATCH(CLASS)
    VALLIS_DESCRIPTOR_VIEW(_row_offsets_view, CLASS, snapshot->RowOffsets())
    VALLIS_DESCRIPTOR_COLUMN_VIEW(_column_values_view, CLASS, std::size_t column,
                                  snapshot->ColumnValues(column))
    VALLIS_DESCRIPTOR_COLUMN_VIEW(_column_validity_view, CLASS, std::size_t column,
                                  snapshot->ColumnValidity(column))
    bool _equals(const vallis::chem::descriptor::CLASS& other) const { return *$self == other; }
%enddef

%extend vallis::chem::descriptor::AtomBatch {
    VALLIS_DESCRIPTOR_SEGMENT_BATCH(AtomBatch)
    VALLIS_DESCRIPTOR_VIEW(_atom_indices_view, AtomBatch, snapshot->AtomIndices())
}

%extend vallis::chem::descriptor::BondBatch {
    VALLIS_DESCRIPTOR_SEGMENT_BATCH(BondBatch)
    VALLIS_DESCRIPTOR_VIEW(_bond_begin_view, BondBatch, snapshot->BondBegin())
    VALLIS_DESCRIPTOR_VIEW(_bond_end_view, BondBatch, snapshot->BondEnd())
}

// ============================================================================
// Arrow
// ============================================================================
// A batch exports through _to_arrow, whose io.ArrowStream the package hands
// over as __arrow_c_stream__. from_arrow passes the "arrow_array_stream"
// capsule of any Arrow producer to these functions (see arrow_in.i).
%inline %{
vallis::chem::descriptor::Batch _descriptor_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::descriptor::Batch>(capsule);
}

vallis::chem::descriptor::AtomBatch _atom_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::descriptor::AtomBatch>(capsule);
}

vallis::chem::descriptor::BondBatch _bond_batch_from_arrow(PyObject* capsule) {
    return vallis_batch_from_arrow_capsule<vallis::chem::descriptor::BondBatch>(capsule);
}
%}
