#include "vallis/chem/annotation/json.h"

#include "codec.h"
#include "json_common.h"

#include <oechem.h>

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

// The reader uses the sorted-map flavor: ordered_json looks keys up linearly,
// which a document with a very large object would turn into quadratic time.
using Json = nlohmann::json;

/// A list nested deeper than this is rejected, so converting a hostile document
/// cannot exhaust the stack.
constexpr int MAX_LIST_NESTING = 64;

/// Marks an integer literal that does not fit 64 bits; see DomBuilder.
constexpr std::uint8_t MARKER_INTEGER_RANGE = 1;

/// The location of a value in the document, rendered only when an error needs it.
struct Path {
    const Path* parent = nullptr;
    std::string key;
    long index = -1;

    Path Key(const std::string& name) const { return Path{this, name, -1}; }
    Path Index(std::size_t position) const { return Path{this, "", static_cast<long>(position)}; }

    std::string Str() const {
        std::vector<const Path*> chain;
        for (const Path* p = this; p != nullptr; p = p->parent) {
            chain.push_back(p);
        }
        std::string out;
        for (const Path* p : std::views::reverse(chain)) {
            const Path& segment = *p;
            if (segment.parent == nullptr) {
                continue;
            }
            if (segment.index >= 0) {
                out += "[" + std::to_string(segment.index) + "]";
            } else {
                out += (out.empty() ? "" : ".") + segment.key;
            }
        }
        return out;
    }
};

[[noreturn]] void fail(const Path& path, const std::string& message) {
    const std::string where = path.Str();
    throw std::invalid_argument((where.empty() ? "$" : where) + ": " + message);
}

/// Builds the DOM without recursion and records integer literals that overflow.
///
/// nlohmann parses such a literal as a float, which would silently turn an
/// out-of-range integer into a real; the SAX interface still hands over the
/// literal text, so the builder can tell the two apart.
class DomBuilder : public nlohmann::json_sax<Json> {
public:
    Json root;
    std::string error;

    bool null() override { return Add(Json(nullptr)) != nullptr; }
    bool boolean(bool value) override { return Add(Json(value)) != nullptr; }
    bool number_integer(std::int64_t value) override { return Add(Json(value)) != nullptr; }
    bool number_unsigned(std::uint64_t value) override { return Add(Json(value)) != nullptr; }
    bool number_float(double value, const std::string& literal) override {
        if (literal.find_first_of(".eE") == std::string::npos) {
            return Add(Json::binary({}, MARKER_INTEGER_RANGE)) != nullptr;
        }
        return Add(Json(value)) != nullptr;
    }
    bool string(std::string& value) override { return Add(Json(value)) != nullptr; }
    bool binary(Json::binary_t& value) override { return Add(Json::binary(value)) != nullptr; }
    bool start_object(std::size_t) override {
        stack_.push_back(Add(Json::object()));
        return true;
    }
    bool key(std::string& value) override {
        key_ = value;
        return true;
    }
    bool end_object() override {
        stack_.pop_back();
        return true;
    }
    bool start_array(std::size_t) override {
        stack_.push_back(Add(Json::array()));
        return true;
    }
    bool end_array() override {
        stack_.pop_back();
        return true;
    }
    bool parse_error(std::size_t, const std::string&,
                     const nlohmann::detail::exception& ex) override {
        error = ex.what();
        return false;
    }

private:
    Json* Add(Json&& value) {
        if (stack_.empty()) {
            root = std::move(value);
            return &root;
        }
        Json* top = stack_.back();
        if (top->is_array()) {
            top->push_back(std::move(value));
            return &top->back();
        }
        Json& slot = (*top)[key_];
        slot = std::move(value);
        return &slot;
    }

    std::vector<Json*> stack_;
    std::string key_;
};

std::string type_name(const Json& j) {
    if (j.is_binary()) {
        return "an integer that does not fit 64 bits";
    }
    return j.type_name();
}

const Json& require_field(const Json& object, const Path& path, const char* key) {
    const auto found = object.find(key);
    if (found == object.end()) {
        fail(path.Key(key), "missing required field");
    }
    return *found;
}

const Json* optional_field(const Json& object, const char* key) {
    const auto found = object.find(key);
    return found == object.end() ? nullptr : &*found;
}

void check_object(const Json& j, const Path& path) {
    if (!j.is_object()) {
        fail(path, "expected an object, found " + type_name(j));
    }
}

void check_array(const Json& j, const Path& path) {
    if (!j.is_array()) {
        fail(path, "expected an array, found " + type_name(j));
    }
}

std::string as_string(const Json& j, const Path& path) {
    if (!j.is_string()) {
        fail(path, "expected a string, found " + type_name(j));
    }
    return j.get<std::string>();
}

int as_int(const Json& j, const Path& path) {
    if (!j.is_number_integer()) {
        fail(path, "expected an integer, found " + type_name(j));
    }
    if (j.is_number_unsigned()) {
        if (j.get<std::uint64_t>() > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            fail(path, "integer is out of range");
        }
    } else {
        const auto value = j.get<std::int64_t>();
        if (value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max()) {
            fail(path, "integer is out of range");
        }
    }
    return j.get<int>();
}

/// A one-character string; blank is written as a space.
char as_char(const Json& j, const Path& path) {
    const std::string text = as_string(j, path);
    if (text.size() != 1) {
        fail(path, "expected a string of one character");
    }
    return text[0];
}

std::string string_field(const Json& object, const Path& path, const char* key,
                         bool required = false) {
    const Json* field = required ? &require_field(object, path, key) : optional_field(object, key);
    return field == nullptr ? std::string() : as_string(*field, path.Key(key));
}

int int_field(const Json& object, const Path& path, const char* key, bool required,
              int fallback = 0) {
    const Json* field = required ? &require_field(object, path, key) : optional_field(object, key);
    return field == nullptr ? fallback : as_int(*field, path.Key(key));
}

char char_field(const Json& object, const Path& path, const char* key) {
    const Json* field = optional_field(object, key);
    return field == nullptr ? ' ' : as_char(*field, path.Key(key));
}

std::vector<std::string> string_list_field(const Json& object, const Path& path, const char* key) {
    std::vector<std::string> out;
    const Json* field = optional_field(object, key);
    if (field == nullptr) {
        return out;
    }
    const Path list_path = path.Key(key);
    check_array(*field, list_path);
    for (std::size_t i = 0; i < field->size(); ++i) {
        out.push_back(as_string((*field)[i], list_path.Index(i)));
    }
    return out;
}

// ----------------------------------------------------------------------------
// Values
// ----------------------------------------------------------------------------

double read_real_spelling(const Json& object, const Path& path) {
    const Path value_path = path.Key("value");
    const std::string spelling = as_string(require_field(object, path, "value"), value_path);
    if (spelling == detail::REAL_NAN) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (spelling == detail::REAL_POSITIVE_INFINITY) {
        return std::numeric_limits<double>::infinity();
    }
    if (spelling == detail::REAL_NEGATIVE_INFINITY) {
        return -std::numeric_limits<double>::infinity();
    }
    fail(value_path, R"(expected "NaN", "Infinity" or "-Infinity")");
}

/// A coordinate: a JSON number, or the tagged real form for a non-finite one.
double read_coordinate(const Json& j, const Path& path) {
    if (j.is_number()) {
        return j.get<double>();
    }
    if (j.is_object()) {
        const auto type = j.find("$type");
        if (type != j.end() && type->is_string() && type->get<std::string>() == "real") {
            return read_real_spelling(j, path);
        }
    }
    fail(path, "expected a number, found " + type_name(j));
}

Point3 read_xyz(const Json& object, const Path& path) {
    const Path xyz_path = path.Key("xyz");
    const Json& xyz = require_field(object, path, "xyz");
    check_array(xyz, xyz_path);
    if (xyz.size() != 3) {
        fail(xyz_path, "expected three coordinates");
    }
    return {read_coordinate(xyz[0], xyz_path.Index(0)), read_coordinate(xyz[1], xyz_path.Index(1)),
            read_coordinate(xyz[2], xyz_path.Index(2))};
}

/// True for the omitted-value marker; the flag must be a boolean when present.
bool is_omitted(const Json& object, const Path& path) {
    const Json* flag = optional_field(object, "omitted");
    if (flag == nullptr) {
        return false;
    }
    if (!flag->is_boolean()) {
        fail(path.Key("omitted"), "expected a boolean, found " + type_name(*flag));
    }
    return flag->get<bool>();
}

std::string decode_base64_field(const Json& object, const Path& path) {
    const Path data_path = path.Key("data");
    const std::string text = as_string(require_field(object, path, "data"), data_path);
    try {
        return base64_decode(text);
    } catch (const std::invalid_argument& e) {
        fail(data_path, e.what());
    }
}

Value read_molecule(const Json& object, const Path& path) {
    const std::string mime = string_field(object, path, "mime", true);
    if (is_omitted(object, path)) {
        return Value::FromBlob(Blob{"", mime, true});
    }
    if (!detail::is_molecule_mime(mime)) {
        fail(path.Key("mime"), "unknown molecule MIME type '" + mime + "'");
    }
    const std::string encoding = string_field(object, path, "encoding", true);
    const Path data_path = path.Key("data");
    std::string data;
    if (encoding == "base64") {
        data = decode_base64_field(object, path);
    } else if (encoding == "text") {
        data = as_string(require_field(object, path, "data"), data_path);
    } else {
        fail(path.Key("encoding"), R"(expected "base64" or "text")");
    }
    try {
        OEChem::OEMol mol;
        decode_molecule(data, mime, mol);
        return Value::FromMolecule(mol);
    } catch (const std::invalid_argument& e) {
        fail(data_path, e.what());
    }
}

Value read_blob(const Json& object, const Path& path) {
    const std::string mime = string_field(object, path, "mime", true);
    if (is_omitted(object, path)) {
        return Value::FromBlob(Blob{"", mime, true});
    }
    const std::string encoding = string_field(object, path, "encoding", true);
    if (encoding != "base64") {
        fail(path.Key("encoding"), R"(expected "base64")");
    }
    return Value::FromBlob(Blob{decode_base64_field(object, path), mime, false});
}

/// \param level The number of lists that enclose this value.
Value read_value(const Json& j, const Path& path, int level) {
    switch (j.type()) {
        case Json::value_t::boolean:
            return Value::FromBool(j.get<bool>());
        case Json::value_t::number_integer:
            return Value::FromInt(j.get<std::int64_t>());
        case Json::value_t::number_unsigned: {
            const auto value = j.get<std::uint64_t>();
            if (value > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
                fail(path, "integer does not fit 64 bits");
            }
            return Value::FromInt(static_cast<std::int64_t>(value));
        }
        case Json::value_t::number_float:
            return Value::FromReal(j.get<double>());
        case Json::value_t::string:
            return Value::FromString(j.get<std::string>());
        case Json::value_t::array: {
            if (level >= MAX_LIST_NESTING) {
                fail(path, "list nesting exceeds " + std::to_string(MAX_LIST_NESTING));
            }
            std::vector<Value> items;
            items.reserve(j.size());
            for (std::size_t i = 0; i < j.size(); ++i) {
                items.push_back(read_value(j[i], path.Index(i), level + 1));
            }
            return Value::FromList(std::move(items));
        }
        case Json::value_t::object: {
            const Json* tag = optional_field(j, "$type");
            if (tag == nullptr) {
                fail(path, "an object value needs a $type");
            }
            const Path type_path = path.Key("$type");
            const std::string type = as_string(*tag, type_path);
            if (type == "real") {
                return Value::FromReal(read_real_spelling(j, path));
            }
            if (type == "point") {
                return Value::FromPoint(read_xyz(j, path));
            }
            if (type == "molecule") {
                return read_molecule(j, path);
            }
            if (type == "blob") {
                return read_blob(j, path);
            }
            fail(type_path, "unknown $type '" + type + "'");
        }
        case Json::value_t::binary:
            fail(path, "integer does not fit 64 bits");
        default:
            fail(path, "null is not a valid property value");
    }
}

// ----------------------------------------------------------------------------
// Keys and targets
// ----------------------------------------------------------------------------

ResidueKey read_residue_key(const Json& j, const Path& path) {
    check_object(j, path);
    ResidueKey key;
    key.chain = string_field(j, path, "chain", true);
    key.number = int_field(j, path, "number", true);
    key.insertion_code = normalize_insertion_code(char_field(j, path, "insertion_code"));
    key.name = string_field(j, path, "name");
    key.component = string_field(j, path, "component");
    return key;
}

AtomKey read_atom_key(const Json& j, const Path& path) {
    AtomKey key;
    key.residue = read_residue_key(j, path);
    key.atom_name = string_field(j, path, "atom_name", true);
    key.alt_loc = char_field(j, path, "alt_loc");
    return key;
}

template <class Key, class Read>
std::vector<Key> read_key_list(const Json& j, const Path& path, Read read) {
    check_array(j, path);
    std::vector<Key> keys;
    keys.reserve(j.size());
    for (std::size_t i = 0; i < j.size(); ++i) {
        keys.push_back(read(j[i], path.Index(i)));
    }
    return keys;
}

Target read_target(const Json& j, const Path& path) {
    check_object(j, path);
    const Path form_path = path.Key("form");
    const std::string form_name = as_string(require_field(j, path, "form"), form_path);
    Target target;
    if (!detail::parse_target_form(form_name, target.form)) {
        fail(form_path, "unknown target form '" + form_name + "'");
    }
    if (optional_field(j, "role") != nullptr) {
        target.role = string_field(j, path, "role");
    }
    switch (target.form) {
        case TargetForm::ATOM:
            target.atom = read_atom_key(j, path);
            break;
        case TargetForm::RESIDUE:
            target.residue = read_residue_key(j, path);
            break;
        case TargetForm::RESIDUE_RANGE:
            target.chain = string_field(j, path, "chain", true);
            target.component = string_field(j, path, "component");
            target.begin_number = int_field(j, path, "begin_number", true);
            target.begin_insertion_code =
                normalize_insertion_code(char_field(j, path, "begin_insertion_code"));
            target.end_number = int_field(j, path, "end_number", true);
            target.end_insertion_code =
                normalize_insertion_code(char_field(j, path, "end_insertion_code"));
            break;
        case TargetForm::REFERENCE_RANGE:
            target.reference_id = string_field(j, path, "reference_id", true);
            target.begin = int_field(j, path, "begin", true);
            target.end = int_field(j, path, "end", true);
            target.chain = string_field(j, path, "chain");
            target.component = string_field(j, path, "component");
            target.atom_name = string_field(j, path, "atom_name");
            break;
        case TargetForm::FRAGMENT:
            if (const Json* atoms = optional_field(j, "atoms")) {
                target.atoms = read_key_list<AtomKey>(*atoms, path.Key("atoms"), read_atom_key);
            }
            if (const Json* residues = optional_field(j, "residues")) {
                target.residues =
                    read_key_list<ResidueKey>(*residues, path.Key("residues"), read_residue_key);
            }
            break;
        case TargetForm::COMPONENT:
            target.component = string_field(j, path, "component", true);
            break;
        case TargetForm::INTERACTION:
            target.interaction_type = string_field(j, path, "interaction_type", true);
            target.begin_atoms = read_key_list<AtomKey>(require_field(j, path, "begin"),
                                                        path.Key("begin"), read_atom_key);
            target.end_atoms = read_key_list<AtomKey>(require_field(j, path, "end"),
                                                      path.Key("end"), read_atom_key);
            break;
        case TargetForm::POINT:
            target.point = read_xyz(j, path);
            break;
    }
    target.conformer = int_field(j, path, "conformer", false, -1);
    try {
        target.Check();
    } catch (const std::invalid_argument& e) {
        fail(path, e.what());
    }
    return target;
}

// ----------------------------------------------------------------------------
// Provenance, references and annotations
// ----------------------------------------------------------------------------

Provenance read_provenance(const Json& j, const Path& path) {
    check_object(j, path);
    Provenance provenance;
    provenance.source = string_field(j, path, "source");
    provenance.source_version = string_field(j, path, "source_version");
    provenance.record_id = string_field(j, path, "record_id");
    provenance.evidence = string_list_field(j, path, "evidence");
    provenance.created_by = string_field(j, path, "created_by");
    if (const Json* references = optional_field(j, "references")) {
        const Path list_path = path.Key("references");
        check_array(*references, list_path);
        for (std::size_t i = 0; i < references->size(); ++i) {
            const Path item_path = list_path.Index(i);
            const Json& item = (*references)[i];
            check_object(item, item_path);
            provenance.references.push_back({string_field(item, item_path, "database"),
                                             string_field(item, item_path, "id"),
                                             string_field(item, item_path, "url")});
        }
    }
    return provenance;
}

ReferenceSequence read_reference(const Json& j, const Path& path) {
    check_object(j, path);
    ReferenceSequence reference;
    reference.id = string_field(j, path, "id", true);
    reference.sequence = string_field(j, path, "sequence", true);
    reference.description = string_field(j, path, "description");
    reference.organism = string_field(j, path, "organism");
    reference.taxon_id = int_field(j, path, "taxon_id", false);
    if (const Json* provenance = optional_field(j, "provenance")) {
        reference.provenance = read_provenance(*provenance, path.Key("provenance"));
    }
    return reference;
}

bool parse_run_type(const std::string& name, RunType& out) {
    for (const RunType type : {RunType::MATCH, RunType::REFERENCE_ONLY, RunType::CONSTRUCT_ONLY}) {
        const char* spelling = type == RunType::MATCH            ? "MATCH"
                               : type == RunType::REFERENCE_ONLY ? "REFERENCE_ONLY"
                                                                 : "CONSTRUCT_ONLY";
        if (name == spelling) {
            out = type;
            return true;
        }
    }
    return false;
}

/// A run position is an integer, or null for a position the run type lacks.
int read_run_position(const Json& j, const Path& path) {
    return j.is_null() ? -1 : as_int(j, path);
}

Run read_run(const Json& j, const Path& path) {
    check_array(j, path);
    constexpr std::size_t RUN_ITEMS = 4;
    if (j.size() != RUN_ITEMS) {
        fail(path, "expected [type, reference_begin, construct_begin, length]");
    }
    Run run;
    const Path type_path = path.Index(0);
    const std::string type_name = as_string(j[0], type_path);
    if (!parse_run_type(type_name, run.type)) {
        fail(type_path, "unknown run type '" + type_name + "'");
    }
    run.reference_begin = read_run_position(j[1], path.Index(1));
    run.construct_begin = read_run_position(j[2], path.Index(2));
    run.length = as_int(j[3], path.Index(3));
    return run;
}

SequenceMap read_sequence_map(const Json& j, const Path& path) {
    check_object(j, path);
    const std::string reference_id = string_field(j, path, "reference_id", true);
    const std::string chain = string_field(j, path, "chain", true);
    const std::string component = string_field(j, path, "component");
    // identity and coverage are for readers of the document; AddSequenceMap recomputes them.

    std::vector<Run> runs;
    const Path runs_path = path.Key("runs");
    const Json& runs_json = require_field(j, path, "runs");
    check_array(runs_json, runs_path);
    runs.reserve(runs_json.size());
    for (std::size_t i = 0; i < runs_json.size(); ++i) {
        runs.push_back(read_run(runs_json[i], runs_path.Index(i)));
    }

    const Path sequence_path = path.Key("construct_sequence");
    const std::string sequence = string_field(j, path, "construct_sequence", true);
    const Path residues_path = path.Key("residues");
    const Json& residues_json = require_field(j, path, "residues");
    check_array(residues_json, residues_path);
    if (sequence.size() != residues_json.size()) {
        fail(sequence_path, "length " + std::to_string(sequence.size()) + " differs from the " +
                                std::to_string(residues_json.size()) + " residues");
    }
    std::vector<ConstructResidue> residues(residues_json.size());
    for (std::size_t i = 0; i < residues_json.size(); ++i) {
        ConstructResidue& residue = residues[i];
        residue.code = sequence[i];
        const Json& item = residues_json[i];
        if (item.is_null()) {
            continue;
        }
        const Path item_path = residues_path.Index(i);
        check_array(item, item_path);
        constexpr std::size_t RESIDUE_ITEMS = 4;
        if (item.size() != RESIDUE_ITEMS) {
            fail(item_path, "expected null or [chain, number, insertion_code, name]");
        }
        residue.observed = true;
        residue.key.chain = as_string(item[0], item_path.Index(0));
        residue.key.number = as_int(item[1], item_path.Index(1));
        residue.key.insertion_code = normalize_insertion_code(as_char(item[2], item_path.Index(2)));
        residue.key.name = as_string(item[3], item_path.Index(3));
    }
    if (const Json* tags = optional_field(j, "expression_tags")) {
        const Path tags_path = path.Key("expression_tags");
        check_array(*tags, tags_path);
        for (std::size_t i = 0; i < tags->size(); ++i) {
            const Path tag_path = tags_path.Index(i);
            const int position = as_int((*tags)[i], tag_path);
            if (position < 1 || static_cast<std::size_t>(position) > residues.size()) {
                fail(tag_path, "construct position is out of range");
            }
            residues[static_cast<std::size_t>(position) - 1].expression_tag = true;
        }
    }
    try {
        return {reference_id, chain, component, std::move(runs), std::move(residues)};
    } catch (const std::invalid_argument& e) {
        fail(path, e.what());
    }
}

Annotation read_annotation(const Json& j, const Path& path) {
    check_object(j, path);
    Annotation annotation;
    const std::string id = string_field(j, path, "id", true);
    if (id.empty()) {
        fail(path.Key("id"), "id must not be empty");
    }
    annotation.SetId(id);
    annotation.SetKind(string_field(j, path, "kind", true));
    annotation.SetType(string_field(j, path, "type"));
    annotation.SetLabel(string_field(j, path, "label"));
    for (const std::string& tag : string_list_field(j, path, "tags")) {
        annotation.AddTag(tag);
    }
    if (const Json* provenance = optional_field(j, "provenance")) {
        annotation.SetProvenance(read_provenance(*provenance, path.Key("provenance")));
    }
    if (const Json* properties = optional_field(j, "properties")) {
        const Path properties_path = path.Key("properties");
        check_object(*properties, properties_path);
        for (const auto& [name, value] : properties->items()) {
            annotation.SetProperty(name, read_value(value, properties_path.Key(name), 0));
        }
    }
    if (const Json* targets = optional_field(j, "targets")) {
        const Path targets_path = path.Key("targets");
        check_array(*targets, targets_path);
        for (std::size_t i = 0; i < targets->size(); ++i) {
            annotation.AddTarget(read_target((*targets)[i], targets_path.Index(i)));
        }
    }
    return annotation;
}

void read_schema_header(const Json& root, const Path& path) {
    const Path schema_path = path.Key("schema");
    if (as_string(require_field(root, path, "schema"), schema_path) != ANNOTATION_JSON_SCHEMA) {
        fail(schema_path, std::string("expected \"") + ANNOTATION_JSON_SCHEMA + "\"");
    }
    const Path version_path = path.Key("schema_version");
    const int version = as_int(require_field(root, path, "schema_version"), version_path);
    if (version > ANNOTATION_JSON_SCHEMA_VERSION) {
        fail(version_path, "version " + std::to_string(version) +
                               " is newer than the newest supported version " +
                               std::to_string(ANNOTATION_JSON_SCHEMA_VERSION));
    }
    if (version < 1) {
        fail(version_path, "version must be at least 1");
    }
}

} // namespace

AnnotationSet from_json(const std::string& text) {
    DomBuilder builder;
    if (!Json::sax_parse(text, &builder)) {
        throw std::invalid_argument("$: " + builder.error);
    }
    const Path root_path;
    const Json& root = builder.root;
    check_object(root, root_path);
    read_schema_header(root, root_path);

    // The set is built aside so a failure anywhere leaves the caller nothing partial.
    AnnotationSet set;
    {
        const Path refs_path = root_path.Key("references");
        const Json& references = require_field(root, root_path, "references");
        check_array(references, refs_path);
        for (std::size_t i = 0; i < references.size(); ++i) {
            const Path item_path = refs_path.Index(i);
            ReferenceSequence reference = read_reference(references[i], item_path);
            try {
                set.AddReference(std::move(reference));
            } catch (const std::invalid_argument& e) {
                fail(item_path, e.what());
            }
        }
    }
    {
        const Path maps_path = root_path.Key("sequence_maps");
        const Json& maps = require_field(root, root_path, "sequence_maps");
        check_array(maps, maps_path);
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const Path item_path = maps_path.Index(i);
            SequenceMap map = read_sequence_map(maps[i], item_path);
            try {
                set.AddSequenceMap(std::move(map));
            } catch (const std::invalid_argument& e) {
                fail(item_path, e.what());
            }
        }
    }
    const Path list_path = root_path.Key("annotations");
    const Json& annotations = require_field(root, root_path, "annotations");
    check_array(annotations, list_path);
    for (std::size_t i = 0; i < annotations.size(); ++i) {
        const Path item_path = list_path.Index(i);
        Annotation annotation = read_annotation(annotations[i], item_path);
        try {
            detail::AnnotationSetAccess::AddRestoring(set, std::move(annotation));
        } catch (const std::invalid_argument& e) {
            fail(item_path, e.what());
        } catch (const std::out_of_range& e) {
            fail(item_path, e.what());
        }
    }
    return set;
}

AnnotationSet read_json(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("cannot read " + path);
    }
    std::ostringstream buffer;
    buffer << in.rdbuf();
    if (in.bad()) {
        throw std::runtime_error("cannot read " + path);
    }
    return from_json(buffer.str());
}

} // namespace vallis::chem::annotation
