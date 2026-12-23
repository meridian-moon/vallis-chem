#include "vallis/chem/annotation/json.h"

#include "codec.h"
#include "json_common.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#endif

namespace vallis::chem::annotation {

namespace {

using detail::Json;

bool contains(const std::vector<std::string>& list, const std::string& item) {
    return std::find(list.begin(), list.end(), item) != list.end();
}

// The braced form would build a one-element array from a scalar, so the
// functions that return scalars keep the parenthesized constructor.
// NOLINTBEGIN(modernize-return-braced-init-list)

/// Writes a real; the three non-finite values have no JSON number form.
Json real_to_json(double value) {
    if (std::isfinite(value)) {
        return Json(value);
    }
    const char* spelling = detail::REAL_NAN;
    if (std::isinf(value)) {
        spelling = value > 0 ? detail::REAL_POSITIVE_INFINITY : detail::REAL_NEGATIVE_INFINITY;
    }
    return Json{{"$type", "real"}, {"value", spelling}};
}

Json xyz_to_json(const Point3& point) {
    return Json::array({real_to_json(point.x), real_to_json(point.y), real_to_json(point.z)});
}

Json omitted_marker(const std::string& mime) {
    return Json{{"$type", detail::is_molecule_mime(mime) ? "molecule" : "blob"},
                {"omitted", true},
                {"mime", mime}};
}

/// The reader rejects lists nested deeper than its MAX_LIST_NESTING (json_read.cpp), so the
/// writer refuses a document it could not read back. ``where`` names the property for the error.
constexpr int MAX_LIST_NESTING = 64;

Json value_to_json(const Value& value, const JsonWriteOptions& options, const std::string& where,
                   int level = 0) {
    switch (value.Kind()) {
        case ValueKind::BOOL:
            return Json(value.AsBool());
        case ValueKind::INTEGER:
            return Json(value.AsInt());
        case ValueKind::REAL:
            return real_to_json(value.AsReal());
        case ValueKind::STRING:
            return Json(value.AsString());
        case ValueKind::LIST: {
            if (level >= MAX_LIST_NESTING) {
                throw std::invalid_argument(where + ": list nesting exceeds " +
                                            std::to_string(MAX_LIST_NESTING));
            }
            Json items = Json::array();
            for (const Value& item : value.AsList()) {
                items.push_back(value_to_json(item, options, where, level + 1));
            }
            return items;
        }
        case ValueKind::POINT:
            return Json{{"$type", "point"}, {"xyz", xyz_to_json(value.AsPoint())}};
        case ValueKind::MOLECULE: {
            const std::string mime = mime_type_of(options.molecule_format);
            if (!options.include_molecules) {
                return Json{{"$type", "molecule"}, {"omitted", true}, {"mime", mime}};
            }
            const std::string bytes =
                encode_molecule(*value.MoleculePtr(), options.molecule_format);
            const bool binary = encoding_is_base64(options.molecule_format);
            return Json{{"$type", "molecule"},
                        {"mime", mime},
                        {"encoding", binary ? "base64" : "text"},
                        {"data", binary ? base64_encode(bytes) : bytes}};
        }
        case ValueKind::BLOB: {
            const Blob& blob = value.AsBlob();
            if (blob.omitted || !options.include_blobs) {
                return omitted_marker(blob.mime_type);
            }
            return Json{{"$type", "blob"},
                        {"mime", blob.mime_type},
                        {"encoding", "base64"},
                        {"data", base64_encode(blob.bytes)}};
        }
    }
    throw std::logic_error("unknown value kind");
}

// NOLINTEND(modernize-return-braced-init-list)

void add_residue_fields(Json& out, const ResidueKey& key) {
    out["chain"] = key.chain;
    out["number"] = key.number;
    out["insertion_code"] = std::string(1, normalize_insertion_code(key.insertion_code));
    out["name"] = key.name;
    out["component"] = key.component;
}

Json residue_to_json(const ResidueKey& key) {
    Json out = Json::object();
    add_residue_fields(out, key);
    return out;
}

void add_atom_fields(Json& out, const AtomKey& key) {
    add_residue_fields(out, key.residue);
    out["atom_name"] = key.atom_name;
    out["alt_loc"] = std::string(1, key.alt_loc);
}

Json atom_to_json(const AtomKey& key) {
    Json out = Json::object();
    add_atom_fields(out, key);
    return out;
}

template <class Key, class Convert>
Json keys_to_json(const std::vector<Key>& keys, Convert convert) {
    Json out = Json::array();
    for (const Key& key : keys) {
        out.push_back(convert(key));
    }
    return out;
}

Json target_to_json(const Target& target) {
    Json out = Json::object();
    out["form"] = detail::target_form_name(target.form);
    out["role"] = target.role;
    switch (target.form) {
        case TargetForm::ATOM:
            add_atom_fields(out, target.atom);
            break;
        case TargetForm::RESIDUE:
            add_residue_fields(out, target.residue);
            break;
        case TargetForm::RESIDUE_RANGE:
            out["chain"] = target.chain;
            out["component"] = target.component;
            out["begin_number"] = target.begin_number;
            out["begin_insertion_code"] =
                std::string(1, normalize_insertion_code(target.begin_insertion_code));
            out["end_number"] = target.end_number;
            out["end_insertion_code"] =
                std::string(1, normalize_insertion_code(target.end_insertion_code));
            break;
        case TargetForm::REFERENCE_RANGE:
            out["reference_id"] = target.reference_id;
            out["begin"] = target.begin;
            out["end"] = target.end;
            if (!target.chain.empty()) {
                out["chain"] = target.chain;
            }
            if (!target.component.empty()) {
                out["component"] = target.component;
            }
            if (!target.atom_name.empty()) {
                out["atom_name"] = target.atom_name;
            }
            break;
        case TargetForm::FRAGMENT:
            if (!target.atoms.empty()) {
                out["atoms"] = keys_to_json(target.atoms, atom_to_json);
            }
            if (!target.residues.empty()) {
                out["residues"] = keys_to_json(target.residues, residue_to_json);
            }
            break;
        case TargetForm::COMPONENT:
            out["component"] = target.component;
            break;
        case TargetForm::INTERACTION:
            out["interaction_type"] = target.interaction_type;
            out["begin"] = keys_to_json(target.begin_atoms, atom_to_json);
            out["end"] = keys_to_json(target.end_atoms, atom_to_json);
            break;
        case TargetForm::POINT:
            out["xyz"] = xyz_to_json(target.point);
            break;
    }
    if (target.conformer != -1) {
        out["conformer"] = target.conformer;
    }
    return out;
}

Json provenance_to_json(const Provenance& provenance) {
    Json out = Json::object();
    if (!provenance.source.empty()) {
        out["source"] = provenance.source;
    }
    if (!provenance.source_version.empty()) {
        out["source_version"] = provenance.source_version;
    }
    if (!provenance.record_id.empty()) {
        out["record_id"] = provenance.record_id;
    }
    if (!provenance.evidence.empty()) {
        out["evidence"] = provenance.evidence;
    }
    if (!provenance.references.empty()) {
        Json references = Json::array();
        for (const Reference& reference : provenance.references) {
            Json item = Json::object();
            if (!reference.database.empty()) {
                item["database"] = reference.database;
            }
            if (!reference.id.empty()) {
                item["id"] = reference.id;
            }
            if (!reference.url.empty()) {
                item["url"] = reference.url;
            }
            references.push_back(std::move(item));
        }
        out["references"] = std::move(references);
    }
    if (!provenance.created_by.empty()) {
        out["created_by"] = provenance.created_by;
    }
    return out;
}

Json annotation_to_json(const Annotation& annotation, const JsonWriteOptions& options) {
    Json out = Json::object();
    out["id"] = annotation.GetId();
    out["kind"] = annotation.GetKind();
    out["type"] = annotation.GetType();
    out["label"] = annotation.GetLabel();
    out["tags"] = annotation.GetTags();
    if (options.include_provenance && !annotation.GetProvenance().Empty()) {
        out["provenance"] = provenance_to_json(annotation.GetProvenance());
    }
    Json properties = Json::object();
    for (const std::string& name : annotation.PropertyNames()) {
        properties[name] = value_to_json(annotation.GetProperty(name), options,
                                         "annotation " + annotation.GetId() + " property " + name);
    }
    out["properties"] = std::move(properties);
    Json targets = Json::array();
    for (const Target& target : annotation.GetTargets()) {
        targets.push_back(target_to_json(target));
    }
    out["targets"] = std::move(targets);
    return out;
}

Json reference_to_json(const ReferenceSequence& reference) {
    Json out = Json::object();
    out["id"] = reference.id;
    out["sequence"] = reference.sequence;
    if (!reference.description.empty()) {
        out["description"] = reference.description;
    }
    if (!reference.organism.empty()) {
        out["organism"] = reference.organism;
    }
    if (reference.taxon_id != 0) {
        out["taxon_id"] = reference.taxon_id;
    }
    if (!reference.provenance.Empty()) {
        out["provenance"] = provenance_to_json(reference.provenance);
    }
    return out;
}

const char* run_type_name(RunType type) {
    switch (type) {
        case RunType::MATCH:
            return "MATCH";
        case RunType::REFERENCE_ONLY:
            return "REFERENCE_ONLY";
        case RunType::CONSTRUCT_ONLY:
            return "CONSTRUCT_ONLY";
    }
    return "MATCH";
}

/// A position that a run type lacks is -1 in memory and null in the document.
Json optional_position(int position) { return position < 1 ? Json(nullptr) : Json(position); }

Json sequence_map_to_json(const SequenceMap& map) {
    Json out = Json::object();
    out["reference_id"] = map.GetReferenceId();
    out["chain"] = map.GetChain();
    out["component"] = map.GetComponent();
    out["identity"] = map.GetIdentity();
    out["coverage"] = map.GetCoverage();
    Json runs = Json::array();
    for (const Run& run : map.GetRuns()) {
        runs.push_back(Json::array({run_type_name(run.type), optional_position(run.reference_begin),
                                    optional_position(run.construct_begin), run.length}));
    }
    out["runs"] = std::move(runs);
    Json residues = Json::array();
    Json tags = Json::array();
    int position = 0;
    for (const ConstructResidue& residue : map.GetResidues()) {
        ++position;
        if (residue.observed) {
            residues.push_back(
                Json::array({residue.key.chain, residue.key.number,
                             std::string(1, normalize_insertion_code(residue.key.insertion_code)),
                             residue.key.name}));
        } else {
            residues.push_back(nullptr);
        }
        if (residue.expression_tag) {
            tags.push_back(position);
        }
    }
    out["residues"] = std::move(residues);
    out["construct_sequence"] = map.ConstructSequence();
    out["expression_tags"] = std::move(tags);
    return out;
}

bool passes_filters(const Annotation& annotation, const JsonWriteOptions& options) {
    if (!options.kinds.empty() && !contains(options.kinds, annotation.GetKind())) {
        return false;
    }
    if (!options.types.empty() && !contains(options.types, annotation.GetType())) {
        return false;
    }
    if (!options.sources.empty() && !contains(options.sources, annotation.GetProvenance().source)) {
        return false;
    }
    if (!options.tags_any.empty()) {
        const bool shared =
            std::any_of(options.tags_any.begin(), options.tags_any.end(),
                        [&](const std::string& tag) { return annotation.HasTag(tag); });
        if (!shared) {
            return false;
        }
    }
    return std::none_of(options.tags_exclude.begin(), options.tags_exclude.end(),
                        [&](const std::string& tag) { return annotation.HasTag(tag); });
}

} // namespace

std::string to_json(const AnnotationSet& set, const JsonWriteOptions& options) {
    Json root = Json::object();
    root["schema"] = ANNOTATION_JSON_SCHEMA;
    root["schema_version"] = ANNOTATION_JSON_SCHEMA_VERSION;
    Json references = Json::array();
    if (options.include_references) {
        for (const ReferenceSequence& reference : set.References()) {
            references.push_back(reference_to_json(reference));
        }
    }
    root["references"] = std::move(references);
    // A map is unreadable without its reference, so the two options must both be on.
    Json sequence_maps = Json::array();
    if (options.include_sequence_maps && options.include_references) {
        for (const SequenceMap& map : set.SequenceMaps()) {
            sequence_maps.push_back(sequence_map_to_json(map));
        }
    }
    root["sequence_maps"] = std::move(sequence_maps);
    Json annotations = Json::array();
    for (const Annotation& annotation : set.Annotations()) {
        if (passes_filters(annotation, options)) {
            annotations.push_back(annotation_to_json(annotation, options));
        }
    }
    root["annotations"] = std::move(annotations);
    try {
        return root.dump(options.indent);
    } catch (const nlohmann::json::type_error&) {
        // The only dump failure for this document is text that is not valid UTF-8.
        throw std::invalid_argument("annotation text is not valid UTF-8 and cannot be written");
    }
}

#ifndef _WIN32
namespace detail {

std::pair<int, std::string> create_private_temporary(const std::string& path) {
    static std::atomic<unsigned long> counter{0};
    // A name clash is improbable, but O_EXCL makes it detectable, so a few fresh names are tried.
    constexpr int ATTEMPTS = 8;
    for (int attempt = 0; attempt < ATTEMPTS; ++attempt) {
        std::string name = path + ".tmp-" + std::to_string(counter.fetch_add(1)) + "-" +
                           std::to_string(std::random_device{}());
        // 0600 at creation, so no other user can read the text while it is being written.
        const int fd = ::open(name.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
        if (fd >= 0) {
            return {fd, std::move(name)};
        }
        if (errno != EEXIST) {
            break;
        }
    }
    return {-1, std::string()};
}

} // namespace detail

namespace {

/// Writes all of `text` to `fd`, retrying after partial writes and EINTR.
bool write_all(int fd, const std::string& text) {
    std::size_t done = 0;
    while (done < text.size()) {
        const ssize_t n = ::write(fd, text.data() + done, text.size() - done);
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            return false;
        }
        done += static_cast<std::size_t>(n);
    }
    return true;
}

/// Creates the temporary owner-only and fills it; the name is returned even on failure so
/// the caller can remove a partial file.
bool write_private_temporary(const std::string& path, const std::string& text,
                             std::string& temp_path) {
    auto [fd, name] = detail::create_private_temporary(path);
    if (fd < 0) {
        return false;
    }
    temp_path = std::move(name);
    const bool written = write_all(fd, text);
    const bool synced = written && ::fsync(fd) == 0;
    const bool closed = ::close(fd) == 0;
    return synced && closed;
}

/// The mode of the file `write_json` replaces, or else the mode a new file gets by default.
std::filesystem::perms final_permissions(const std::string& path, std::error_code& ec) {
    if (std::filesystem::is_regular_file(path, ec)) {
        return std::filesystem::status(path, ec).permissions();
    }
    ec.clear();
    // umask can only be read by setting it; this is process-global and not thread-safe, so a
    // concurrent file creation in another thread could briefly see an empty mask.
    const mode_t mask = ::umask(0);
    ::umask(mask);
    return static_cast<std::filesystem::perms>(0666U & ~static_cast<unsigned>(mask));
}

} // namespace
#endif

void write_json(const std::string& path, const AnnotationSet& set,
                const JsonWriteOptions& options) {
    // The document is built first so a failure to encode leaves any existing file alone.
    const std::string text = to_json(set, options);
    // The text goes to a sibling temporary file that is renamed over the destination, so a
    // failed write never damages a previous valid file. The rename is atomic on POSIX when
    // both paths share a directory.
    std::string temp_path;
    bool ok = false;
    try {
#ifdef _WIN32
        static std::atomic<unsigned long> counter{0};
        temp_path = path + ".tmp-" + std::to_string(counter.fetch_add(1)) + "-" +
                    std::to_string(std::random_device{}());
        {
            std::ofstream out(temp_path, std::ios::binary | std::ios::trunc);
            if (out) {
                out.write(text.data(), static_cast<std::streamsize>(text.size()));
                out.flush();
                out.close();
                ok = !out.fail();
            }
        }
#else
        ok = write_private_temporary(path, text, temp_path);
        if (ok) {
            // The temporary was private while it was written; only now does it take the mode
            // of the file it replaces (so a private file is not widened by the umask), or the
            // default for a new file. Ownership cannot be preserved without privileges.
            std::error_code ec;
            const std::filesystem::perms perms = final_permissions(path, ec);
            if (!ec) {
                std::filesystem::permissions(temp_path, perms,
                                             std::filesystem::perm_options::replace, ec);
            }
            ok = !ec;
        }
#endif
        if (ok) {
            std::filesystem::rename(temp_path, path);
        }
    } catch (const std::exception&) {
        ok = false;
    }
    if (!ok) {
        if (!temp_path.empty()) {
            std::error_code ignored;
            std::filesystem::remove(temp_path, ignored);
        }
        throw std::runtime_error("cannot write " + path);
    }
}

} // namespace vallis::chem::annotation
