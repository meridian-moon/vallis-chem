#include "vallis/chem/annotation/json.h"

#include "../detail/file_replace.h"
#include "codec.h"
#include "json_common.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#ifdef _WIN32
#include <fstream>
#else
#include <sys/stat.h>
#include <unistd.h>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <functional>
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

namespace {

#ifndef _WIN32
using vallis::chem::detail::Access;
using vallis::chem::detail::create_beside;
using vallis::chem::detail::new_file_permissions;
using vallis::chem::detail::NewFile;
using vallis::chem::detail::sync_directory_of;

/// The error the tests inject into the ownership change (0 for none). An ordinary user cannot
/// provoke one other than EPERM outside a container.
std::atomic<int> injected_owner_change_error{0};

/// What the tests run after the temporary file is written and before the destination is checked
/// for the last time (null for nothing), to change the destination at exactly that point.
std::atomic<const std::function<void()>*> before_final_check{nullptr};

/// The temporary file of one write. It is closed and removed on destruction unless Release was
/// called, so no way out of the write leaves it behind while its directory keeps its path.
class Temporary {
public:
    Temporary() = default;
    Temporary(const Temporary&) = delete;
    Temporary& operator=(const Temporary&) = delete;
    ~Temporary() {
        Close();
        if (created_) {
            ::unlink(file_.name.c_str());
        }
    }

    bool Create(const std::string& path) {
        created_ = create_beside(path, Access::OWNER_ONLY, file_) == 0;
        return created_;
    }
    int Descriptor() const { return file_.descriptor; }
    const std::string& Name() const { return file_.name; }
    bool Close() {
        if (file_.descriptor < 0) {
            return true;
        }
        const bool closed = ::close(file_.descriptor) == 0;
        file_.descriptor = -1;
        return closed;
    }
    /// The file was renamed, so it is no longer this object's to remove.
    void Release() { created_ = false; }

private:
    NewFile file_;
    bool created_ = false;
};

/// The file a write replaces or creates.
struct Destination {
    std::string path;       ///< The file's own path, with every link resolved.
    dev_t directory_device; ///< With directory_inode, which directory holds it.
    ino_t directory_inode;
    std::optional<struct stat> existing; ///< Set when a file is there already.
};

/// Follows the symbolic links at `path`, so the rename replaces the file they name and not the
/// first link. A link whose target does not exist yet names the file to create, as it does for
/// open(2). Returns nullopt for a loop, a link that cannot be read, and anything but a regular
/// file: a rename would replace a FIFO or a device with one.
std::optional<Destination> find_destination(const std::string& path) {
    struct stat info{};
    // stat follows the links itself, so the kernel's own limits on them (loops, protected links
    // in shared directories) apply before any is followed here. What it finds is not used,
    // because a link can change before it is followed again below.
    if (::stat(path.c_str(), &info) != 0 && errno != ENOENT) {
        return std::nullopt;
    }
    // More than any kernel follows, so only links that change in the meantime can exceed it.
    constexpr int MAX_LINKS = 64;
    std::filesystem::path current(path);
    for (int links = 0; links <= MAX_LINKS; ++links) {
        // The directory's real path keeps naming the same directory when a link to it changes,
        // so the temporary file created there can still be removed.
        std::error_code error;
        const std::filesystem::path parent = current.parent_path();
        const std::filesystem::path directory =
            std::filesystem::canonical(parent.empty() ? "." : parent, error);
        struct stat holder{};
        if (error || ::stat(directory.c_str(), &holder) != 0) {
            return std::nullopt;
        }
        current = directory / current.filename();
        const bool exists = ::lstat(current.c_str(), &info) == 0;
        if (!exists && errno != ENOENT) {
            return std::nullopt;
        }
        if (!exists || S_ISREG(info.st_mode)) {
            return Destination{.path = current.string(),
                               .directory_device = holder.st_dev,
                               .directory_inode = holder.st_ino,
                               .existing = exists ? std::optional(info) : std::nullopt};
        }
        if (!S_ISLNK(info.st_mode)) {
            return std::nullopt;
        }
        const std::filesystem::path target = std::filesystem::read_symlink(current, error);
        if (error) {
            return std::nullopt;
        }
        // A relative target starts at the link's directory; an absolute one replaces it.
        current = directory / target;
    }
    return std::nullopt;
}

/// True when `path` still leads to `destination`: the same final path in the same directory, with
/// a regular file or nothing there. Which file it is does not matter: another writer may have
/// replaced, created or removed it, and the last writer wins.
bool still_names(const std::string& path, const Destination& destination) {
    const std::optional<Destination> now = find_destination(path);
    return now && now->path == destination.path &&
           now->directory_device == destination.directory_device &&
           now->directory_inode == destination.directory_inode;
}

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

/// Flushes a file to disk, retrying after EINTR.
bool sync_file(int fd) {
    int result = -1;
    do {
        result = ::fsync(fd);
    } while (result == -1 && errno == EINTR);
    return result == 0;
}

/// fchown(2) that counts as done when the process may not make the change, which leaves the file
/// with the owner or group it was created with. That is EPERM, or EINVAL in a Linux user
/// namespace (an unprivileged container) that has no mapping for the old file's owner or group.
bool change_owner(int fd, uid_t user, gid_t group) {
    int error = injected_owner_change_error.load();
    if (error == 0) {
        while (::fchown(fd, user, group) != 0) {
            error = errno;
            if (error != EINTR) {
                break;
            }
            error = 0;
        }
    }
    return error == 0 || error == EPERM || error == EINVAL;
}

/// Gives the written file the group, owner and permission bits of the file it replaces, or the
/// bits any new file gets there.
///
/// Group and owner are set apart, since a user who may not give a file away may still give it to
/// one of their groups; both before the mode, so it never opens the file to a group about to
/// change. Values that are right already are left alone, because some file systems refuse even
/// that change.
bool match_destination(int fd, const Destination& destination) {
    constexpr mode_t PERMISSION_BITS = S_IRWXU | S_IRWXG | S_IRWXO;
    struct stat written{};
    if (::fstat(fd, &written) != 0) {
        return false;
    }
    mode_t mode = 0;
    if (destination.existing) {
        const struct stat& old = *destination.existing;
        if (old.st_gid != written.st_gid && !change_owner(fd, static_cast<uid_t>(-1), old.st_gid)) {
            return false;
        }
        if (old.st_uid != written.st_uid && !change_owner(fd, old.st_uid, static_cast<gid_t>(-1))) {
            return false;
        }
        mode = old.st_mode & PERMISSION_BITS;
    } else {
        const std::optional<std::filesystem::perms> fresh = new_file_permissions(destination.path);
        if (!fresh) {
            return false;
        }
        mode = static_cast<mode_t>(*fresh);
    }
    return (written.st_mode & PERMISSION_BITS) == mode || ::fchmod(fd, mode) == 0;
}

/// Replaces the file `path` names with `text`, through a temporary file renamed over it. Returns
/// the path of the replaced file, or nullopt, with the old file as it was, on any failure. That
/// includes a path that came to lead to another place during the write.
std::optional<std::string> replace_file(const std::string& path, const std::string& text) {
    std::optional<Destination> destination = find_destination(path);
    Temporary temporary;
    if (!destination || !temporary.Create(destination->path)) {
        return std::nullopt;
    }
    const int fd = temporary.Descriptor();
    // The mode and owner are those of the file found above, even if another writer replaces or
    // removes it before the rename.
    if (!write_all(fd, text) || !match_destination(fd, *destination) || !sync_file(fd) ||
        !temporary.Close()) {
        return std::nullopt;
    }
    if (const std::function<void()>* hook = before_final_check.load(); hook != nullptr) {
        (*hook)();
    }
    // A change between this check and the rename still goes unnoticed: rename(2) takes only
    // paths, and cannot be told what they must lead to.
    if (!still_names(path, *destination) ||
        ::rename(temporary.Name().c_str(), destination->path.c_str()) != 0) {
        return std::nullopt;
    }
    temporary.Release();
    return std::move(destination->path);
}
#else
using vallis::chem::detail::temporary_path;

/// As on POSIX, but without following links, copying ownership or syncing.
std::optional<std::string> replace_file(const std::string& path, const std::string& text) {
    const std::string temporary = temporary_path(path);
    std::error_code error;
    {
        std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
        if (out) {
            out.write(text.data(), static_cast<std::streamsize>(text.size()));
            out.close();
        }
        if (out.fail()) {
            error = std::make_error_code(std::errc::io_error);
        }
    }
    if (!error) {
        std::filesystem::rename(temporary, path, error);
    }
    if (error) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        return std::nullopt;
    }
    return path;
}
#endif

} // namespace

void write_json(const std::string& path, const AnnotationSet& set,
                const JsonWriteOptions& options) {
    // The document is built first so a failure to encode leaves any existing file alone.
    const std::string text = to_json(set, options);
    std::optional<std::string> written;
    try {
        written = replace_file(path, text);
    } catch (const std::exception&) {
        written.reset();
    }
    if (!written) {
        throw std::runtime_error("cannot write " + path);
    }
#ifndef _WIN32
    // The new file is in place already, and undoing the rename could fail the same way.
    if (const std::string reason = sync_directory_of(*written); !reason.empty()) {
        throw std::runtime_error("wrote " + path + ", but its directory could not be synced (" +
                                 reason + "), so the new file may not survive a crash");
    }
#endif
}

#ifndef _WIN32
// Fault injection for the tests, which declare this themselves; it is not part of the public
// API.
namespace test {

/// Make every ownership change in write_json fail with `error` (an errno value), or behave
/// normally again when it is 0.
void SetOwnerChangeErrorForTesting(int error) noexcept { injected_owner_change_error.store(error); }

/// Make write_json call `hook` between writing the temporary file and its last check of the
/// destination, or nothing again when it is null. The hook must outlive the writes.
void SetBeforeFinalCheckForTesting(const std::function<void()>* hook) noexcept {
    before_final_check.store(hook);
}

} // namespace test
#endif

} // namespace vallis::chem::annotation
