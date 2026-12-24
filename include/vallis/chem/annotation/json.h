/// \file json.h
/// \brief Reading and writing annotation sets as JSON documents.
#pragma once

#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/mime.h"

#include <string>
#include <vector>

namespace vallis::chem::annotation {

/// \brief The value of the ``schema`` key of every document.
constexpr const char* ANNOTATION_JSON_SCHEMA = "vallis.annotations";
/// \brief The newest ``schema_version`` this library reads and the one it writes.
constexpr int ANNOTATION_JSON_SCHEMA_VERSION = 1;

/// \brief What to write and which annotations to leave out.
///
/// An annotation is written when it passes every non-empty filter. Reference
/// sequences and sequence maps are written whatever the filters say.
struct JsonWriteOptions {
    std::vector<std::string> kinds;        ///< Keep annotations of these kinds.
    std::vector<std::string> types;        ///< Keep annotations of these types.
    std::vector<std::string> tags_any;     ///< Keep annotations with at least one of these tags.
    std::vector<std::string> tags_exclude; ///< Drop annotations with any of these tags.
    std::vector<std::string> sources;      ///< Keep annotations from these provenance sources.
    bool include_molecules = true;         ///< False writes molecule values as omitted markers.
    MoleculeFormat molecule_format = MoleculeFormat::OEB;
    bool include_blobs = true; ///< False writes blob values as omitted markers.
    bool include_references = true;
    bool include_sequence_maps = true;
    bool include_provenance = true; ///< Applies to annotations, not to reference sequences.
    int indent = -1;                ///< Negative writes compact JSON.
};

/// \brief Write the set as a JSON document.
/// \throws std::invalid_argument when text is not valid UTF-8, a list value is nested deeper
///         than the reader accepts, or a molecule cannot be written in the chosen format.
std::string to_json(const AnnotationSet& set, const JsonWriteOptions& options = JsonWriteOptions());

/// \brief Read a document written by to_json.
///
/// The set is built aside and returned only when the whole document is valid.
/// \throws std::invalid_argument with a message that starts with the JSON path of the
///         problem, such as ``annotations[3].targets[0].form: ``.
AnnotationSet from_json(const std::string& text);

/// \brief Write the set to a file.
///
/// The document goes to a temporary file in the target's directory, readable by its owner only,
/// which is flushed to disk and renamed over the target. A write that fails leaves an existing
/// file unchanged and no temporary file behind, unless the directory or one above it was renamed
/// during the write; the temporary file then stays in the directory. The directory must be
/// writable; a read-only file in it is replaced and stays read-only.
///
/// On POSIX, when several writers write the same path at once, the last one wins and the file is
/// always one complete document. The target is checked again just before the rename. The write
/// fails when ``path`` has come to lead to another place since it began, because a link or a
/// directory was changed, or to something other than a regular file. Another file at the same
/// place, or none, is no failure; the new file still takes its permissions and owner from what was
/// there at the start. A change in the moment between that check and the rename is not seen.
///
/// On POSIX a symbolic link at ``path`` stays in place and the file it names is replaced, or
/// created when it does not exist. The new file keeps the replaced file's permission bits, and
/// its owner and group where the process may set them. One it may not set is what any new file
/// there gets: the writer as owner, and as group the writer's own, or the directory's on macOS and
/// in a setgid directory. The permission bits stay the same, so a group that could not read the
/// old file may then be able to read the new one. ACLs, extended attributes and hard links are
/// not kept. A new file gets the permissions any new file does, which an empty probe file created
/// beside it for a moment shows. The directory is flushed after the rename. On Windows a link is
/// itself replaced, and nothing is flushed.
/// \throws std::runtime_error with ``"cannot write <path>"`` when the file cannot be written, or
///         when ``path`` names something other than a regular file or, on POSIX, came to lead to
///         another place during the write. On POSIX also, with another message, when the new file
///         is in place but its directory cannot be flushed to disk, so the file may not survive a
///         crash.
void write_json(const std::string& path, const AnnotationSet& set,
                const JsonWriteOptions& options = JsonWriteOptions());

/// \brief Read a file written by write_json.
/// \throws std::runtime_error with ``"cannot read <path>"`` when the file cannot be read.
AnnotationSet read_json(const std::string& path);

} // namespace vallis::chem::annotation
