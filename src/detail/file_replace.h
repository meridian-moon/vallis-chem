#ifndef VALLIS_CHEM_SRC_DETAIL_FILE_REPLACE_H
#define VALLIS_CHEM_SRC_DETAIL_FILE_REPLACE_H

/// \file
/// Steps for replacing a file through a temporary file beside it, shared by io's
/// write_table and annotation's write_json. Not installed.
///
/// Each step reports its failure and throws nothing of its own, so each writer raises
/// its own exception type and message.

#include <filesystem>
#include <optional>
#include <string>

namespace vallis::chem::detail {

/// \brief The filesystem path for a UTF-8 path string.
///
/// On POSIX this is the bytes as given; on Windows a plain std::string would be read in
/// the ANSI code page instead.
std::filesystem::path filesystem_path(const std::string& path);

/// \brief A fresh name for a temporary file beside \p path.
///
/// The name is \p path plus `.`, eight hex digits and `.tmp`, thirteen characters in all,
/// so a target name near the file system's 255-byte limit still leaves room. It is in the
/// target's directory, so renaming it over the target never crosses filesystems. The
/// random part keeps concurrent writers, in this process or others, from choosing the same
/// name; the counter mixed into it separates writers in this process should the random
/// device repeat. A clash that remains is caught by create_beside.
std::string temporary_path(const std::string& path);

/// \brief A file create_beside created: its name and, on POSIX, its open descriptor (-1 on
/// Windows, where the writer opens it by name).
struct NewFile {
    std::string name;
    int descriptor = -1;
};

/// \brief Who may access a file create_beside creates.
enum class Access {
    OWNER_ONLY, ///< Mode 0600 (less the umask).
    DEFAULT     ///< Whatever any new file gets: 0666 less the umask, or the directory's ACL.
};

/// \brief Create an empty file under a fresh temporary_path name of \p path.
///
/// O_EXCL makes sure the name is new, so two writers never share a file; a taken name is
/// retried with another. On Windows \p access is ignored, because a file there takes its
/// access from the directory.
/// \returns 0 with \p file set, or the errno value of the failure with \p file.name the
///     last name tried.
int create_beside(const std::string& path, Access access, NewFile& file);

#ifndef _WIN32
/// \brief The permission bits a file newly created beside \p path gets, or nullopt.
///
/// This is 0666 less the umask, or what the directory's default ACL gives. Rather than
/// computing it, an empty probe file is created beside \p path and its mode read back, so
/// the kernel applies the same rules it would to any new file. Reading the umask instead
/// would mean setting it (umask(2) only sets), which changes it for a moment for every
/// thread in the process.
std::optional<std::filesystem::perms> new_file_permissions(const std::string& path);

/// \brief Flush the directory holding \p path to disk, so a rename into it survives a
/// crash.
///
/// Two failures are skipped, because no caller could do better: a directory the process may
/// write but not read (open fails with EACCES or EPERM), and a file system that cannot sync
/// a directory (fsync fails with EINVAL, ENOTSUP or EOPNOTSUPP). There the rename is not
/// made durable.
/// \returns An empty string, or the reason the directory could not be synced.
std::string sync_directory_of(const std::string& path);
#endif

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_SRC_DETAIL_FILE_REPLACE_H
