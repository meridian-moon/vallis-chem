#pragma once

/// \file format_registry.h
/// \brief Global registry for molecular file format handlers.

#include <memory>
#include <shared_mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "vallis/chem/io/format_handler.h"

namespace vallis::chem::io {

/// \brief Global registry for format handlers.
///
/// FormatRegistry is a thread-safe singleton that manages all registered
/// format handlers and provides lookup by file path or extension.
class FormatRegistry {
public:
    /// \brief Access the global FormatRegistry instance.
    ///
    /// \returns Reference to the singleton FormatRegistry.
    static FormatRegistry& instance();

    // Delete copy and move constructors and assignment operators.
    FormatRegistry(const FormatRegistry&) = delete;
    FormatRegistry& operator=(const FormatRegistry&) = delete;
    FormatRegistry(FormatRegistry&&) = delete;
    FormatRegistry& operator=(FormatRegistry&&) = delete;

    /// \brief Register a new format handler.
    ///
    /// \param handler Unique pointer to the handler to register (ownership transferred).
    void register_handler(std::unique_ptr<FormatHandler> handler);

    /// \brief Look up a format handler by file path.
    ///
    /// Matches against file extensions registered by each handler.
    ///
    /// \param path The file path to match.
    /// \returns Pointer to the matching FormatHandler, or nullptr if not found.
    const FormatHandler* lookup(const std::string& path) const;

    /// \brief Look up a format handler by file extension.
    ///
    /// \param ext The file extension to match (including leading dot, e.g., ".sdf").
    /// \returns Pointer to the matching FormatHandler, or nullptr if not found.
    const FormatHandler* lookup_ext(const std::string& ext) const;

    /// \brief Get metadata for all registered formats.
    ///
    /// \returns A vector of FormatInfo structures for all registered handlers.
    std::vector<FormatInfo> formats() const;

private:
    FormatRegistry() = default;

    mutable std::shared_mutex mutex_;
    std::vector<std::unique_ptr<FormatHandler>> handlers_;

    /// \brief Entry mapping an extension to a handler index.
    struct ExtEntry {
        std::string extension;
        std::size_t handler_index;
    };

    /// \brief Hash map for simple (single-dot) extension lookup — O(1).
    std::unordered_map<std::string, std::size_t> ext_hash_;

    /// \brief Sorted vector for compound (multi-dot) extensions — longest match wins.
    std::vector<ExtEntry> compound_ext_map_;

    /// \brief Single-entry cache: last successful lookup extension.
    mutable std::string cached_ext_;

    /// \brief Single-entry cache: last successful lookup handler.
    mutable const FormatHandler* cached_handler_ = nullptr;
};

} // namespace vallis::chem::io

/// \brief Register a format handler at static initialization time.
///
/// Place this macro at file scope (outside the vallis::chem::io namespace) to automatically
/// register a format handler when the shared library is loaded.
///
/// \param HandlerClass The fully-qualified name of the FormatHandler subclass
///        to instantiate and register.
#define VALLIS_IO_REGISTER_FORMAT(HandlerClass) \
    VALLIS_IO_REGISTER_FORMAT_EXPAND(HandlerClass, __COUNTER__)

// The operand of ## is not macro-expanded, so this extra level makes __COUNTER__
// expand to a number before VALLIS_IO_REGISTER_FORMAT_IMPL pastes it.
#define VALLIS_IO_REGISTER_FORMAT_EXPAND(HandlerClass, uid) \
    VALLIS_IO_REGISTER_FORMAT_IMPL(HandlerClass, uid)

// Registration at static initialization is the design; an exception there
// terminates the process, which is the intended outcome for a broken handler.
#define VALLIS_IO_REGISTER_FORMAT_IMPL(HandlerClass, uid)                \
    namespace {                                                          \
    /* NOLINTNEXTLINE(bugprone-throwing-static-initialization) */        \
    static const bool vallis_io_reg_##uid = [] {                         \
        ::vallis::chem::io::FormatRegistry::instance().register_handler( \
            std::make_unique<HandlerClass>());                           \
        return true;                                                     \
    }();                                                                 \
    }
