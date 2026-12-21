/// \file registry.h
/// \brief The registry of annotation kinds and their validators.
#pragma once

#include "vallis/chem/annotation/annotation.h"

#include <functional>
#include <shared_mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::annotation {

/// \brief Maps a kind name to the function that validates annotations of that kind.
///
/// The built-in kinds are registered in the constructor rather than by static
/// initializers in other files, which a static library could drop. Access is
/// guarded so other modules may register kinds while annotations are validated.
class KindRegistry {
public:
    using Validator = std::function<void(const Annotation&)>;

    static KindRegistry& Instance();

    KindRegistry(const KindRegistry&) = delete;
    KindRegistry& operator=(const KindRegistry&) = delete;

    /// \brief Add a kind; throws std::logic_error when it is already registered.
    void Register(const std::string& kind, Validator validator);
    bool IsRegistered(const std::string& kind) const;
    /// \brief Run the validator of the annotation's kind; a no-op for an unregistered kind.
    void Validate(const Annotation& annotation) const;
    /// \brief The registered kinds in sorted order.
    std::vector<std::string> Kinds() const;

private:
    KindRegistry();

    mutable std::shared_mutex mutex_;
    std::unordered_map<std::string, Validator> validators_;
};

} // namespace vallis::chem::annotation
