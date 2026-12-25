#ifndef VALLIS_MMPA_ERROR_H
#define VALLIS_MMPA_ERROR_H

#include <stdexcept>
#include <string>

namespace vallis::chem::mmpa {

class MMPAError : public std::runtime_error {
public:
    explicit MMPAError(const std::string& message) : std::runtime_error(message) {}
};

class InvalidMoleculeError : public MMPAError {
public:
    explicit InvalidMoleculeError(const std::string& message) : MMPAError(message) {}
};

class DuplicateIdError : public MMPAError {
public:
    explicit DuplicateIdError(const std::string& message) : MMPAError(message) {}
};

class MissingPropertyError : public MMPAError {
public:
    explicit MissingPropertyError(const std::string& message) : MMPAError(message) {}
};

class FragmentationError : public MMPAError {
public:
    explicit FragmentationError(const std::string& message) : MMPAError(message) {}
};

// Ring perception gave up, as RDKit's own findSSSR does on the same structure.
// There the throw fails sanitization, so Chem.MolFromSmiles returns None and
// mmpdb never fragments the structure; here it is a fragmentation failure
// because the callers that can skip the molecule outright do exactly that.
class RingPerceptionError : public FragmentationError {
public:
    explicit RingPerceptionError(const std::string& message) : FragmentationError(message) {}
};

class EnvironmentFingerprintError : public MMPAError {
public:
    explicit EnvironmentFingerprintError(const std::string& message) : MMPAError(message) {}
};

class InvalidQueryError : public MMPAError {
public:
    explicit InvalidQueryError(const std::string& message) : MMPAError(message) {}
};

class AnalysisStateError : public MMPAError {
public:
    explicit AnalysisStateError(const std::string& message) : MMPAError(message) {}
};

class StorageError : public MMPAError {
public:
    explicit StorageError(const std::string& message) : MMPAError(message) {}
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_ERROR_H
