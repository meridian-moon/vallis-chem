#include "vallis/chem/fingerprint/fingerprint.h"

#include "vallis/chem/detail/pool_mode.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/generator.h"

#include <stdexcept>
#include <string>
#include <utility>

#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace vallis::chem::fingerprint {

namespace {

/// \p width names the indices of the missing form: "32-bit" or "64-bit".
[[noreturn]] void throw_no_unfolded_count_form(const Generator& generator, const char* width) {
    std::string name = generator.BinarySpec().source_type;
    if (name.empty()) {
        name = "generator";
    }
    throw std::logic_error(name + " has no " + width + " unfolded count form");
}

} // namespace

// The generators' shared base anchors its vtable here, beside the fingerprint types
// it returns.
Generator::~Generator() = default;

CountFingerprint Generator::SparseCount(const OEChem::OEMolBase& /*mol*/) const {
    throw_no_unfolded_count_form(*this, "32-bit");
}

fingerprint::Spec Generator::SparseCountSpec() const {
    throw_no_unfolded_count_form(*this, "32-bit");
}

CountFingerprint64 Generator::SparseCount64(const OEChem::OEMolBase& /*mol*/) const {
    throw_no_unfolded_count_form(*this, "64-bit");
}

fingerprint::Spec Generator::SparseCount64Spec() const {
    throw_no_unfolded_count_form(*this, "64-bit");
}

bool Generator::RunsOpenEyeCode() const { return false; }

bool detail::build_stays_on_calling_thread(const Generator& generator, unsigned int pool_mode) {
    return generator.RunsOpenEyeCode() && !chem::detail::pool_is_thread_safe(pool_mode);
}

namespace {

constexpr std::uint64_t BITS_PER_WORD = 64;

std::uint64_t count_bits(std::uint64_t word) {
#if defined(_MSC_VER)
    return static_cast<std::uint64_t>(__popcnt64(word));
#elif defined(__clang__) || defined(__GNUC__)
    return static_cast<std::uint64_t>(__builtin_popcountll(static_cast<unsigned long long>(word)));
#else
    std::uint64_t count = 0;
    while (word != 0) {
        word &= word - 1;
        ++count;
    }
    return count;
#endif
}

std::uint64_t count_words(const std::vector<std::uint64_t>& words) {
    std::uint64_t count = 0;
    for (const auto word : words) {
        count += count_bits(word);
    }
    return count;
}

fingerprint::Spec validate_binary_spec(fingerprint::Spec spec) {
    if (spec.value_type != ValueType::BINARY) {
        throw std::invalid_argument("Fingerprint supports binary fingerprints only.");
    }
    return spec;
}

} // namespace

bool operator==(const fingerprint::Spec& lhs, const fingerprint::Spec& rhs) {
    return lhs.size_bits == rhs.size_bits && lhs.value_type == rhs.value_type &&
           lhs.source_name == rhs.source_name && lhs.source_type == rhs.source_type &&
           lhs.source_version == rhs.source_version && lhs.parameters == rhs.parameters &&
           lhs.has_source_type_id == rhs.has_source_type_id &&
           (!lhs.has_source_type_id || lhs.source_type_id == rhs.source_type_id);
}

bool operator!=(const fingerprint::Spec& lhs, const fingerprint::Spec& rhs) {
    return !(lhs == rhs);
}

std::size_t dense_word_count(std::uint64_t size_bits) {
    return static_cast<std::size_t>((size_bits / BITS_PER_WORD) +
                                    (size_bits % BITS_PER_WORD != 0 ? 1 : 0));
}

Fingerprint::Fingerprint(fingerprint::Spec spec)
    : spec_(validate_binary_spec(std::move(spec))),
      words_(dense_word_count(spec_.size_bits), 0ULL) {}

Fingerprint::Fingerprint(fingerprint::Spec spec, std::vector<std::uint64_t> words)
    : spec_(std::move(spec)), words_(std::move(words)) {
    ValidateBinarySpec();
    if (words_.size() != dense_word_count(spec_.size_bits)) {
        throw std::invalid_argument("Fingerprint word count does not match size_bits.");
    }
    MaskUnusedBits();
    popcount_ = count_words(words_);
}

const fingerprint::Spec& Fingerprint::Spec() const { return spec_; }

std::uint64_t Fingerprint::SizeBits() const { return spec_.size_bits; }

std::size_t Fingerprint::WordCount() const { return words_.size(); }

const std::vector<std::uint64_t>& Fingerprint::Words() const { return words_; }

const std::uint64_t* Fingerprint::WordData() const {
    if (words_.empty()) {
        return nullptr;
    }
    return words_.data();
}

std::uint64_t Fingerprint::WordDataAddress() const {
    const auto* data = WordData();
    if (data == nullptr) {
        return 0;
    }
    return static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(data));
}

std::uint64_t Fingerprint::Word(std::size_t word_index) const {
    CheckWordIndex(word_index);
    return words_[word_index];
}

void Fingerprint::SetWord(std::size_t word_index, std::uint64_t value) {
    CheckWordIndex(word_index);
    const auto old_word = words_[word_index];
    words_[word_index] = value;
    if (word_index + 1 == words_.size()) {
        MaskUnusedBits();
    }
    popcount_ -= count_bits(old_word);
    popcount_ += count_bits(words_[word_index]);
}

void Fingerprint::SetBit(std::uint64_t index) {
    CheckBitIndex(index);
    auto& word = words_[index / BITS_PER_WORD];
    const auto mask = 1ULL << (index % BITS_PER_WORD);
    if ((word & mask) == 0ULL) {
        word |= mask;
        ++popcount_;
    }
}

void Fingerprint::ClearBit(std::uint64_t index) {
    CheckBitIndex(index);
    auto& word = words_[index / BITS_PER_WORD];
    const auto mask = 1ULL << (index % BITS_PER_WORD);
    if ((word & mask) != 0ULL) {
        word &= ~mask;
        --popcount_;
    }
}

bool Fingerprint::TestBit(std::uint64_t index) const {
    CheckBitIndex(index);
    return (words_[index / BITS_PER_WORD] & (1ULL << (index % BITS_PER_WORD))) != 0;
}

std::uint64_t Fingerprint::CountOnBits() const { return popcount_; }

void Fingerprint::MaskUnusedBits() {
    const auto used_bits = spec_.size_bits % BITS_PER_WORD;
    if (used_bits == 0 || words_.empty()) {
        return;
    }

    const auto final_word_mask = (1ULL << used_bits) - 1ULL;
    words_.back() &= final_word_mask;
}

void Fingerprint::ValidateBinarySpec() const {
    if (spec_.value_type != ValueType::BINARY) {
        throw std::invalid_argument("Fingerprint supports binary fingerprints only.");
    }
}

void Fingerprint::CheckBitIndex(std::uint64_t index) const {
    if (index >= spec_.size_bits) {
        throw std::out_of_range("Fingerprint bit index is out of range.");
    }
}

void Fingerprint::CheckWordIndex(std::size_t word_index) const {
    if (word_index >= words_.size()) {
        throw std::out_of_range("Fingerprint word index is out of range.");
    }
}

bool operator==(const fingerprint::Fingerprint& lhs, const fingerprint::Fingerprint& rhs) {
    return lhs.Spec() == rhs.Spec() && lhs.Words() == rhs.Words();
}

bool operator!=(const fingerprint::Fingerprint& lhs, const fingerprint::Fingerprint& rhs) {
    return !(lhs == rhs);
}

} // namespace vallis::chem::fingerprint
