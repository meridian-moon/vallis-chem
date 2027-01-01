#ifndef VALLIS_DISTANCE_TESTS_DISTANCE_TEST_SUPPORT_H
#define VALLIS_DISTANCE_TESTS_DISTANCE_TEST_SUPPORT_H

#include <cstddef>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <system_error>

#include "vallis/chem/distance/cdist.h"
#include "vallis/chem/distance/comparison.h"
#include "vallis/chem/distance/facts.h"
#include "vallis/chem/distance/pdist.h"
#include "vallis/chem/distance/storage.h"

namespace vallis::chem::distance::test {

/// A path in the temporary directory that no other test process uses, so that
/// builds tested at the same time do not map each other's files. Whatever is
/// there is removed at the end, also when the test fails.
class TempFile {
public:
    explicit TempFile(const std::string& name)
        : path_(std::filesystem::temp_directory_path() /
                ("vallis_distance_" + std::to_string(std::random_device{}()) + "_" + name)) {
        std::filesystem::remove(path_);
    }

    ~TempFile() {
        // A destructor must not throw, and a test that left nothing behind is
        // no error.
        std::error_code ignored;
        std::filesystem::remove(path_, ignored);
    }

    TempFile(const TempFile&) = delete;
    TempFile& operator=(const TempFile&) = delete;
    TempFile(TempFile&&) = delete;
    TempFile& operator=(TempFile&&) = delete;

    const std::filesystem::path& Path() const { return path_; }
    std::string String() const { return path_.string(); }

private:
    std::filesystem::path path_;
};

/// A comparison that knows its orientation, with fixed symmetric values in
/// (0, 1). It stands in for a fingerprint comparison: with ``bulk`` it scores
/// through TryPDist and TryCDist, applying the cutoff itself as such a kernel
/// does, and without it the drivers score pair by pair.
class TableComparison : public Comparison {
public:
    TableComparison(std::size_t n, bool similarity, bool bulk)
        : n_(n), similarity_(similarity), bulk_(bulk) {}

    double Compare(std::size_t i, std::size_t j) override {
        const double distance = static_cast<double>((i + 1) * (j + 1) * 37 % 97) / 100.0;
        return similarity_ ? 1.0 - distance : distance;
    }

    distance::Facts Facts() const override {
        distance::Facts facts;
        facts.is_distance = similarity_ ? Capability::NO : Capability::YES;
        return facts;
    }

    bool TryPDist(StorageBackend& storage, const PDistOptions& options) override {
        if (!bulk_) {
            return false;
        }
        for (std::size_t i = 0; i < n_; ++i) {
            for (std::size_t j = i + 1; j < n_; ++j) {
                storage.Set(i, j, Compare(i, j));
            }
        }
        if (options.progress) {
            options.progress(storage.NumPairs(), storage.NumPairs());
        }
        return true;
    }

    bool TryCDist(std::size_t n_a, double* output, const CDistOptions& options) override {
        if (!bulk_) {
            return false;
        }
        const std::size_t n_b = n_ - n_a;
        for (std::size_t i = 0; i < n_a; ++i) {
            for (std::size_t j = 0; j < n_b; ++j) {
                const double value = Compare(i, n_a + j);
                output[i * n_b + j] = options.cutoff > 0.0 && value > options.cutoff ? 0.0 : value;
            }
        }
        if (options.progress) {
            options.progress(n_a * n_b, n_a * n_b);
        }
        return true;
    }

    std::unique_ptr<Comparison> Clone() const override {
        return std::make_unique<TableComparison>(*this);
    }

    std::size_t Size() const override { return n_; }
    std::string ComparisonName() const override { return "table"; }

private:
    std::size_t n_;
    bool similarity_;
    bool bulk_;
};

} // namespace vallis::chem::distance::test

#endif // VALLIS_DISTANCE_TESTS_DISTANCE_TEST_SUPPORT_H
