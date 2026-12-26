#ifndef VALLIS_CHEM_DETAIL_LAZY_CACHE_H
#define VALLIS_CHEM_DETAIL_LAZY_CACHE_H

#include <memory>
#include <mutex>
#include <utility>

/// \file
/// A value that an object derives from its own state when it is first asked for.
///
/// Used by the descriptor batches and schema for what their Arrow exports need; not a
/// stable API.

namespace vallis::chem::detail {

/// \brief Holds a \p T made on first use and shared by every later one.
///
/// \c Get may be called from several threads at once: one makes the value and the others
/// wait for it. Every other member needs the exclusive access that changing the owning
/// object needs anyway.
///
/// A copy starts empty rather than sharing the value, because an object is copied in
/// order to be changed (see \c detach in src/detail/copy_on_write.h), and because the
/// original may be filling its cache on another thread meanwhile: the copy never reads
/// the original's state.
template <typename T>
class LazyCache {
public:
    LazyCache() = default;
    LazyCache(const LazyCache& /*other*/) noexcept {}
    LazyCache(LazyCache&& other) noexcept : value_(std::move(other.value_)) {}
    LazyCache& operator=(const LazyCache& other) noexcept {
        if (this != &other) {
            value_.reset();
        }
        return *this;
    }
    LazyCache& operator=(LazyCache&& other) noexcept {
        value_ = std::move(other.value_);
        return *this;
    }
    ~LazyCache() = default;

    /// \brief Return the value, calling \p make for it when there is none.
    ///
    /// The value never changes; a caller may hold it past a \c Clear. When \p make throws,
    /// the cache stays empty, so the next call tries again.
    ///
    /// \throws: Whatever \p make throws.
    template <typename Make>
    std::shared_ptr<const T> Get(Make&& make) const {
        const std::scoped_lock lock(mutex_);
        if (value_ == nullptr) {
            value_ = std::make_shared<const T>(std::forward<Make>(make)());
        }
        return value_;
    }

    /// \brief Forget the value; those who hold it keep it.
    ///
    /// Takes no lock, since the owning object is about to change and so is not shared.
    void Clear() noexcept { value_.reset(); }

private:
    mutable std::mutex mutex_;
    mutable std::shared_ptr<const T> value_;
};

} // namespace vallis::chem::detail

#endif // VALLIS_CHEM_DETAIL_LAZY_CACHE_H
