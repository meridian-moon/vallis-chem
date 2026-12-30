#pragma once

/// \file mol_range.h
/// \brief Range-based interface for streaming molecules.

#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include <oechem.h>
#include <oegrid.h>

#include "vallis/chem/io/format_handler.h"

namespace vallis::chem::io {

template <typename T>
class TypedReader;
class GridReader;

/// \brief A range representing a stream of molecules.
///
/// Reader provides a C++ range interface (begin/end) over a Source,
/// enabling range-based for loops and functional pipeline operations.
class Reader {
public:
    /// \brief Construct a Reader from a Source.
    ///
    /// \param source Unique pointer to the Source (ownership transferred).
    explicit Reader(std::unique_ptr<Source> source);

    // Move constructor and assignment.
    Reader(Reader&&) noexcept;
    Reader& operator=(Reader&&) noexcept;

    // Delete copy constructor and assignment.
    Reader(const Reader&) = delete;
    Reader& operator=(const Reader&) = delete;

    /// \brief Sentinel type for range-based iteration.
    struct Sentinel {};

    /// \brief Iterator for streaming molecules from a Source.
    ///
    /// This is an input iterator that reads molecules one at a time.
    class Iterator {
    public:
        using value_type = OEChem::OEMol;
        using reference = OEChem::OEMol&;
        using pointer = OEChem::OEMol*;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator();

        reference operator*();
        pointer operator->();
        Iterator& operator++();

        bool operator==(const Sentinel&) const;
        bool operator!=(const Sentinel& s) const;

    private:
        friend class Reader;

        Iterator(Source* source, std::uint64_t* reported);

        Source* source_ = nullptr;
        std::uint64_t* reported_ = nullptr;
        OEChem::OEMol mol_;
        bool done_ = true;
    };

    /// \brief Return an iterator to the first molecule.
    ///
    /// \returns Iterator positioned at the first molecule.
    Iterator begin();

    /// \brief Return a sentinel representing the end of the range.
    ///
    /// \returns Sentinel value for end-of-range comparison.
    Sentinel end() const;

    /// \brief Read the next molecule into a caller-owned molecule (zero-copy).
    ///
    /// Forwards the caller's reference to the underlying source, so the
    /// dynamic type selects the correct read behavior (an OEMol reads
    /// multi-conformer, an OEGraphMol single-conformer).
    ///
    /// \param mol The molecule to populate.
    /// \returns true if a molecule was read, false if the source is exhausted or null.
    bool ReadInto(OEChem::OEMolBase& mol);

    /// Reads one molecule, reporting why the read stopped.
    /// \returns OK with mol populated, END_OF_STREAM, or RECORD_ERROR.
    VALLIS_IO_HOT ReadResult TryReadInto(OEChem::OEMolBase& mol);

    /// \returns True if the underlying source can skip a malformed record.
    [[nodiscard]] bool CanResynchronize() const;

    /// \brief The zero-based source position of the record this reader last
    /// reported.
    ///
    /// The index is taken when the Source reports a record, that is when a
    /// read comes back as ReadStatus::OK or ReadStatus::RECORD_ERROR, through
    /// any entry point (iteration, ReadInto, TryReadInto). It is a position
    /// in the source, not a count of records the caller got to use: if a
    /// later step fails on a reported record (grid wrapping, OEB hand-off,
    /// batch conversion), the index is not given back, so the next record
    /// still carries its own source position. END_OF_STREAM takes none, and
    /// neither does a read whose Source throws, because that consumes
    /// nothing. A record that OEChem skips internally is never seen by the
    /// reader, so it takes no index either.
    ///
    /// The count is the reader's own, so a Reader made by filter() or
    /// transform() numbers the records it passes on, and As<T>() and
    /// WithGrids() start their views from zero.
    ///
    /// \returns The index of the last reported record.
    /// \throws std::logic_error If no record has been reported yet.
    [[nodiscard]] std::uint64_t RecordIndex() const;

    /// \returns How many records the Source has reported (0 before the
    /// first), counted as for RecordIndex().
    [[nodiscard]] std::uint64_t RecordsReported() const;

    /// \brief Read the next molecule and up to grids.size() caller-owned grids.
    ///
    /// Distinct from ReadInto(mol): this fills grids alongside the molecule.
    /// Fills min(grids.size(), N) grids; leaves extras untouched; skips surplus
    /// file grids. \param num_grids (if non-null) receives N, the file's grid
    /// count for this record.
    ///
    /// \returns true while records remain, false at end-of-stream (same
    /// truthiness as ReadInto(mol), so `while (ReadInto(mol, grids, &n))`
    /// terminates correctly).
    bool ReadInto(OEChem::OEMolBase& mol, const std::vector<OESystem::OEScalarGrid*>& grids,
                  int* num_grids = nullptr);

    /// \brief Return a view that yields (molecule, all-N-grids) per record.
    ///
    /// Moves the underlying Source into the returned view (like As<T>()).
    /// Only valid directly on a read(...) range — filter/transform produce
    /// molecule-only ranges that report N=0.
    ///
    /// \returns A GridReader over the moved source.
    GridReader WithGrids();

    /// \brief Return a typed view that yields molecules of type T.
    ///
    /// Moves the underlying Source into the returned view, leaving this
    /// Reader empty (safe for the read("x").As<OEMol>() temporary idiom).
    /// T must be convertible to OEChem::OEMolBase& (e.g. OEMol, OEGraphMol,
    /// OEQMol).
    ///
    /// \tparam T The molecule type to read into.
    /// \returns A TypedReader<T> over the moved source.
    template <typename T>
    TypedReader<T> As();

private:
    std::unique_ptr<Source> ReleaseSource();

    friend Reader filter(Reader&&, std::function<bool(const OEChem::OEMolBase&)>);
    friend Reader transform(Reader&&, std::function<void(OEChem::OEMolBase&)>);

    std::unique_ptr<Source> source_;
    // Heap-held so an Iterator's pointer to it survives moving the Reader,
    // as its pointer to the source does.
    std::unique_ptr<std::uint64_t> reported_ = std::make_unique<std::uint64_t>(0);
};

/// \brief A typed view over a Source that yields molecules of type T.
///
/// T must be convertible to OEChem::OEMolBase& (verified via static_assert).
/// The iterator reuses a single T buffer, mirroring Reader::Iterator.
template <typename T>
class TypedReader {
    static_assert(std::is_convertible_v<T&, OEChem::OEMolBase&>,
                  "TypedReader<T>: T must be convertible to OEChem::OEMolBase&");
    static_assert(std::is_default_constructible_v<T>,
                  "TypedReader<T>: T must be default-constructible");

public:
    explicit TypedReader(std::unique_ptr<Source> source) : source_(std::move(source)) {}

    TypedReader(TypedReader&&) noexcept = default;
    TypedReader& operator=(TypedReader&&) noexcept = default;
    TypedReader(const TypedReader&) = delete;
    TypedReader& operator=(const TypedReader&) = delete;

    struct Sentinel {};

    class Iterator {
    public:
        using value_type = T;
        using reference = T&;
        using pointer = T*;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator() = default;

        reference operator*() { return mol_; }
        pointer operator->() { return &mol_; }
        Iterator& operator++() {
            OEChem::OEMolBase& ref = mol_; // rely on operator OEMolBase&()
            done_ = !source_ || !source_->Next(ref);
            return *this;
        }
        bool operator==(const Sentinel&) const { return done_; }
        bool operator!=(const Sentinel& s) const { return !(*this == s); }

    private:
        friend class TypedReader;

        explicit Iterator(Source* source) : source_(source), done_(false) { ++(*this); }

        Source* source_ = nullptr;
        T mol_;
        bool done_ = true;
    };

    Iterator begin() { return Iterator(source_.get()); }
    Sentinel end() const { return Sentinel{}; }

private:
    std::unique_ptr<Source> source_;
};

template <typename T>
TypedReader<T> Reader::As() {
    return TypedReader<T>(ReleaseSource());
}

/// \brief A view over a Source that yields (molecule, grids) per record.
///
/// The iterator calls Source::Next(mol, grids) — the owned-grid overload —
/// which resizes the grid vector to N and fills all N, so the view never needs
/// to know N in advance.
class GridReader {
public:
    using Value = std::pair<OEChem::OEMol, std::vector<OESystem::OEScalarGrid>>;

    explicit GridReader(std::unique_ptr<Source> source) : source_(std::move(source)) {}

    GridReader(GridReader&&) noexcept = default;
    GridReader& operator=(GridReader&&) noexcept = default;
    GridReader(const GridReader&) = delete;
    GridReader& operator=(const GridReader&) = delete;

    struct Sentinel {};

    class Iterator {
    public:
        using value_type = Value;
        using reference = Value&;
        using pointer = Value*;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator() = default;

        reference operator*() { return value_; }
        pointer operator->() { return &value_; }
        Iterator& operator++() {
            done_ = !source_ || !source_->Next(value_.first, value_.second);
            return *this;
        }
        bool operator==(const Sentinel&) const { return done_; }
        bool operator!=(const Sentinel& s) const { return !(*this == s); }

    private:
        friend class GridReader;
        explicit Iterator(Source* source) : source_(source), done_(false) { ++(*this); }
        Source* source_ = nullptr;
        Value value_;
        bool done_ = true;
    };

    Iterator begin() { return Iterator(source_.get()); }
    Sentinel end() const { return Sentinel{}; }

private:
    std::unique_ptr<Source> source_;
};

} // namespace vallis::chem::io
