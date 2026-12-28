/// \file arrow.cpp
/// \brief Arrow export of the mmpa result lists.
///
/// Each list exports one record batch whose columns are the keys of its
/// ``to_dicts()`` rows, in their order and typed as their values: integers
/// int64 (uint64 for the 64-bit IDs), floats double, text large_string, None a
/// null. The rows are objects, not columns, so unlike the fingerprint batches'
/// export this one copies each column once into storage the stream owns.

#include "arrow_export.h"
#include "vallis/chem/mmpa/kramer.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/rule_environment_statistics.h"
#include "vallis/chem/mmpa/series.h"
#include "vallis/chem/mmpa/series_query.h"
#include "vallis/chem/mmpa/statistics.h"
#include "vallis/chem/mmpa/transform.h"
#include "vallis/chem/mmpa/transform_application.h"
#include "vallis/chem/mmpa/transform_query.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace vallis::chem::mmpa {
namespace {

using chem::detail::ArrowExportNode;
using chem::detail::non_null_buffer;

template <typename T>
struct IsOptional : std::false_type {};
template <typename T>
struct IsOptional<std::optional<T>> : std::true_type {};

/// Whether a cell of type \p T may be null: whether it is a std::optional.
template <typename T>
constexpr bool IS_NULLABLE = IsOptional<std::remove_cvref_t<T>>::value;

/// The validity bitmap of a column, allocated at its first null.
class Validity {
public:
    explicit Validity(std::size_t rows) : rows_(rows) {}

    void SetNull(std::size_t row) {
        if (!bits_) {
            bits_ = std::make_shared<std::vector<std::uint8_t>>((rows_ + 7) / 8, 0xFF);
        }
        (*bits_)[row / 8] &= static_cast<std::uint8_t>(~(1U << (row % 8)));
        ++nulls_;
    }

    const void* Buffer() const { return bits_ ? bits_->data() : nullptr; }
    std::int64_t Nulls() const { return nulls_; }
    const std::shared_ptr<std::vector<std::uint8_t>>& Bits() const { return bits_; }

private:
    std::size_t rows_;
    std::int64_t nulls_ = 0;
    std::shared_ptr<std::vector<std::uint8_t>> bits_;
};

/// The (row, position) of each item of a list column, in order.
using ItemIndex = std::vector<std::pair<std::size_t, std::size_t>>;

/// The columns of one table, built one at a time, and the storage their buffers
/// point into.
///
/// Each Add method takes the column's name and a function of the row index
/// that returns the row's value, or a std::optional of it when the column may
/// be null.
class Table {
public:
    explicit Table(std::size_t rows) : rows_(rows) {}

    template <typename Value>
    void AddInt64(std::string name, Value value) {
        AddFixed<std::int64_t>(std::move(name), "l", value);
    }

    template <typename Value>
    void AddUInt64(std::string name, Value value) {
        AddFixed<std::uint64_t>(std::move(name), "L", value);
    }

    template <typename Value>
    void AddDouble(std::string name, Value value) {
        AddFixed<double>(std::move(name), "g", value);
    }

    /// A bool column, bit-packed.
    template <typename Value>
    void AddBool(std::string name, Value value) {
        auto bits = std::make_shared<std::vector<std::uint8_t>>((rows_ + 7) / 8, 0);
        Validity validity(rows_);
        for (std::size_t row = 0; row < rows_; ++row) {
            const auto cell = value(row);
            bool set = false;
            if constexpr (IS_NULLABLE<decltype(cell)>) {
                if (!cell) {
                    validity.SetNull(row);
                    continue;
                }
                set = *cell;
            } else {
                set = cell;
            }
            if (set) {
                (*bits)[row / 8] |= static_cast<std::uint8_t>(1U << (row % 8));
            }
        }
        Push(std::move(name), "b", IsNullable<Value>(), validity, {non_null_buffer(bits->data())},
             {}, bits);
    }

    /// A large_string column; \p value returns something a std::string_view binds to,
    /// valid until the next call.
    template <typename Value>
    void AddString(std::string name, Value value) {
        auto offsets = std::make_shared<std::vector<std::int64_t>>(rows_ + 1, 0);
        auto chars = std::make_shared<std::string>();
        Validity validity(rows_);
        for (std::size_t row = 0; row < rows_; ++row) {
            decltype(auto) cell = value(row);
            if constexpr (IS_NULLABLE<decltype(cell)>) {
                if (cell) {
                    chars->append(std::string_view(*cell));
                } else {
                    validity.SetNull(row);
                }
            } else {
                chars->append(std::string_view(cell));
            }
            (*offsets)[row + 1] = static_cast<std::int64_t>(chars->size());
        }
        Push(std::move(name), "U", IsNullable<Value>(), validity,
             {offsets->data(), non_null_buffer(chars->data())}, {}, offsets, chars);
    }

    /// A large_list column: \p count gives each row's number of items, or
    /// std::nullopt for a null list, and \p fill adds the one item column,
    /// named "item", to a table of every row's items, which \p fill reads
    /// through the (row, position) of each.
    template <typename Count, typename Fill>
    void AddList(std::string name, Count count, Fill fill) {
        auto offsets = std::make_shared<std::vector<std::int64_t>>(rows_ + 1, 0);
        Validity validity(rows_);
        ItemIndex items;
        for (std::size_t row = 0; row < rows_; ++row) {
            const auto cell = count(row);
            std::size_t size = 0;
            if constexpr (IS_NULLABLE<decltype(cell)>) {
                if (cell) {
                    size = *cell;
                } else {
                    validity.SetNull(row);
                }
            } else {
                size = cell;
            }
            for (std::size_t position = 0; position < size; ++position) {
                items.emplace_back(row, position);
            }
            (*offsets)[row + 1] = static_cast<std::int64_t>(items.size());
        }
        Table values(items.size());
        fill(values, items);
        Push(std::move(name), "+L", IsNullable<Count>(), validity, {offsets->data()},
             values.TakeColumns(), offsets);
        Adopt(std::move(values));
    }

    /// A struct column whose fields \p fill adds to a table of the same rows.
    template <typename Fill>
    void AddStruct(std::string name, Fill fill) {
        Table fields(rows_);
        fill(fields);
        Push(std::move(name), "+s", false, Validity(rows_), {}, fields.TakeColumns());
        Adopt(std::move(fields));
    }

    /// Export the columns as a stream of one record batch.
    io::ArrowStream Export() && {
        return chem::detail::export_arrow_stream(
            std::move(columns_), static_cast<std::int64_t>(rows_),
            chem::detail::encode_arrow_metadata({}), std::move(owners_));
    }

private:
    template <typename Value>
    static constexpr bool IsNullable() {
        return IS_NULLABLE<std::invoke_result_t<Value&, std::size_t>>;
    }

    template <typename T, typename Value>
    void AddFixed(std::string name, const char* format, Value value) {
        auto data = std::make_shared<std::vector<T>>(rows_, T{});
        Validity validity(rows_);
        for (std::size_t row = 0; row < rows_; ++row) {
            const auto cell = value(row);
            if constexpr (IS_NULLABLE<decltype(cell)>) {
                if (cell) {
                    (*data)[row] = static_cast<T>(*cell);
                } else {
                    validity.SetNull(row);
                }
            } else {
                (*data)[row] = static_cast<T>(cell);
            }
        }
        Push(std::move(name), format, IsNullable<Value>(), validity,
             {non_null_buffer(data->data())}, {}, data);
    }

    /// Add a column: its validity bitmap goes first in the buffer list, and
    /// \p storage is what the other buffers point into.
    template <typename... Storage>
    void Push(std::string name, const char* format, bool nullable, const Validity& validity,
              std::vector<const void*> buffers, std::vector<ArrowExportNode> children,
              const std::shared_ptr<Storage>&... storage) {
        ArrowExportNode node;
        node.name = std::move(name);
        node.format = format;
        node.length = static_cast<std::int64_t>(rows_);
        node.buffers.reserve(buffers.size() + 1);
        node.buffers.push_back(validity.Buffer());
        node.buffers.insert(node.buffers.end(), buffers.begin(), buffers.end());
        node.children = std::move(children);
        node.null_count = validity.Nulls();
        node.nullable = nullable;
        // The columns are a to_dicts() row's keys, and setting a key a dict
        // has already keeps its place and replaces its value: a delta property
        // named heavy_atom gives heavy_atom_delta, a pair column. The replaced
        // column's storage stays owned until the stream is released.
        const auto existing = std::find_if(
            columns_.begin(), columns_.end(),
            [&node](const ArrowExportNode& column) { return column.name == node.name; });
        if (existing != columns_.end()) {
            *existing = std::move(node);
        } else {
            columns_.push_back(std::move(node));
        }
        if (validity.Bits()) {
            owners_.push_back(validity.Bits());
        }
        (owners_.push_back(storage), ...);
    }

    std::vector<ArrowExportNode> TakeColumns() { return std::move(columns_); }

    void Adopt(Table&& other) {
        owners_.insert(owners_.end(), std::make_move_iterator(other.owners_.begin()),
                       std::make_move_iterator(other.owners_.end()));
    }

    std::size_t rows_;
    std::vector<ArrowExportNode> columns_;
    std::vector<std::shared_ptr<const void>> owners_;
};

/// The value of a member of a row's Kramer result, null when the row has none.
template <typename Member, typename KramerOf>
auto kramer_member(KramerOf kramer_of, Member KramerResult::* member) {
    return [kramer_of, member](std::size_t row) {
        const KramerResult* kramer = kramer_of(row);
        using Value = std::remove_cvref_t<Member>;
        if constexpr (IS_NULLABLE<Value>) {
            return kramer != nullptr ? kramer->*member : Value{};
        } else {
            return kramer != nullptr ? std::optional<Value>(kramer->*member) : std::nullopt;
        }
    };
}

/// The KRAMER_FIELDS columns, in their order, when any row has a Kramer result;
/// \p kramer_of returns a row's result or null.
template <typename KramerOf>
void add_kramer_columns(Table& table, std::size_t rows, KramerOf kramer_of) {
    bool any = false;
    for (std::size_t row = 0; row < rows && !any; ++row) {
        any = kramer_of(row) != nullptr;
    }
    if (!any) {
        return;
    }
    static_assert(KRAMER_FIELDS.size() == 11, "one column per KRAMER_FIELDS name");
    const auto field = [](std::size_t i) { return std::string(KRAMER_FIELDS[i]); };
    table.AddDouble(field(0), kramer_member(kramer_of, &KramerResult::sigma_exp));
    table.AddDouble(field(1), kramer_member(kramer_of, &KramerResult::experimental_se));
    table.AddDouble(field(2),
                    kramer_member(kramer_of, &KramerResult::minimum_significant_difference));
    table.AddBool(field(3), kramer_member(kramer_of, &KramerResult::significant));
    table.AddDouble(field(4), kramer_member(kramer_of, &KramerResult::noise_p_value));
    table.AddDouble(field(5), kramer_member(kramer_of, &KramerResult::sigma_true));
    table.AddBool(field(6), kramer_member(kramer_of, &KramerResult::variance_clamped));
    table.AddDouble(field(7),
                    kramer_member(kramer_of, &KramerResult::experimental_variance_fraction));
    table.AddDouble(field(8), kramer_member(kramer_of, &KramerResult::mean_ci_low));
    table.AddDouble(field(9), kramer_member(kramer_of, &KramerResult::mean_ci_high));
    table.AddDouble(field(10), kramer_member(kramer_of, &KramerResult::q_value));
}

/// oemmpa's AGGREGATE_FIELDS, the statistics columns of every statistics row;
/// \p statistics_of returns a row's statistics.
template <typename StatisticsOf>
void add_delta_statistics_columns(Table& table, StatisticsOf statistics_of) {
    const auto member = [&statistics_of](auto DeltaStatistics::* field) {
        return [&statistics_of, field](std::size_t row) { return statistics_of(row).*field; };
    };
    table.AddInt64("count", member(&DeltaStatistics::count));
    table.AddDouble("avg", member(&DeltaStatistics::avg));
    table.AddDouble("std", member(&DeltaStatistics::std));
    table.AddDouble("kurtosis", member(&DeltaStatistics::kurtosis));
    table.AddDouble("skewness", member(&DeltaStatistics::skewness));
    table.AddDouble("min", member(&DeltaStatistics::min));
    table.AddDouble("q1", member(&DeltaStatistics::q1));
    table.AddDouble("median", member(&DeltaStatistics::median));
    table.AddDouble("q3", member(&DeltaStatistics::q3));
    table.AddDouble("max", member(&DeltaStatistics::max));
    table.AddDouble("paired_t", member(&DeltaStatistics::paired_t));
    table.AddDouble("p_value", member(&DeltaStatistics::p_value));
}

/// The prediction columns oemmpa added to a generated product's or a ranked
/// transform's row, when any row has statistics: \p statistics_of returns a
/// row's statistics or null, and \p predicted_delta_of its predicted delta.
template <typename StatisticsOf, typename PredictedDeltaOf>
void add_prediction_columns(Table& table, std::size_t rows, StatisticsOf statistics_of,
                            PredictedDeltaOf predicted_delta_of) {
    bool any = false;
    for (std::size_t row = 0; row < rows && !any; ++row) {
        any = statistics_of(row) != nullptr;
    }
    if (!any) {
        return;
    }
    table.AddString("property", [&](std::size_t row) -> std::optional<std::string_view> {
        const TransformStatistics* statistics = statistics_of(row);
        return statistics != nullptr ? std::optional<std::string_view>(statistics->property_name)
                                     : std::nullopt;
    });
    table.AddDouble("predicted_delta", [&](std::size_t row) -> std::optional<double> {
        return statistics_of(row) != nullptr ? predicted_delta_of(row) : std::nullopt;
    });
    table.AddInt64("count", [&](std::size_t row) -> std::optional<std::int64_t> {
        const TransformStatistics* statistics = statistics_of(row);
        return statistics != nullptr ? std::optional<std::int64_t>(statistics->count)
                                     : std::nullopt;
    });
    table.AddDouble("std", [&](std::size_t row) -> std::optional<double> {
        const TransformStatistics* statistics = statistics_of(row);
        return statistics != nullptr ? statistics->std : std::nullopt;
    });
    table.AddDouble("p_value", [&](std::size_t row) -> std::optional<double> {
        const TransformStatistics* statistics = statistics_of(row);
        return statistics != nullptr ? statistics->p_value : std::nullopt;
    });
}

/// The pair columns of matched_pair_dicts, then a delta column per property;
/// \p pair_at returns row \c i's pair.
template <typename PairAt>
io::ArrowStream export_pairs(std::size_t rows, PairAt pair_at,
                             const std::vector<std::string>& delta_properties) {
    Table table(rows);
    // oemmpa's PairResult gave the internal ID when a pair had no external ID,
    // which only a pair built outside an Analyzer lacks; a column has one type,
    // so here it is the ID in decimal.
    std::string internal_id;
    const auto pair_id = [&internal_id](const std::string& external_id,
                                        unsigned int molecule_id) -> std::string_view {
        if (!external_id.empty()) {
            return external_id;
        }
        internal_id = std::to_string(molecule_id);
        return internal_id;
    };
    table.AddString("source_id", [&](std::size_t row) {
        const MatchedPair& pair = pair_at(row);
        return pair_id(pair.GetSourceExternalId(), pair.GetSourceMoleculeId());
    });
    table.AddString("target_id", [&](std::size_t row) {
        const MatchedPair& pair = pair_at(row);
        return pair_id(pair.GetTargetExternalId(), pair.GetTargetMoleculeId());
    });
    const auto text = [&pair_at](const std::string& (MatchedPair::*getter)() const) {
        return [&pair_at, getter](std::size_t row) -> const std::string& {
            return (pair_at(row).*getter)();
        };
    };
    table.AddString("constant", text(&MatchedPair::GetConstantSmiles));
    table.AddString("source_variable", text(&MatchedPair::GetSourceVariableSmiles));
    table.AddString("target_variable", text(&MatchedPair::GetTargetVariableSmiles));
    table.AddString("transform", text(&MatchedPair::GetTransformSmiles));
    table.AddInt64("cut_count", [&](std::size_t row) { return pair_at(row).GetCutCount(); });
    table.AddInt64("heavy_atom_delta",
                   [&](std::size_t row) { return pair_at(row).GetHeavyAtomDelta(); });
    table.AddInt64("heavy_bond_delta",
                   [&](std::size_t row) { return pair_at(row).GetHeavyBondDelta(); });
    table.AddList(
        "environment_smirks",
        [&](std::size_t row) { return pair_at(row).GetEnvironmentSmirks().size(); },
        [&](Table& values, const ItemIndex& items) {
            const auto item = [&](std::size_t i) -> const PairEnvironmentSmirks& {
                return pair_at(items[i].first).GetEnvironmentSmirks()[items[i].second];
            };
            values.AddStruct("item", [&](Table& fields) {
                fields.AddInt64("radius", [&](std::size_t i) { return item(i).radius; });
                fields.AddString(
                    "smirks", [&](std::size_t i) -> const std::string& { return item(i).smirks; });
            });
        });
    for (const std::string& property : delta_properties) {
        chem::detail::require_arrow_utf8(property, "a delta property name");
        table.AddDouble(property + "_delta",
                        [&](std::size_t row) { return pair_at(row).GetPropertyDelta(property); });
    }
    return std::move(table).Export();
}

/// The common start of a transform row: ``transform`` and ``evidence_count``.
template <typename TransformAt>
void add_transform_columns(Table& table, TransformAt transform_at) {
    table.AddString("transform", [&](std::size_t row) -> const std::string& {
        return transform_at(row).GetTransformSmiles();
    });
    table.AddInt64("evidence_count",
                   [&](std::size_t row) { return transform_at(row).GetEvidenceCount(); });
}

/// A string field of a row struct.
template <typename Row>
auto string_field(const std::vector<Row>& rows, std::string Row::* field) {
    return [&rows, field](std::size_t row) -> const std::string& { return rows[row].*field; };
}

/// A numeric field of a row struct.
template <typename Row, typename T>
auto value_field(const std::vector<Row>& rows, T Row::* field) {
    return [&rows, field](std::size_t row) { return rows[row].*field; };
}

/// A Spearman value as the dict rows give it: null where it is undefined.
template <typename Row>
auto spearman_field(const std::vector<Row>& rows) {
    return [&rows](std::size_t row) {
        return rows[row].has_spearman ? std::optional<double>(rows[row].spearman) : std::nullopt;
    };
}

} // namespace

io::ArrowStream to_arrow(const std::vector<MatchedPair>& pairs,
                         const std::vector<std::string>& delta_properties) {
    return export_pairs(
        pairs.size(), [&pairs](std::size_t row) -> const MatchedPair& { return pairs[row]; },
        delta_properties);
}

io::ArrowStream PairQuery::ToArrow() const {
    return export_pairs(
        indices_.size(),
        [this](std::size_t row) -> const MatchedPair& { return (*pairs_)[indices_[row]]; },
        delta_properties_);
}

io::ArrowStream to_arrow(const std::vector<Transform>& transforms) {
    Table table(transforms.size());
    add_transform_columns(table,
                          [&](std::size_t row) -> const Transform& { return transforms[row]; });
    return std::move(table).Export();
}

io::ArrowStream TransformQuery::ToArrow() const {
    Table table(Size());
    add_transform_columns(table, [this](std::size_t row) -> const Transform& { return Get(row); });
    add_prediction_columns(
        table, Size(), [this](std::size_t row) { return FindStatistics(row); },
        [this](std::size_t row) -> std::optional<double> {
            return FindStatistics(row)->PredictedDelta(aggregation_);
        });
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<GeneratedProduct>& products) {
    Table table(products.size());
    table.AddString(
        "smiles", [&](std::size_t row) -> const std::string& { return products[row].GetSmiles(); });
    add_transform_columns(
        table, [&](std::size_t row) -> const GeneratedProduct& { return products[row]; });
    bool any_lookup = false;
    for (const GeneratedProduct& product : products) {
        any_lookup = any_lookup || product.GetKnownProductIds().has_value();
    }
    if (any_lookup) {
        table.AddBool("is_known_product", [&](std::size_t row) -> std::optional<bool> {
            const GeneratedProduct& product = products[row];
            return product.GetKnownProductIds() ? std::optional<bool>(product.IsKnownProduct())
                                                : std::nullopt;
        });
        table.AddList(
            "known_product_ids",
            [&](std::size_t row) -> std::optional<std::size_t> {
                const auto& known = products[row].GetKnownProductIds();
                return known ? std::optional<std::size_t>(known->size()) : std::nullopt;
            },
            [&](Table& values, const ItemIndex& items) {
                values.AddString("item", [&](std::size_t i) -> const std::string& {
                    return (*products[items[i].first].GetKnownProductIds())[items[i].second];
                });
            });
    }
    add_prediction_columns(
        table, products.size(),
        [&](std::size_t row) -> const TransformStatistics* {
            const auto& statistics = products[row].GetStatistics();
            return statistics ? &*statistics : nullptr;
        },
        [&](std::size_t row) { return products[row].PredictedDelta(); });
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<TransformStatistics>& rows) {
    Table table(rows.size());
    table.AddString("transform", string_field(rows, &TransformStatistics::transform));
    table.AddString("property", string_field(rows, &TransformStatistics::property_name));
    add_delta_statistics_columns(
        table, [&](std::size_t row) -> const DeltaStatistics& { return rows[row]; });
    add_kramer_columns(table, rows.size(), [&](std::size_t row) -> const KramerResult* {
        return rows[row].kramer ? &*rows[row].kramer : nullptr;
    });
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<RuleEnvironmentStatistics>& rows) {
    // The statistics are private to the row; its getters give them back.
    std::vector<DeltaStatistics> statistics;
    statistics.reserve(rows.size());
    for (const RuleEnvironmentStatistics& row : rows) {
        DeltaStatistics& entry = statistics.emplace_back();
        entry.count = row.GetCount();
        entry.avg = row.GetAvg();
        entry.std = row.HasStd() ? std::optional<double>(row.GetStd()) : std::nullopt;
        entry.kurtosis =
            row.HasKurtosis() ? std::optional<double>(row.GetKurtosis()) : std::nullopt;
        entry.skewness =
            row.HasSkewness() ? std::optional<double>(row.GetSkewness()) : std::nullopt;
        entry.min = row.GetMin();
        entry.q1 = row.GetQ1();
        entry.median = row.GetMedian();
        entry.q3 = row.GetQ3();
        entry.max = row.GetMax();
        entry.paired_t = row.HasPairedT() ? std::optional<double>(row.GetPairedT()) : std::nullopt;
        entry.p_value = row.HasPValue() ? std::optional<double>(row.GetPValue()) : std::nullopt;
    }
    Table table(rows.size());
    const auto text = [&rows](const std::string& (RuleEnvironmentStatistics::*getter)() const) {
        return [&rows, getter](std::size_t row) -> const std::string& {
            return (rows[row].*getter)();
        };
    };
    table.AddUInt64("rule_environment_id",
                    [&](std::size_t row) { return rows[row].GetRuleEnvironmentId(); });
    table.AddString("property", text(&RuleEnvironmentStatistics::GetPropertyName));
    table.AddString("from_smiles", text(&RuleEnvironmentStatistics::GetFromSmiles));
    table.AddString("to_smiles", text(&RuleEnvironmentStatistics::GetToSmiles));
    table.AddString("transform", text(&RuleEnvironmentStatistics::GetTransformSmiles));
    table.AddInt64("radius", [&](std::size_t row) { return rows[row].GetRadius(); });
    table.AddString("smarts", text(&RuleEnvironmentStatistics::GetSmarts));
    table.AddString("pseudosmiles", text(&RuleEnvironmentStatistics::GetPseudoSmiles));
    table.AddString("parent_smarts", text(&RuleEnvironmentStatistics::GetParentSmarts));
    add_delta_statistics_columns(
        table, [&](std::size_t row) -> const DeltaStatistics& { return statistics[row]; });
    table.AddString("environment_smirks", [&](std::size_t row) -> std::optional<std::string_view> {
        const std::string& smirks = rows[row].GetEnvironmentSmirks();
        return smirks.empty() ? std::nullopt : std::optional<std::string_view>(smirks);
    });
    add_kramer_columns(table, rows.size(), [&](std::size_t row) -> const KramerResult* {
        return rows[row].kramer ? &*rows[row].kramer : nullptr;
    });
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<Series>& series) {
    // One row per compound of each member, as vallis_mmpa_series_dicts.
    struct Row {
        const Series* series;
        const SeriesMember* member;
        std::size_t compound;
    };
    std::vector<Row> rows;
    for (const Series& entry : series) {
        for (const SeriesMember& member : entry.GetMembers()) {
            for (std::size_t i = 0; i < member.GetMoleculeIds().size(); ++i) {
                rows.push_back({&entry, &member, i});
            }
        }
    }
    Table table(rows.size());
    table.AddUInt64("series_id", [&](std::size_t row) { return rows[row].series->GetSeriesId(); });
    table.AddString("constant", [&](std::size_t row) -> const std::string& {
        return rows[row].series->GetConstantSmiles();
    });
    table.AddInt64("cut_count", [&](std::size_t row) { return rows[row].series->GetCutCount(); });
    table.AddInt64("constant_num_heavies",
                   [&](std::size_t row) { return rows[row].series->GetConstantHeavyAtomCount(); });
    table.AddInt64("num_members", [&](std::size_t row) { return rows[row].series->Size(); });
    table.AddString("rgroup", [&](std::size_t row) -> const std::string& {
        return rows[row].member->GetVariableSmiles();
    });
    table.AddInt64("rgroup_num_heavies",
                   [&](std::size_t row) { return rows[row].member->GetHeavyAtomCount(); });
    table.AddInt64("molecule_id", [&](std::size_t row) {
        return rows[row].member->GetMoleculeIds()[rows[row].compound];
    });
    // A member whose external IDs or labels are shorter than its molecule IDs is
    // malformed; as the dict rows do, it reads "" and "none".
    table.AddString("compound_id", [&](std::size_t row) -> std::string_view {
        const std::vector<std::string>& ids = rows[row].member->GetExternalIds();
        return rows[row].compound < ids.size() ? std::string_view(ids[rows[row].compound])
                                               : std::string_view();
    });
    table.AddString("enumeration_label", [&](std::size_t row) -> std::string_view {
        const auto& labels = rows[row].member->GetEnumerationLabels();
        return detail::enumeration_label_name(rows[row].compound < labels.size()
                                                  ? labels[rows[row].compound]
                                                  : Fragmentation::EnumerationLabel::NONE);
    });
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SubstituentRanking>& rows) {
    using Row = SubstituentRanking;
    Table table(rows.size());
    table.AddString("rgroup", string_field(rows, &Row::variable_smiles));
    table.AddInt64("rgroup_num_heavies", value_field(rows, &Row::heavy_atom_count));
    table.AddInt64("wins", value_field(rows, &Row::wins));
    table.AddInt64("support", value_field(rows, &Row::support));
    table.AddDouble("fraction", value_field(rows, &Row::fraction));
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SubstituentRankingEvidence>& rows) {
    using Row = SubstituentRankingEvidence;
    Table table(rows.size());
    table.AddUInt64("series_id", value_field(rows, &Row::series_id));
    table.AddString("constant", string_field(rows, &Row::constant_smiles));
    table.AddString("role", string_field(rows, &Row::role));
    table.AddString("rgroup", string_field(rows, &Row::variable_smiles));
    table.AddDouble("value", value_field(rows, &Row::value));
    table.AddInt64("position", value_field(rows, &Row::position));
    table.AddBool("win", value_field(rows, &Row::win));
    table.AddUInt64("environment_fingerprint_id",
                    value_field(rows, &Row::environment_fingerprint_id));
    table.AddString("environment", string_field(rows, &Row::environment_smarts));
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SeriesSimilarity>& rows) {
    using Row = SeriesSimilarity;
    Table table(rows.size());
    table.AddUInt64("series_id", value_field(rows, &Row::series_id));
    table.AddString("constant", string_field(rows, &Row::constant_smiles));
    table.AddInt64("cut_count", value_field(rows, &Row::cut_count));
    table.AddInt64("overlap", value_field(rows, &Row::overlap));
    table.AddDouble("spearman", spearman_field(rows));
    table.AddDouble("centred_rmsd", value_field(rows, &Row::centred_rmsd));
    table.AddUInt64("environment_fingerprint_id",
                    value_field(rows, &Row::environment_fingerprint_id));
    table.AddString("environment", string_field(rows, &Row::environment_smarts));
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SeriesSimilarityEvidence>& rows) {
    using Row = SeriesSimilarityEvidence;
    Table table(rows.size());
    table.AddUInt64("series_id", value_field(rows, &Row::series_id));
    table.AddString("rgroup", string_field(rows, &Row::variable_smiles));
    table.AddDouble("query_value", value_field(rows, &Row::query_value));
    table.AddDouble("candidate_value", value_field(rows, &Row::candidate_value));
    table.AddUInt64("environment_fingerprint_id",
                    value_field(rows, &Row::environment_fingerprint_id));
    table.AddString("environment", string_field(rows, &Row::environment_smarts));
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SeriesNetworkNode>& rows) {
    using Row = SeriesNetworkNode;
    Table table(rows.size());
    table.AddInt64("cut_count", value_field(rows, &Row::cut_count));
    table.AddUInt64("id", value_field(rows, &Row::id));
    table.AddString("label", string_field(rows, &Row::label));
    table.AddInt64("size", value_field(rows, &Row::size));
    return std::move(table).Export();
}

io::ArrowStream to_arrow(const std::vector<SeriesNetworkEdge>& rows) {
    using Row = SeriesNetworkEdge;
    Table table(rows.size());
    table.AddInt64("cut_count", value_field(rows, &Row::cut_count));
    table.AddUInt64("source_id", value_field(rows, &Row::source_id));
    table.AddUInt64("target_id", value_field(rows, &Row::target_id));
    table.AddInt64("overlap", value_field(rows, &Row::overlap));
    table.AddDouble("spearman", spearman_field(rows));
    table.AddDouble("centred_rmsd", value_field(rows, &Row::centred_rmsd));
    return std::move(table).Export();
}

} // namespace vallis::chem::mmpa
