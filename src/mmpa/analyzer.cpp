#include "vallis/chem/mmpa/analyzer.h"

#include "vallis/chem/mmpa/dmcss_method.h"
#include "vallis/chem/mmpa/error.h"
#include "vallis/chem/mmpa/fragmentation_method.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/molecule_record.h"
#include "vallis/chem/mmpa/oe_med_chem_method.h"
#include "vallis/chem/mmpa/wize_pair_z_method.h"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <unordered_set>
#include <utility>

namespace vallis::chem::mmpa {

unsigned int resolve_analyze_threads(std::optional<unsigned int> explicit_threads) {
    long long requested = 1;
    if (explicit_threads.has_value()) {
        requested = static_cast<long long>(*explicit_threads);
    } else if (const char* env = std::getenv("VALLIS_MMPA_ANALYZE_THREADS")) {
        errno = 0;
        char* end = nullptr;
        const long long parsed = std::strtoll(env, &end, 10);
        if (end != env && end != nullptr && *end == '\0' && errno == 0) {
            requested = parsed;
        }
    }
    if (requested < 1) {
        return 1;
    }
    const unsigned int hardware = std::thread::hardware_concurrency();
    if (hardware > 0 && requested > static_cast<long long>(hardware)) {
        return hardware;
    }
    // When hardware_concurrency() is unknown (0) the clamp above is skipped, so
    // an enormous request (e.g. a multiple of 2^32) could otherwise wrap when
    // narrowed to unsigned int and violate the documented >= 1 contract. Cap at
    // UINT_MAX before the cast.
    constexpr long long max_threads =
        static_cast<long long>(std::numeric_limits<unsigned int>::max());
    if (requested > max_threads) {
        return std::numeric_limits<unsigned int>::max();
    }
    return static_cast<unsigned int>(requested);
}

namespace {

const char* FRAGMENTATION_METHOD_NAME = "fragmentation";

void validate_cut_bounds(unsigned int min_cuts, unsigned int max_cuts) {
    if (min_cuts == 0) {
        throw FragmentationError("min_cuts must be at least 1");
    }
    if (max_cuts == 0) {
        throw FragmentationError("max_cuts must be at least 1");
    }
    if (min_cuts > max_cuts) {
        throw FragmentationError("min_cuts cannot exceed max_cuts");
    }
}

void configure_cut_bounds(Fragmenter& fragmenter, std::optional<unsigned int> min_cuts,
                          std::optional<unsigned int> max_cuts) {
    if (!min_cuts && !max_cuts) {
        return;
    }

    const unsigned int final_min_cuts = min_cuts.value_or(fragmenter.GetMinCuts());
    const unsigned int final_max_cuts = max_cuts.value_or(fragmenter.GetMaxCuts());

    validate_cut_bounds(final_min_cuts, final_max_cuts);

    if (final_min_cuts < fragmenter.GetMinCuts()) {
        fragmenter.SetMinCuts(final_min_cuts);
        fragmenter.SetMaxCuts(final_max_cuts);
    } else {
        fragmenter.SetMaxCuts(final_max_cuts);
        fragmenter.SetMinCuts(final_min_cuts);
    }
}

// One body for both optional bounds, which differ only in their fragmenter
// setter and clearer. FragmentationUpdate::Validate() has refused every
// negative but -1, so a negative bound here is the request to clear it.
void configure_bound(Fragmenter& fragmenter, std::optional<int> bound,
                     void (Fragmenter::*set)(unsigned int), void (Fragmenter::*clear)()) {
    if (!bound) {
        return;
    }
    if (*bound < 0) {
        (fragmenter.*clear)();
    } else {
        (fragmenter.*set)(static_cast<unsigned int>(*bound));
    }
}

bool is_empty(const FragmentationUpdate& update) {
    return !update.min_cuts && !update.max_cuts && !update.max_cut_bonds &&
           !update.max_up_enumerations && !update.max_heavy_atoms && !update.max_rotatable_bonds &&
           !update.rotatable_smarts && !update.cut_smarts;
}

std::unique_ptr<AnalysisMethod> make_analysis_method(const std::string& method_name) {
    if (method_name.empty()) {
        throw InvalidQueryError("analysis method name must not be empty");
    }
    if (method_name == FRAGMENTATION_METHOD_NAME) {
        return std::make_unique<FragmentationMethod>();
    }
    if (method_name == "dmcss") {
        return std::make_unique<DMCSSMethod>();
    }
    if (method_name == "wizepairz") {
        return std::make_unique<WizePairZMethod>();
    }
    if (method_name == "oemedchem") {
        return std::make_unique<OEMedChemMethod>();
    }

    throw InvalidQueryError("unsupported analysis method: " + method_name);
}

} // namespace

Analyzer::Analyzer() : Analyzer(FRAGMENTATION_METHOD_NAME) {}

Analyzer::Analyzer(const std::string& method_name)
    : method_(make_analysis_method(method_name)),
      method_name_(method_name),
      fragmentation_settings_(default_fragmentation_settings()) {
    ConfigureDesalting();
}

const std::string& Analyzer::GetMethodName() const { return method_name_; }

void Analyzer::ConfigureFragmentation(const FragmentationUpdate& update) {
    update.Validate();
    // Every change goes to this copy, which is committed only after all of
    // them succeeded, so a refused field leaves the analyzer as it was.
    Fragmenter fragmenter = RequireFragmenter();
    if (is_empty(update)) {
        return;
    }

    configure_cut_bounds(fragmenter, update.min_cuts, update.max_cuts);
    if (update.max_cut_bonds) {
        fragmenter.SetMaxCutBonds(*update.max_cut_bonds);
    }
    if (update.max_up_enumerations) {
        fragmenter.SetMaxUpEnumerations(*update.max_up_enumerations);
    }
    configure_bound(fragmenter, update.max_heavy_atoms, &Fragmenter::SetMaxHeavyAtoms,
                    &Fragmenter::ClearMaxHeavyAtoms);
    configure_bound(fragmenter, update.max_rotatable_bonds, &Fragmenter::SetMaxRotatableBonds,
                    &Fragmenter::ClearMaxRotatableBonds);
    if (update.rotatable_smarts) {
        fragmenter.SetRotatableSmarts(*update.rotatable_smarts);
    }
    if (update.cut_smarts) {
        fragmenter.SetStrategy(SmartsFragmentationStrategy(*update.cut_smarts));
    }

    CommitFragmenter(fragmenter, update.cut_smarts
                                     ? std::optional<std::vector<std::string>>(
                                           std::vector<std::string>{*update.cut_smarts})
                                     : fragmentation_settings_.cut_smarts);
}

void Analyzer::SetWizePairZIdentityFraction(double fraction) {
    auto* method = dynamic_cast<WizePairZMethod*>(method_.get());
    if (method == nullptr) {
        throw InvalidQueryError("wizepairz controls require the wizepairz method");
    }
    method->SetMcsIdentityFraction(fraction);
    analyzed_ = false;
}

void Analyzer::SetWizePairZMaxEnvironmentRadius(unsigned int radius) {
    auto* method = dynamic_cast<WizePairZMethod*>(method_.get());
    if (method == nullptr) {
        throw InvalidQueryError("wizepairz controls require the wizepairz method");
    }
    method->SetMaxEnvironmentRadius(radius);
    analyzed_ = false;
}

void Analyzer::SetRingPerceptionPolicy(RingPerceptionPolicy policy) {
    method_->SetRingPerceptionPolicy(policy);
    // Recorded with the store's fragmentation settings, and applied to the
    // auxiliary series pass of an MCS analysis, so the snapshot follows the
    // policy whatever the method.
    fragmentation_settings_.ring_perception = policy;
    analyzed_ = false;
}

RingPerceptionPolicy Analyzer::GetRingPerceptionPolicy() const {
    return method_->GetRingPerceptionPolicy();
}

void Analyzer::ConfigureDesalting(bool strip_solvents, bool aggressive) {
    desalter_ = std::make_shared<desalt::Desalter>(
        desalt::Desalter::WithBundledPatterns(strip_solvents, aggressive));
    analyzed_ = false;
}

void Analyzer::ConfigureDesaltingFromFiles(const std::string& salt_path,
                                           const std::string& solvent_path, bool aggressive) {
    desalter_ = std::make_shared<desalt::Desalter>(
        desalt::Desalter::FromFiles(salt_path, solvent_path, aggressive));
    analyzed_ = false;
}

void Analyzer::ClearDesalting() {
    desalter_.reset();
    analyzed_ = false;
}

const desalt::Desalter* Analyzer::GetDesalter() const { return desalter_.get(); }

const std::vector<std::string>& Analyzer::GetStrippedNames(const std::string& external_id) const {
    const auto it = external_ids_.find(external_id);
    if (it == external_ids_.end()) {
        // The bare ID, as the KeyError of oemmpa's dict lookup carried it.
        throw std::out_of_range(external_id);
    }
    return molecules_[it->second - 1].GetStrippedNames();
}

std::string Analyzer::AddMolecule(const std::string& smiles, const std::string& external_id) {
    const std::string id = AssignExternalId(external_id);
    return CommitMolecule(
        MoleculeRecord::FromSmiles(next_internal_id_, smiles, id, desalter_.get()), smiles);
}

std::string Analyzer::AddMolecule(const OEChem::OEMolBase& mol, const std::string& external_id) {
    const std::string id = AssignExternalId(external_id);
    std::string input_smiles;
    OEChem::OECreateSmiString(input_smiles, mol);
    return CommitMolecule(MoleculeRecord::FromMol(next_internal_id_, mol, id, desalter_.get()),
                          std::move(input_smiles));
}

std::string Analyzer::AssignExternalId(const std::string& external_id) {
    if (!external_id.empty()) {
        RejectDuplicateExternalId(external_id);
        return external_id;
    }
    // _facade.py's _coerce_or_generate_id: the counter advances past every
    // candidate it tries, so an ID taken by a caller is skipped once and the
    // counter never revisits it.
    while (true) {
        std::string candidate = detail::generated_external_id(next_generated_id_++);
        if (external_ids_.find(candidate) == external_ids_.end()) {
            return candidate;
        }
    }
}

std::string Analyzer::CommitMolecule(const MoleculeRecord& record, std::string input_smiles) {
    const unsigned int internal_id = record.GetInternalId();
    const std::string& external_id = record.GetExternalId();

    method_->AddMolecule(record);
    molecules_.push_back(record);
    external_ids_[external_id] = internal_id;
    input_smiles_[external_id] = std::move(input_smiles);
    // Every accepted molecule, direct or from a file, is recorded here and
    // only here, so a file row is listed once.
    load_report_.RecordAccepted(external_id, record.GetStrippedNames());
    ++next_internal_id_;
    analyzed_ = false;
    return external_id;
}

void Analyzer::AddProperty(const std::string& external_id, const std::string& name, double value) {
    RequireKnownExternalId(external_id);
    if (name.empty()) {
        throw InvalidQueryError("property name must not be empty");
    }

    properties_[external_id][name] = value;
    property_names_.insert(name);
    analyzed_ = false;
}

LoadReport Analyzer::AddMoleculesFromSmilesFile(const std::string& path,
                                                const SmilesFileOptions& options) {
    LoadReport reader_report;
    const std::vector<SmilesRecord> records = read_smiles_file(path, reader_report, options);

    LoadReport report;
    detail::for_each_row_in_file_order(
        records, reader_report, report, [&](const SmilesRecord& record) {
            std::string external_id;
            try {
                external_id = AddMolecule(record.smiles, record.id);
            } catch (const std::exception& exc) {
                report.RecordRejected(static_cast<unsigned int>(record.line), exc.what());
                return;
            }
            report.RecordAccepted(external_id, molecules_.back().GetStrippedNames());
        });
    // CommitMolecule has already recorded the accepted rows.
    for (const LoadError& error : report.GetErrors()) {
        RecordLoadRejection(error.row, error.message);
    }
    return report;
}

void Analyzer::RecordLoadRejection(unsigned int row, const std::string& message) {
    load_report_.RecordRejected(row, message);
}

LoadReport Analyzer::AddPropertiesFromCsvFile(const std::string& path, const std::string& id_column,
                                              const std::vector<std::string>& properties) {
    LoadReport reader_report;
    const PropertyTable table = read_property_csv(path, id_column, properties, reader_report);

    // The reader has rejected blank IDs and checked the property names, so
    // each row needs one ID lookup and no per-value checks. The molecule's
    // values are looked up once per row, and only when the row has a value,
    // so a row of missing values leaves no empty entry. A column joins the
    // property names once, after the rows, so the names cost no per-value
    // lookup.
    LoadReport report;
    std::vector<bool> column_has_value(table.properties.size(), false);
    detail::for_each_row_in_file_order(
        table.rows, reader_report, report, [&](const PropertyRow& row) {
            if (external_ids_.find(row.id) == external_ids_.end()) {
                report.RecordRejected(static_cast<unsigned int>(row.line),
                                      detail::unknown_property_csv_id_message(row.id));
                return;
            }
            PropertyValues* values = nullptr;
            for (std::size_t k = 0; k < row.values.size(); ++k) {
                if (row.values[k]) {
                    if (values == nullptr) {
                        values = &properties_[row.id];
                    }
                    (*values)[table.properties[k]] = *row.values[k];
                    column_has_value[k] = true;
                }
            }
            if (values != nullptr) {
                analyzed_ = false;
            }
            report.RecordAccepted(row.id);
        });
    for (std::size_t k = 0; k < column_has_value.size(); ++k) {
        if (column_has_value[k]) {
            property_names_.insert(table.properties[k]);
        }
    }
    return report;
}

void Analyzer::Analyze() { RunAnalysis(resolve_analyze_threads(std::nullopt)); }

void Analyzer::Analyze(unsigned int threads) {
    RunAnalysis(resolve_analyze_threads(std::optional<unsigned int>(threads)));
}

void Analyzer::RunAnalysis(unsigned int threads) {
    analyzed_ = false;
    series_method_.reset();
    series_worker_count_ = 0;
    method_->Analyze(threads);
    if (!method_->ProducesSeries() && series_enumeration_) {
        // Built fresh from the retained records at every Analyze, never fed
        // incrementally, so enabling the flag before or after the molecules
        // were added gives the same series. Its pairs are never asked for.
        std::unique_ptr<AnalysisMethod> series_method = std::make_unique<FragmentationMethod>();
        series_method->SetFragmenter(make_fragmenter(fragmentation_settings_));
        for (const MoleculeRecord& record : molecules_) {
            series_method->AddMolecule(record);
        }
        try {
            series_method->Analyze(threads);
        } catch (...) {
            // A pass that fails has still spawned its workers, and the method
            // that counted them is about to be discarded.
            series_worker_count_ = series_method->LastAnalyzeWorkerCount();
            throw;
        }
        series_worker_count_ = series_method->LastAnalyzeWorkerCount();
        series_method_ = std::move(series_method);
    }
    ++analysis_generation_;
    analyzed_ = true;
}

unsigned int Analyzer::LastAnalyzeWorkerCount() const {
    // The auxiliary pass runs after the method's, never beside it, so the most
    // workers alive at once is the larger of the two counts. The pass's count
    // is kept until the next Analyze, as the method keeps its own across
    // Clear(), so discarding the pass without analysing leaves it.
    return std::max(method_->LastAnalyzeWorkerCount(), series_worker_count_);
}

std::vector<MatchedPair> Analyzer::GetPairs() const { return GetPairs(QueryOptions()); }

std::vector<MatchedPair> Analyzer::GetPairs(QueryOptions options) const {
    RequireAnalyzed();
    return InjectProperties(method_->GetPairs(options));
}

std::vector<Transform> Analyzer::GetTransforms() const { return GetTransforms(QueryOptions()); }

std::vector<Transform> Analyzer::GetTransforms(QueryOptions options) const {
    RequireAnalyzed();
    return detail::build_transforms(GetPairs(options));
}

PairQuery Analyzer::QueryPairs() const { return PairQuery(SharedPairs()); }

TransformQuery Analyzer::QueryTransforms(const std::optional<Objective>& objective) const {
    if (objective.has_value()) {
        objective->Validate();
    }
    TransformQuery query(SharedTransforms());
    if (!objective.has_value()) {
        return query;
    }
    return query.WithStatistics(objective->property_name, objective->HigherIsBetter(),
                                objective->aggregation);
}

AnalysisSummary Analyzer::GetSummary() const {
    RequireAnalyzed();
    AnalysisSummary summary;
    summary.method = method_name_;
    summary.molecules = molecules_.size();
    {
        const std::lock_guard<std::mutex> lock(cache_->mutex);
        const std::vector<MatchedPair>& pairs = *CachedPairs();
        summary.pairs = pairs.size();
        AnalysisCache& cache = CurrentCache();
        if (!cache.series_count.has_value()) {
            cache.series_count = GetSeries().size();
        }
        summary.series = *cache.series_count;
        if (!cache.transform_count.has_value()) {
            if (cache.transforms) {
                cache.transform_count = cache.transforms->size();
            } else {
                // The transforms group the pairs by transform SMILES, so counting
                // the distinct SMILES sizes them without building transforms that
                // a summary alone does not need.
                std::unordered_set<std::string_view> transforms;
                transforms.reserve(pairs.size());
                for (const MatchedPair& pair : pairs) {
                    transforms.insert(pair.GetTransformSmiles());
                }
                cache.transform_count = transforms.size();
            }
        }
        summary.transforms = *cache.transform_count;
    }
    summary.properties = GetPropertyNames();
    return summary;
}

std::vector<GeneratedProduct> Analyzer::Generate(const std::string& source,
                                                 const GenerateOptions& options) const {
    const std::optional<Objective> objective = options.ResolveObjective();
    RequireAnalyzed();
    TransformQuery query = options.transforms.has_value() ? *options.transforms : QueryTransforms();
    if (objective.has_value()) {
        // oemmpa recomputed the statistics even for a query that had them:
        // with_statistics keeps the query's direction, and improves takes
        // the objective's.
        query = query.WithStatistics(objective->property_name, std::nullopt, objective->aggregation)
                    .Improves(objective->property_name, objective->HigherIsBetter());
    }
    return GenerateFromQuery(source, query, options.min_evidence, options.skip_unsupported);
}

Opportunity Analyzer::FindOpportunities(const std::string& source,
                                        const OpportunityOptions& options) const {
    const Objective objective = options.ResolveObjective();
    const std::string& property = objective.property_name;
    const bool higher_is_better = objective.HigherIsBetter();

    const TransformQuery transforms(SharedTransforms());

    std::string molecule_id;
    std::string source_smiles;
    PairQuery outgoing(SharedPairs());
    const auto indexed = input_smiles_.find(source);
    if (indexed != input_smiles_.end()) {
        molecule_id = source;
        source_smiles = indexed->second;
        outgoing = outgoing.Filter([&molecule_id](const MatchedPair& pair) {
            return pair.GetSourceExternalId() == molecule_id;
        });
    } else {
        molecule_id = options.source_id.value_or(source);
        source_smiles = source;
    }

    // oemmpa gave the rules no aggregation, so they read the average.
    TransformQuery rules =
        transforms.WithStatistics(property, higher_is_better).Improves(property, higher_is_better);
    // oemmpa's generate recomputed the rules' statistics with the objective's
    // aggregation and filtered them again. The rows are per transform, so for
    // the average that returns the rules unchanged and only another
    // aggregation needs the second pass.
    const TransformQuery generation =
        objective.aggregation == rules.GetAggregation()
            ? rules
            : rules.WithStatistics(property, std::nullopt, objective.aggregation)
                  .Improves(property, higher_is_better);
    std::vector<GeneratedProduct> products = GenerateFromQuery(
        source_smiles, generation, options.min_evidence, options.skip_unsupported);

    // Views into the products' strings; read before the products are moved.
    std::unordered_set<std::string_view> applied;
    applied.reserve(products.size());
    for (const GeneratedProduct& product : products) {
        applied.insert(product.GetTransformSmiles());
    }
    rules = rules.Filter([&applied](const Transform& transform) {
        return applied.contains(transform.GetTransformSmiles());
    });
    PairQuery improving = outgoing.WithDelta(property)
                              .Improves(property, higher_is_better)
                              .Filter([&applied](const MatchedPair& pair) {
                                  return applied.contains(pair.GetTransformSmiles());
                              });

    return Opportunity{
        .molecule_id = std::move(molecule_id),
        .source_smiles = std::move(source_smiles),
        .pairs = std::move(improving),
        .products = std::move(products),
        .rules = std::move(rules),
    };
}

std::vector<Series> Analyzer::GetSeries() const { return GetSeries(false); }

std::vector<Series> Analyzer::GetSeries(bool include_up_enumerated) const {
    RequireAnalyzed();
    if (series_method_) {
        return series_method_->GetSeries(include_up_enumerated);
    }
    return method_->GetSeries(include_up_enumerated);
}

// By value on purpose: the GIL-releasing Python wrapper works from a snapshot
// (analyzer.h).
// NOLINTNEXTLINE(performance-unnecessary-value-param)
std::vector<Series> Analyzer::GetSeries(SeriesSelection selection) const {
    return detail::select_series(GetSeries(selection.include_up_enumerated), selection);
}

bool Analyzer::ProducesSeries() const { return GetSeriesEnumeration(); }

void Analyzer::SetSeriesEnumeration(bool enabled) {
    if (method_->ProducesSeries()) {
        if (!enabled) {
            throw InvalidQueryError("the fragmentation method always enumerates series");
        }
        return;
    }
    if (enabled == series_enumeration_) {
        return;
    }
    series_enumeration_ = enabled;
    // Re-enabling rebuilds the pass at the next Analyze with the retained settings.
    series_method_.reset();
    analyzed_ = false;
}

bool Analyzer::GetSeriesEnumeration() const {
    return method_->ProducesSeries() || series_enumeration_;
}

bool Analyzer::MethodProducesSeries() const { return method_->ProducesSeries(); }

const std::vector<MoleculeRecord>& Analyzer::GetMolecules() const { return molecules_; }

const std::unordered_map<std::string, unsigned int>& Analyzer::GetExternalIds() const {
    return external_ids_;
}

const Analyzer::PropertyMap& Analyzer::GetProperties() const { return properties_; }

std::vector<std::string> Analyzer::GetPropertyNames() const {
    return {property_names_.begin(), property_names_.end()};
}

const std::map<std::string, std::string>& Analyzer::GetInputSmiles() const { return input_smiles_; }

const LoadReport& Analyzer::GetLoadReport() const { return load_report_; }

const FragmentationSettings& Analyzer::GetFragmentationSettings() const {
    return fragmentation_settings_;
}

void Analyzer::Clear() {
    method_->Clear();
    series_method_.reset();
    // The series flag and the fragmentation settings are configuration and stay.
    molecules_.clear();
    external_ids_.clear();
    properties_.clear();
    property_names_.clear();
    input_smiles_.clear();
    load_report_ = LoadReport();
    next_internal_id_ = 1;
    next_generated_id_ = 1;
    analyzed_ = false;
}

void Analyzer::RejectDuplicateExternalId(const std::string& external_id) const {
    if (external_ids_.find(external_id) != external_ids_.end()) {
        throw DuplicateIdError("duplicate external id: " + external_id);
    }
}

void Analyzer::RequireKnownExternalId(const std::string& external_id) const {
    if (external_id.empty()) {
        throw InvalidQueryError("property external id must not be empty");
    }
    if (external_ids_.find(external_id) == external_ids_.end()) {
        throw InvalidQueryError("unknown property external id: " + external_id);
    }
}

void Analyzer::RequireAnalyzed() const {
    if (!analyzed_) {
        throw AnalysisStateError("analysis has not been run");
    }
}

Fragmenter Analyzer::RequireFragmenter() {
    // Return a snapshot by value: callers mutate a local copy and write it back
    // through CommitFragmenter, so handing out a reference into method_-owned
    // state would let a stale alias outlive a SetFragmenter reassignment. An
    // MCS method has no fragmenter of its own; with series enumeration on, the
    // settings snapshot stands in for the auxiliary pass's.
    Fragmenter* fragmenter = method_->GetFragmenter();
    if (fragmenter != nullptr) {
        return *fragmenter;
    }
    if (series_enumeration_) {
        return make_fragmenter(fragmentation_settings_);
    }
    throw InvalidQueryError("fragmentation controls require the fragmentation method");
}

void Analyzer::CommitFragmenter(const Fragmenter& fragmenter,
                                std::optional<std::vector<std::string>> cut_smarts) {
    // Captured only here, after the update's validation passed, so a refused
    // update leaves the record as it was. The capture allocates, so it runs
    // before the fragmenter is replaced: if it throws, neither has changed.
    FragmentationSettings settings =
        capture_fragmentation_settings(fragmenter, std::move(cut_smarts));
    method_->SetFragmenter(fragmenter);
    fragmentation_settings_ = std::move(settings);
    analyzed_ = false;
}

Analyzer::AnalysisCache& Analyzer::CurrentCache() const {
    if (cache_->generation != analysis_generation_) {
        cache_->pairs.reset();
        cache_->transforms.reset();
        cache_->known_products.reset();
        cache_->series_count.reset();
        cache_->transform_count.reset();
        cache_->generation = analysis_generation_;
    }
    return *cache_;
}

const std::shared_ptr<const std::vector<MatchedPair>>& Analyzer::CachedPairs() const {
    AnalysisCache& cache = CurrentCache();
    if (!cache.pairs) {
        cache.pairs = std::make_shared<const std::vector<MatchedPair>>(
            InjectProperties(method_->GetPairs(QueryOptions())));
    }
    return cache.pairs;
}

std::shared_ptr<const std::vector<MatchedPair>> Analyzer::SharedPairs() const {
    RequireAnalyzed();
    const std::lock_guard<std::mutex> lock(cache_->mutex);
    return CachedPairs();
}

std::shared_ptr<const std::vector<Transform>> Analyzer::SharedTransforms() const {
    RequireAnalyzed();
    const std::lock_guard<std::mutex> lock(cache_->mutex);
    AnalysisCache& cache = CurrentCache();
    if (!cache.transforms) {
        // build_transforms takes the pairs by value, so the shared list is copied, not moved.
        cache.transforms = std::make_shared<const std::vector<Transform>>(
            detail::build_transforms(*CachedPairs()));
    }
    return cache.transforms;
}

std::shared_ptr<const Analyzer::KnownProductIndex> Analyzer::SharedKnownProducts() const {
    RequireAnalyzed();
    const std::lock_guard<std::mutex> lock(cache_->mutex);
    AnalysisCache& cache = CurrentCache();
    if (cache.known_products) {
        return cache.known_products;
    }
    auto index = std::make_shared<KnownProductIndex>();
    index->reserve(molecules_.size());
    OEChem::OEGraphMol mol;
    std::string canonical;
    // Record order, which is the order molecules were added, as oemmpa's
    // dict kept them; input_smiles_ is sorted by ID and would reorder them.
    for (const MoleculeRecord& record : molecules_) {
        const std::string& id = record.GetExternalId();
        const std::string& smiles = input_smiles_.at(id);
        // _query.py's _canonical_smiles: OECreateSmiString's default flags,
        // or the input as given when it does not parse.
        mol.Clear();
        if (OEChem::OESmilesToMol(mol, smiles)) {
            OEChem::OECreateSmiString(canonical, mol);
        } else {
            canonical = smiles;
        }
        (*index)[canonical].push_back(id);
    }
    cache.known_products = std::move(index);
    return cache.known_products;
}

std::vector<GeneratedProduct> Analyzer::GenerateFromQuery(const std::string& source_smiles,
                                                          const TransformQuery& query,
                                                          int min_evidence,
                                                          bool skip_unsupported) const {
    GenerationOptions generation;
    generation.SetMinEvidence(static_cast<unsigned int>(min_evidence));
    generation.SetSkipUnsupportedTransforms(skip_unsupported);
    // Desalted with the analyzer's desalter, as the stored molecules were.
    const MoleculeRecord source = MoleculeRecord::FromSmiles(0, source_smiles, "", desalter_.get());

    std::vector<const Transform*> transforms;
    transforms.reserve(query.Size());
    for (std::size_t index = 0; index < query.Size(); ++index) {
        transforms.push_back(&query.Get(index));
    }
    std::vector<detail::ProductRow> rows =
        detail::generate_product_rows(source.GetMol(), transforms, generation);

    const std::shared_ptr<const KnownProductIndex> known = SharedKnownProducts();
    std::vector<GeneratedProduct> products;
    products.reserve(rows.size());
    for (detail::ProductRow& row : rows) {
        const Transform& transform = *transforms[row.transform];
        const TransformStatistics* statistics = query.FindStatistics(row.transform);
        const auto ids = known->find(row.smiles);
        std::vector<std::string> known_ids;
        if (ids != known->end()) {
            known_ids = ids->second;
        }
        std::optional<TransformStatistics> row_statistics;
        if (statistics != nullptr) {
            row_statistics = *statistics;
        }
        products.emplace_back(std::move(row.smiles), transform.GetTransformSmiles(),
                              transform.GetEvidenceCount(), std::move(row_statistics),
                              std::move(known_ids), query.GetAggregation());
    }
    return products;
}

std::vector<MatchedPair> Analyzer::InjectProperties(std::vector<MatchedPair> pairs) const {
    for (MatchedPair& pair : pairs) {
        const auto source_properties = properties_.find(pair.GetSourceExternalId());
        const auto target_properties = properties_.find(pair.GetTargetExternalId());
        if (source_properties == properties_.end() || target_properties == properties_.end()) {
            continue;
        }

        for (const auto& source_property : source_properties->second) {
            const auto target_property = target_properties->second.find(source_property.first);
            if (target_property != target_properties->second.end()) {
                pair.SetProperty(source_property.first, source_property.second,
                                 target_property->second);
            }
        }
    }

    return pairs;
}

} // namespace vallis::chem::mmpa
