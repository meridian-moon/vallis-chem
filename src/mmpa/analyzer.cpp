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
#include <thread>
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

void configure_cut_bounds(Fragmenter& fragmenter, bool set_min_cuts, unsigned int min_cuts,
                          bool set_max_cuts, unsigned int max_cuts) {
    if (!set_min_cuts && !set_max_cuts) {
        return;
    }

    const unsigned int final_min_cuts = set_min_cuts ? min_cuts : fragmenter.GetMinCuts();
    const unsigned int final_max_cuts = set_max_cuts ? max_cuts : fragmenter.GetMaxCuts();

    validate_cut_bounds(final_min_cuts, final_max_cuts);

    if (final_min_cuts < fragmenter.GetMinCuts()) {
        fragmenter.SetMinCuts(final_min_cuts);
        fragmenter.SetMaxCuts(final_max_cuts);
    } else {
        fragmenter.SetMaxCuts(final_max_cuts);
        fragmenter.SetMinCuts(final_min_cuts);
    }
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

void append_load_report(LoadReport& into, const LoadReport& from) {
    for (const AcceptedMolecule& accepted : from.GetAcceptedMolecules()) {
        into.RecordAccepted(accepted.external_id, accepted.stripped_names);
    }
    for (const LoadError& error : from.GetErrors()) {
        into.RecordRejected(error.row, error.message);
    }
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

void Analyzer::ConfigureFragmentation(
    bool set_min_cuts, unsigned int min_cuts, bool set_max_cuts, unsigned int max_cuts,
    bool set_max_cut_bonds, unsigned int max_cut_bonds, bool set_max_heavy_atoms,
    unsigned int max_heavy_atoms, bool clear_max_heavy_atoms, bool set_max_rotatable_bonds,
    unsigned int max_rotatable_bonds, bool clear_max_rotatable_bonds, bool set_rotatable_smarts,
    const std::string& rotatable_smarts, bool set_cut_smarts, const std::string& cut_smarts) {
    if (set_max_heavy_atoms && clear_max_heavy_atoms) {
        throw InvalidQueryError("max_heavy_atoms cannot be set and cleared");
    }
    if (set_max_rotatable_bonds && clear_max_rotatable_bonds) {
        throw InvalidQueryError("max_rotatable_bonds cannot be set and cleared");
    }

    Fragmenter fragmenter = RequireFragmenter();

    configure_cut_bounds(fragmenter, set_min_cuts, min_cuts, set_max_cuts, max_cuts);
    if (set_max_cut_bonds) {
        fragmenter.SetMaxCutBonds(max_cut_bonds);
    }
    if (clear_max_heavy_atoms) {
        fragmenter.ClearMaxHeavyAtoms();
    }
    if (set_max_heavy_atoms) {
        fragmenter.SetMaxHeavyAtoms(max_heavy_atoms);
    }
    if (clear_max_rotatable_bonds) {
        fragmenter.ClearMaxRotatableBonds();
    }
    if (set_max_rotatable_bonds) {
        fragmenter.SetMaxRotatableBonds(max_rotatable_bonds);
    }
    if (set_rotatable_smarts) {
        fragmenter.SetRotatableSmarts(rotatable_smarts);
    }
    if (set_cut_smarts) {
        SmartsFragmentationStrategy strategy(cut_smarts);
        fragmenter.SetStrategy(strategy);
    }

    CommitFragmenter(fragmenter, set_cut_smarts ? std::optional<std::vector<std::string>>(
                                                      std::vector<std::string>{cut_smarts})
                                                : fragmentation_settings_.cut_smarts);
}

void Analyzer::ConfigureFragmentation(bool set_min_cuts, unsigned int min_cuts, bool set_max_cuts,
                                      unsigned int max_cuts, bool set_max_cut_bonds,
                                      unsigned int max_cut_bonds, bool set_max_heavy_atoms,
                                      unsigned int max_heavy_atoms, bool clear_max_heavy_atoms,
                                      bool set_max_rotatable_bonds,
                                      unsigned int max_rotatable_bonds,
                                      bool clear_max_rotatable_bonds, bool set_rotatable_smarts,
                                      const std::string& rotatable_smarts) {
    ConfigureFragmentation(set_min_cuts, min_cuts, set_max_cuts, max_cuts, set_max_cut_bonds,
                           max_cut_bonds, set_max_heavy_atoms, max_heavy_atoms,
                           clear_max_heavy_atoms, set_max_rotatable_bonds, max_rotatable_bonds,
                           clear_max_rotatable_bonds, set_rotatable_smarts, rotatable_smarts, false,
                           "");
}

void Analyzer::SetFragmentationMinCuts(unsigned int min_cuts) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMinCuts(min_cuts);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationMaxCuts(unsigned int max_cuts) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMaxCuts(max_cuts);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationMaxCutBonds(unsigned int max_cut_bonds) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMaxCutBonds(max_cut_bonds);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationMaxHeavyAtoms(unsigned int max_heavy_atoms) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMaxHeavyAtoms(max_heavy_atoms);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationMaxRotatableBonds(unsigned int max_rotatable_bonds) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMaxRotatableBonds(max_rotatable_bonds);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationMaxUpEnumerations(unsigned int max_up_enumerations) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetMaxUpEnumerations(max_up_enumerations);
    CommitFragmenter(fragmenter);
}

void Analyzer::ClearFragmentationMaxHeavyAtoms() {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.ClearMaxHeavyAtoms();
    CommitFragmenter(fragmenter);
}

void Analyzer::ClearFragmentationMaxRotatableBonds() {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.ClearMaxRotatableBonds();
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationRotatableSmarts(const std::string& rotatable_smarts) {
    Fragmenter fragmenter = RequireFragmenter();
    fragmenter.SetRotatableSmarts(rotatable_smarts);
    CommitFragmenter(fragmenter);
}

void Analyzer::SetFragmentationCutSmarts(const std::string& cut_smarts) {
    Fragmenter fragmenter = RequireFragmenter();
    SmartsFragmentationStrategy strategy(cut_smarts);
    fragmenter.SetStrategy(strategy);
    CommitFragmenter(fragmenter, std::vector<std::string>{cut_smarts});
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
        throw InvalidQueryError(external_id);
    }
    return GetStrippedNames(it->second);
}

const std::vector<std::string>& Analyzer::GetStrippedNames(unsigned int internal_id) const {
    const auto it = stripped_names_by_id_.find(internal_id);
    if (it == stripped_names_by_id_.end()) {
        throw InvalidMoleculeError("unknown molecule id: " + std::to_string(internal_id));
    }
    return it->second;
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
        std::string candidate = "molecule_" + std::to_string(next_generated_id_++);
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
    stripped_names_by_id_[internal_id] = record.GetStrippedNames();
    input_smiles_[external_id] = std::move(input_smiles);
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
            report.RecordAccepted(external_id, GetStrippedNames(external_id));
        });
    append_load_report(load_report_, report);
    return report;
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
    append_load_report(load_report_, report);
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

std::vector<Series> Analyzer::GetSeries() const { return GetSeries(false); }

std::vector<Series> Analyzer::GetSeries(bool include_up_enumerated) const {
    RequireAnalyzed();
    if (series_method_) {
        return series_method_->GetSeries(include_up_enumerated);
    }
    return method_->GetSeries(include_up_enumerated);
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
    stripped_names_by_id_.clear();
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

void Analyzer::CommitFragmenter(const Fragmenter& fragmenter) {
    CommitFragmenter(fragmenter, fragmentation_settings_.cut_smarts);
}

void Analyzer::CommitFragmenter(const Fragmenter& fragmenter,
                                std::optional<std::vector<std::string>> cut_smarts) {
    // Captured only here, after the setter's validation passed, so a refused
    // setter leaves the record as it was. The capture allocates, so it runs
    // before the fragmenter is replaced: if it throws, neither has changed.
    FragmentationSettings settings =
        capture_fragmentation_settings(fragmenter, std::move(cut_smarts));
    method_->SetFragmenter(fragmenter);
    fragmentation_settings_ = std::move(settings);
    analyzed_ = false;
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
