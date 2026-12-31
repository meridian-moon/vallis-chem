#ifndef VALLIS_MMPA_ANALYZER_H
#define VALLIS_MMPA_ANALYZER_H

#include "vallis/chem/desalt/desalter.h"
#include "vallis/chem/mmpa/analysis_method.h"
#include "vallis/chem/mmpa/analysis_summary.h"
#include "vallis/chem/mmpa/fragmentation_settings.h"
#include "vallis/chem/mmpa/fragmenter.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/load_report.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/molecule_record.h"
#include "vallis/chem/mmpa/objective.h"
#include "vallis/chem/mmpa/opportunity.h"
#include "vallis/chem/mmpa/pair_query.h"
#include "vallis/chem/mmpa/query_options.h"
#include "vallis/chem/mmpa/ring_perception.h"
#include "vallis/chem/mmpa/series.h"
#include "vallis/chem/mmpa/transform.h"
#include "vallis/chem/mmpa/transform_application.h"
#include "vallis/chem/mmpa/transform_query.h"

#include <oechem.h>

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief Resolve the effective analyze() worker count.
/// \param explicit_threads Set when the caller passed an explicit count (the
///        presence channel); empty means resolve from the environment.
/// \returns A count >= 1, clamped to hardware_concurrency() when known.
unsigned int resolve_analyze_threads(std::optional<unsigned int> explicit_threads);

/// \brief User-facing matched-pair analyzer.
///
/// Const methods may run concurrently with each other on several threads. A
/// mutating method must not run while any other method of the same analyzer
/// runs on another thread, including DuckDBStore::SaveAnalyzer reading it;
/// the Python bindings release the GIL for the long const calls, so this holds
/// for Python threads too.
class Analyzer {
public:
    /// \brief Property values of one molecule, keyed by property name.
    using PropertyValues = std::unordered_map<std::string, double>;
    /// \brief Property values keyed by the molecule's external ID.
    using PropertyMap = std::unordered_map<std::string, PropertyValues>;

    /// \brief Create a fragmentation analyzer that desalts with the bundled salt patterns.
    Analyzer();

    /// \brief Create an analyzer for the named method that desalts with the
    /// bundled salt patterns.
    ///
    /// Desalting is on from the start, as oemmpa's Python Analyzer had it, so
    /// C++ and Python analyses of the same input agree; ClearDesalting()
    /// turns it off.
    explicit Analyzer(const std::string& method_name);

    /// \brief Return the selected analysis method name.
    const std::string& GetMethodName() const;

    /// \brief Apply a fragmentation update, all or nothing.
    ///
    /// These settings apply to the fragmentation method, and to an MCS method
    /// while series enumeration is on (SetSeriesEnumeration(true)), where they
    /// configure the auxiliary series pass. Every field is checked, and the cut
    /// SMARTS compiled, before anything changes, so an update that throws
    /// leaves every setting as it was. A field the update leaves empty keeps
    /// its value, including the cut SMARTS when only the cut counts change. An
    /// empty update changes nothing and keeps the current analysis.
    ///
    /// \throws std::invalid_argument When update.Validate() refuses the update.
    /// \throws InvalidQueryError When neither the method nor series enumeration
    ///         uses fragmentation settings, or a SMARTS is invalid.
    /// \throws FragmentationError When the resulting cut counts are out of order
    ///         or zero.
    void ConfigureFragmentation(const FragmentationUpdate& update);

    /// \brief Configure wizepairz-method MCS identity fraction.
    void SetWizePairZIdentityFraction(double fraction);

    /// \brief Configure wizepairz-method maximum environment radius.
    void SetWizePairZMaxEnvironmentRadius(unsigned int radius);

    /// \brief Choose how a molecule RDKit's ring perception would refuse is treated.
    ///
    /// Forwards to the active method; every method supports both policies.
    /// CONSULTED is the default. See RingPerceptionPolicy.
    void SetRingPerceptionPolicy(RingPerceptionPolicy policy);
    RingPerceptionPolicy GetRingPerceptionPolicy() const;

    /// \brief Configure the shared desalter from the desalt module's compiled-in salt
    /// (and optional solvent) patterns. Applied to every molecule added
    /// afterward.
    ///
    /// This is the default, no-file path — the bundled patterns live inside the
    /// desalt module, so nothing needs to be resolved on disk.
    ///
    /// \param strip_solvents When true, also apply the bundled solvent set.
    /// \param aggressive When true, desalt single-component inputs too; when
    ///   false (default), single-component molecules are ingested unchanged.
    void ConfigureDesalting(bool strip_solvents = false, bool aggressive = false);

    /// \brief Configure the shared desalter from a salt file and optional
    /// solvent file. Applied to every molecule added afterward.
    ///
    /// \param salt_path Required salt pattern file.
    /// \param solvent_path Optional solvent pattern file.
    /// \param aggressive When true, desalt single-component inputs too; when
    ///   false (default), single-component molecules are ingested unchanged.
    void ConfigureDesaltingFromFiles(const std::string& salt_path,
                                     const std::string& solvent_path = "", bool aggressive = false);

    /// \brief Remove the desalter so molecules are ingested unchanged.
    void ClearDesalting();

    /// \brief The desalter applied to molecules added from now on, or null
    /// when desalting is cleared.
    ///
    /// Query-side code desalts a caller's molecule with it, so the molecule
    /// is treated as the stored ones were.
    const desalt::Desalter* GetDesalter() const;

    /// \brief Names of the salt patterns that stripped a component from a molecule.
    ///
    /// \param external_id The ID AddMolecule returned.
    /// \returns The pattern names, empty when nothing was stripped. The
    ///          reference is valid until the next molecule is added, Clear()
    ///          is called or the analyzer is destroyed.
    /// \throws std::out_of_range When no molecule has the ID; the message is
    ///         the ID. Python sees KeyError, as oemmpa's dict lookup raised.
    const std::vector<std::string>& GetStrippedNames(const std::string& external_id) const;

    /// \brief Add a molecule from SMILES and return its external ID.
    ///
    /// An empty ID generates ``molecule_<N>`` with oemmpa's rule: N counts
    /// from 1 and skips any ID already in use. The number is drawn before the
    /// molecule is parsed, so a molecule that is refused still uses it up.
    /// Given IDs must be unique. Adding a molecule invalidates prior analysis
    /// results until Analyze() is called again. The molecule is recorded as
    /// accepted in GetLoadReport(); a refused one records nothing, as the
    /// exception is the caller's signal, and a loader that continues past it
    /// records the row with RecordLoadRejection().
    ///
    /// \param smiles The molecule; kept as given in GetInputSmiles().
    /// \param external_id The molecule's ID, or empty to generate one.
    /// \returns The given or generated external ID.
    /// \throws DuplicateIdError When a given ID is already in use.
    /// \throws InvalidMoleculeError When the SMILES cannot be read or
    ///         desalting removes every component.
    std::string AddMolecule(const std::string& smiles, const std::string& external_id = "");

    /// \brief Add a molecule object and return its external ID.
    ///
    /// IDs are assigned and GetLoadReport() is kept as for the SMILES
    /// overload. GetInputSmiles() keeps the molecule's SMILES before
    /// desalting, as oemmpa's Python wrote it.
    std::string AddMolecule(const OEChem::OEMolBase& mol, const std::string& external_id = "");

    /// \brief Store a numeric property for a molecule external ID.
    ///
    /// The external ID and property name must be non-empty, and the external
    /// ID must already be known. Adding or replacing a property invalidates
    /// prior analysis results until Analyze() is called again.
    void AddProperty(const std::string& external_id, const std::string& name, double value);

    /// \brief Add the molecules of a SMILES file.
    ///
    /// The file is read by read_smiles_file, which the DuckDB store also
    /// uses, and each row is added with AddMolecule, so a row without an ID
    /// gets a generated one. A row that cannot be read or added is recorded at
    /// its line and the load continues. GetLoadReport() gets each accepted
    /// row once, through AddMolecule, and then the file's errors.
    ///
    /// \param path SMILES file to read; a ``.gz`` path is decompressed.
    /// \param options Delimiter and header row.
    /// \returns The accepted IDs and the rejected rows, in file order.
    /// \throws StorageError When the file cannot be opened or decompressed.
    LoadReport AddMoleculesFromSmilesFile(const std::string& path,
                                          const SmilesFileOptions& options = {});

    /// \brief Record a rejected row of a molecule load in GetLoadReport().
    ///
    /// For loaders that add rows one at a time through AddMolecule, such as
    /// Python's row and dataframe loaders: AddMolecule records the accepted
    /// rows itself, and a refused call records nothing, so the loader records
    /// the refusal here, as AddMoleculesFromSmilesFile does for its rows.
    ///
    /// \param row The row's number in the loader's own source, from 1.
    /// \param message Why the row was rejected.
    void RecordLoadRejection(unsigned int row, const std::string& message);

    /// \brief Add numeric properties from a CSV file, as the DuckDB store does.
    ///
    /// The file is read by read_property_csv. Each row's ID must name a
    /// molecule already added, or the row is rejected whole with the store's
    /// message; blank and ``*`` values are skipped.
    ///
    /// \param path CSV file to read.
    /// \param id_column Header of the ID column.
    /// \param properties Property columns to read; empty for every column
    ///   except the ID.
    /// \returns The accepted IDs and the rejected rows, in file order. They are
    ///   not appended to GetLoadReport(), which holds molecule loads only.
    /// \throws StorageError When the file cannot be opened or its header or the
    ///   requested columns are invalid.
    LoadReport AddPropertiesFromCsvFile(const std::string& path,
                                        const std::string& id_column = "id",
                                        const std::vector<std::string>& properties = {});

    /// \brief Run matched-pair analysis for the current molecule set.
    ///
    /// Successful analysis is required before querying pairs or transforms.
    /// Run analysis; resolves worker count from VALLIS_MMPA_ANALYZE_THREADS (else 1).
    void Analyze();
    /// Run analysis with an explicit worker count (opt-in parallelism).
    void Analyze(unsigned int threads);

    /// \brief Return the number of workers the last Analyze() spawned (1 for serial path).
    ///
    /// With series enumeration on an MCS method, it is the larger of the two
    /// passes' counts, because the auxiliary pass runs after the MCS pass.
    unsigned int LastAnalyzeWorkerCount() const;

    /// \brief Return analyzed matched pairs with default query options.
    ///
    /// Default options bound variable fragments at 10 heavy atoms; pass options
    /// with SetMaxVariableHeavies(-1) to remove the limit.
    ///
    /// Throws if Analyze() has not succeeded since the last mutation.
    std::vector<MatchedPair> GetPairs() const;

    /// \brief Return analyzed matched pairs filtered by query options.
    ///
    /// Taken by value: the Python wrapper releases the GIL around this call and
    /// must not read a Python-owned options object through a reference while
    /// another thread can change it.
    ///
    /// Throws if Analyze() has not succeeded since the last mutation.
    std::vector<MatchedPair> GetPairs(QueryOptions options) const;

    /// \brief Return transforms grouped from pairs with default query options.
    ///
    /// Default options bound variable fragments at 10 heavy atoms; pass options
    /// with SetMaxVariableHeavies(-1) to remove the limit.
    ///
    /// Throws if Analyze() has not succeeded since the last mutation.
    std::vector<Transform> GetTransforms() const;

    /// \brief Return transforms grouped from pairs filtered by query options.
    ///
    /// Results are not cached: each call re-runs filtering, scoring, and
    /// property injection over the pairs (GetTransforms is GetPairs followed by
    /// grouping). Callers that need both the pairs and the transforms for the
    /// same options should retain the returned vectors rather than re-querying.
    ///
    /// Taken by value: the Python wrapper releases the GIL around this call and
    /// must not read a Python-owned options object through a reference while
    /// another thread can change it.
    ///
    /// Throws if Analyze() has not succeeded since the last mutation.
    std::vector<Transform> GetTransforms(QueryOptions options) const;

    /// \brief A chainable query over the analyzed pairs, with default query options.
    ///
    /// The pairs are computed once per analysis and shared, read-only, by
    /// every query over them; Analyze() starts a new list.
    ///
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    PairQuery QueryPairs() const;

    /// \brief A chainable query over the analyzed transforms, with default query options.
    ///
    /// The transforms are computed once per analysis and shared, as QueryPairs' pairs are.
    ///
    /// \param objective When set, its property's statistics are attached with
    ///        its direction and aggregation, as oemmpa's objective view did.
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    /// \throws std::invalid_argument When objective->Validate() refuses the objective.
    TransformQuery QueryTransforms(const std::optional<Objective>& objective = std::nullopt) const;

    /// \brief Counts of the analysis: oemmpa's ``AnalysisResult.summary()``.
    ///
    /// The pairs and transforms are those of GetPairs() and GetTransforms(),
    /// the series those of GetSeries(), and the properties GetPropertyNames().
    ///
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    AnalysisSummary GetSummary() const;

    /// \brief Products of applying the analysed transforms to a molecule.
    ///
    /// oemmpa's ``AnalysisResult.generate``. With an objective, only the
    /// transforms whose predicted delta improves it are applied, best first,
    /// and each product carries its transform's statistics. The source is
    /// desalted as added molecules are. Each product lists the analysed
    /// molecules whose input SMILES, canonicalized, is the product's SMILES,
    /// in the order they were added; that lookup is built by the first call
    /// after each successful Analyze().
    ///
    /// \param source Source molecule SMILES.
    /// \param options Objective, evidence floor and transforms to apply.
    /// \returns Products in transform order, one per distinct (SMILES, transform).
    /// \throws std::invalid_argument When options.Validate() refuses the options.
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    /// \throws InvalidMoleculeError When the source cannot be read.
    /// \throws InvalidQueryError For an unsupported transform when
    ///     options.skip_unsupported is false.
    /// \throws RingPerceptionError For an unsupported transform when
    ///     options.skip_unsupported is false.
    std::vector<GeneratedProduct> Generate(const std::string& source,
                                           const GenerateOptions& options = {}) const;

    /// \brief The improving transforms, products and observed pairs for one molecule.
    ///
    /// oemmpa's ``AnalysisResult.opportunities``. A source that is an
    /// analysed molecule's ID uses that molecule's input SMILES and its own
    /// outgoing pairs; any other source is SMILES, labelled
    /// options.source_id, and draws on every pair. As in oemmpa, the rules
    /// are ranked by the average whatever the objective's aggregation, and
    /// the products are generated with the objective's aggregation.
    ///
    /// \throws std::invalid_argument When options.Validate() refuses the options.
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    /// \throws InvalidMoleculeError When a non-ID source cannot be read.
    /// \throws MissingPropertyError When a candidate pair lacks the property.
    Opportunity FindOpportunities(const std::string& source,
                                  const OpportunityOptions& options = {}) const;

    /// \brief Return the matched molecular series of the analysed index (the baseline view).
    ///
    /// Exactly GetSeries(false). Empty for a method that does not produce
    /// series (see ProducesSeries). Throws if Analyze() has not succeeded since
    /// the last mutation.
    std::vector<Series> GetSeries() const;

    /// \brief Return the matched molecular series in the chosen view.
    ///
    /// \param include_up_enumerated False for the baseline view, in which every
    ///        compound is one the enumeration observed; true for the labelled
    ///        view, which adds the up-enumerated guesses that attach to a series
    ///        the observed compounds formed, each labelled ConstantUp or
    ///        VariableUp. The same series exist in both views.
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    std::vector<Series> GetSeries(bool include_up_enumerated) const;

    /// \brief Return the matched molecular series a selection keeps.
    ///
    /// The view is selection.include_up_enumerated's; the bounds apply as
    /// DuckDBStore::GetSeries applies them, so an analysis and the store it was
    /// saved to select the same series (ids aside). The selection is taken by
    /// value, as the store's is, because the Python binding releases the GIL
    /// for this read and the copy is the snapshot it works from.
    /// \throws AnalysisStateError If Analyze() has not succeeded since the last mutation.
    std::vector<Series> GetSeries(SeriesSelection selection) const;

    /// \brief Whether this analysis enumerates series: GetSeriesEnumeration().
    bool ProducesSeries() const;

    /// \brief Choose whether this analysis enumerates matched molecular series.
    ///
    /// The fragmentation method always does, so true is accepted with no effect
    /// and false is rejected. An MCS method does not by default. With the flag
    /// on, Analyze() also runs an auxiliary fragmentation pass over the
    /// retained molecule records with this analyzer's fragmentation settings:
    /// GetSeries and a saved store then carry series from that pass, while GetPairs
    /// and GetTransforms still come from the MCS method. ConfigureFragmentation
    /// configures that pass while the flag is on and is refused while it is
    /// off. Any change of the flag marks the analysis stale; turning it
    /// off discards the auxiliary pass, and the settings survive.
    ///
    /// \throws InvalidQueryError When false is passed for the fragmentation method.
    void SetSeriesEnumeration(bool enabled);

    /// \brief Whether this analysis enumerates series (always true for the fragmentation method).
    bool GetSeriesEnumeration() const;

    /// \brief Whether the analysis method itself produces series.
    ///
    /// True for the fragmentation method. False for an MCS method, whose
    /// series, when GetSeriesEnumeration() is on, come from the auxiliary
    /// fragmentation pass.
    bool MethodProducesSeries() const;

    /// \brief Throw unless Analyze() has succeeded since the last mutation.
    ///
    /// \throws AnalysisStateError If the analysis has not been run, or a
    ///         later mutation made it stale.
    void RequireAnalyzed() const;

    /// \brief The staged molecule records, in the order they were added.
    const std::vector<MoleculeRecord>& GetMolecules() const;

    /// \brief Internal molecule IDs keyed by external ID.
    const std::unordered_map<std::string, unsigned int>& GetExternalIds() const;

    /// \brief The staged property values, keyed by external ID.
    const PropertyMap& GetProperties() const;

    /// \brief The names of the staged properties, sorted and distinct.
    std::vector<std::string> GetPropertyNames() const;

    /// \brief Each molecule's SMILES before desalting, keyed by external ID.
    const std::map<std::string, std::string>& GetInputSmiles() const;

    /// \brief Every molecule load since construction or Clear().
    ///
    /// Each molecule accepted by AddMolecule, directly or for a row of
    /// AddMoleculesFromSmilesFile, is listed once in the order added, with
    /// its stripped salt names, as oemmpa's loaders recorded accepted rows.
    /// The errors are the rejected rows of each SMILES file load and each
    /// RecordLoadRejection call, in call order; a row number counts in its own
    /// load's source (a line of the file, or a Python loader's row). A refused
    /// direct AddMolecule call throws and records nothing. Property CSV loads are
    /// left out, as oemmpa kept one report per load: appending them would
    /// list each molecule twice and mix the line numbers of two files.
    const LoadReport& GetLoadReport() const;

    /// \brief The fragmentation settings this analyzer applies.
    ///
    /// They configure the fragmentation method, or the auxiliary series pass
    /// of an MCS method while series enumeration is on.
    const FragmentationSettings& GetFragmentationSettings() const;

    /// \brief Reset molecules, properties, external IDs, the internal and
    /// generated ID sequences, input SMILES, the load report and analysis state.
    ///
    /// The desalter and the method's settings are configuration and stay.
    void Clear();

private:
    std::string AssignExternalId(const std::string& external_id);
    std::string CommitMolecule(const MoleculeRecord& record, std::string input_smiles);
    void RejectDuplicateExternalId(const std::string& external_id) const;
    void RequireKnownExternalId(const std::string& external_id) const;
    void RunAnalysis(unsigned int threads);
    Fragmenter RequireFragmenter();
    void CommitFragmenter(const Fragmenter& fragmenter,
                          std::optional<std::vector<std::string>> cut_smarts);
    std::vector<MatchedPair> InjectProperties(std::vector<MatchedPair> pairs) const;

    /// Canonical input SMILES to the IDs of the molecules that have it.
    using KnownProductIndex = std::unordered_map<std::string, std::vector<std::string>>;
    struct AnalysisCache;

    /// The default-option pairs, transforms and known-product lookup of the
    /// current analysis, each built by its first caller.
    std::shared_ptr<const std::vector<MatchedPair>> SharedPairs() const;
    std::shared_ptr<const std::vector<Transform>> SharedTransforms() const;
    std::shared_ptr<const KnownProductIndex> SharedKnownProducts() const;
    /// The cache, emptied first if it belongs to an earlier analysis; the
    /// caller holds its mutex.
    AnalysisCache& CurrentCache() const;
    const std::shared_ptr<const std::vector<MatchedPair>>& CachedPairs() const;

    /// Generate's body, for a query already filtered and ranked.
    std::vector<GeneratedProduct> GenerateFromQuery(const std::string& source_smiles,
                                                    const TransformQuery& query, int min_evidence,
                                                    bool skip_unsupported) const;

    std::unique_ptr<AnalysisMethod> method_;
    std::string method_name_;
    // Internal IDs count from 1 and advance only when a record is pushed, so
    // molecules_[internal_id - 1] is that molecule's record.
    std::vector<MoleculeRecord> molecules_;
    std::unordered_map<std::string, unsigned int> external_ids_;
    PropertyMap properties_;
    // Kept as properties arrive, so GetPropertyNames never scans properties_.
    std::set<std::string> property_names_;
    std::map<std::string, std::string> input_smiles_;
    LoadReport load_report_;
    std::shared_ptr<desalt::Desalter> desalter_;
    unsigned int next_internal_id_ = 1;
    // The next N to try for a generated molecule_<N>. It only moves forward,
    // so each generated ID costs one lookup per used ID it skips, not a scan
    // of every ID.
    std::size_t next_generated_id_ = 1;
    bool analyzed_ = false;
    // Every fragmentation option this analyzer applies, captured from the
    // fragmenter after each committed update and updated by
    // SetRingPerceptionPolicy. It is the store's source for
    // dataset.fragment_options, because the cut strategy has no getter.
    FragmentationSettings fragmentation_settings_;
    // Series enumeration for an MCS method (the fragmentation method ignores
    // it), and the auxiliary pass it builds at Analyze from molecules_.
    bool series_enumeration_ = false;
    std::unique_ptr<AnalysisMethod> series_method_;
    // The auxiliary pass's workers in the last Analyze, or 0 when it ran none.
    unsigned int series_worker_count_ = 0;
    // Counts successful analyses. A cache entry is valid only for the
    // analysis it was built in, and every mutation requires a new Analyze(),
    // so no mutator has to clear the cache itself.
    std::uint64_t analysis_generation_ = 0;
    // oemmpa's AnalysisResult kept its pair, transform and series queries and
    // its known-product lookup once built, so repeated Generate and
    // FindOpportunities calls did not recompute them; this does the same. The
    // mutex guards the builds because the readers are const and may run on
    // several threads; it sits behind a pointer so the analyzer stays movable.
    struct AnalysisCache {
        std::mutex mutex;
        std::uint64_t generation = 0;
        std::shared_ptr<const std::vector<MatchedPair>> pairs;
        std::shared_ptr<const std::vector<Transform>> transforms;
        std::shared_ptr<const KnownProductIndex> known_products;
        std::optional<std::size_t> series_count;
        // Kept apart from transforms so a summary never has to build them.
        std::optional<std::size_t> transform_count;
    };
    std::unique_ptr<AnalysisCache> cache_ = std::make_unique<AnalysisCache>();
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_ANALYZER_H
