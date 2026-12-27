#ifndef VALLIS_MMPA_ANALYZER_H
#define VALLIS_MMPA_ANALYZER_H

#include "vallis/chem/desalt/desalter.h"
#include "vallis/chem/mmpa/analysis_method.h"
#include "vallis/chem/mmpa/fragmentation_settings.h"
#include "vallis/chem/mmpa/fragmenter.h"
#include "vallis/chem/mmpa/input_files.h"
#include "vallis/chem/mmpa/load_report.h"
#include "vallis/chem/mmpa/matched_pair.h"
#include "vallis/chem/mmpa/molecule_record.h"
#include "vallis/chem/mmpa/query_options.h"
#include "vallis/chem/mmpa/ring_perception.h"
#include "vallis/chem/mmpa/series.h"
#include "vallis/chem/mmpa/transform.h"

#include <oechem.h>

#include <cstddef>
#include <map>
#include <memory>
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

    /// \brief Transactionally configure fragmentation-method controls.
    ///
    /// These controls, like every SetFragmentation and ClearFragmentation
    /// setter, apply to the fragmentation method, and to an MCS method while
    /// series enumeration is on (SetSeriesEnumeration(true)), where they
    /// configure the auxiliary series pass.
    void ConfigureFragmentation(bool set_min_cuts, unsigned int min_cuts, bool set_max_cuts,
                                unsigned int max_cuts, bool set_max_cut_bonds,
                                unsigned int max_cut_bonds, bool set_max_heavy_atoms,
                                unsigned int max_heavy_atoms, bool clear_max_heavy_atoms,
                                bool set_max_rotatable_bonds, unsigned int max_rotatable_bonds,
                                bool clear_max_rotatable_bonds, bool set_rotatable_smarts,
                                const std::string& rotatable_smarts, bool set_cut_smarts,
                                const std::string& cut_smarts);

    /// \brief Transactionally configure fragmentation-method controls.
    void ConfigureFragmentation(bool set_min_cuts, unsigned int min_cuts, bool set_max_cuts,
                                unsigned int max_cuts, bool set_max_cut_bonds,
                                unsigned int max_cut_bonds, bool set_max_heavy_atoms,
                                unsigned int max_heavy_atoms, bool clear_max_heavy_atoms,
                                bool set_max_rotatable_bonds, unsigned int max_rotatable_bonds,
                                bool clear_max_rotatable_bonds, bool set_rotatable_smarts,
                                const std::string& rotatable_smarts);

    /// \brief Configure fragmentation-method minimum cut count.
    void SetFragmentationMinCuts(unsigned int min_cuts);

    /// \brief Configure fragmentation-method maximum cut count.
    void SetFragmentationMaxCuts(unsigned int max_cuts);

    /// \brief Configure fragmentation-method candidate cut-bond guard.
    void SetFragmentationMaxCutBonds(unsigned int max_cut_bonds);

    /// \brief Configure fragmentation-method maximum molecule heavy atom count.
    void SetFragmentationMaxHeavyAtoms(unsigned int max_heavy_atoms);

    /// \brief Configure fragmentation-method maximum rotatable bond count.
    void SetFragmentationMaxRotatableBonds(unsigned int max_rotatable_bonds);

    /// \brief Cap the up-enumerations one role assignment may attempt.
    ///
    /// Forwards to Fragmenter::SetMaxUpEnumerations. The cap is per role
    /// assignment (one constant/variable orientation of one cut combination)
    /// and counts the attempts made beyond that assignment's baseline record:
    /// N permits the baseline plus N further attempted emissions, and the
    /// (N+2)th attempt throws. Attempts are charged before deduplication, so a
    /// configuration later discarded as a duplicate still consumes budget; 0
    /// permits the baseline record alone. Every unsigned int value is honoured,
    /// and the default of 1000 matches mmpdb. Without this the cap is
    /// unreachable from the public API, because the fragmenter accessors are
    /// private.
    ///
    /// \param max_up_enumerations Attempted up-enumerations permitted beyond the
    ///        baseline record of one role assignment.
    void SetFragmentationMaxUpEnumerations(unsigned int max_up_enumerations);

    /// \brief Clear fragmentation-method maximum molecule heavy atom count.
    void ClearFragmentationMaxHeavyAtoms();

    /// \brief Clear fragmentation-method maximum rotatable bond count.
    void ClearFragmentationMaxRotatableBonds();

    /// \brief Configure fragmentation-method SMARTS used to count rotatable bonds.
    void SetFragmentationRotatableSmarts(const std::string& rotatable_smarts);

    /// \brief Configure fragmentation-method SMARTS used to select cut bonds.
    void SetFragmentationCutSmarts(const std::string& cut_smarts);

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
    /// exception is the caller's signal.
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

    /// \brief Whether this analysis enumerates series: GetSeriesEnumeration().
    bool ProducesSeries() const;

    /// \brief Choose whether this analysis enumerates matched molecular series.
    ///
    /// The fragmentation method always does, so true is accepted with no effect
    /// and false is rejected. An MCS method does not by default. With the flag
    /// on, Analyze() also runs an auxiliary fragmentation pass over the
    /// retained molecule records with this analyzer's fragmentation settings:
    /// GetSeries and a saved store then carry series from that pass, while GetPairs
    /// and GetTransforms still come from the MCS method. The fragmentation
    /// setters configure that pass while the flag is on and are refused while
    /// it is off. Any change of the flag marks the analysis stale; turning it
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
    /// The errors are the rejected rows of each SMILES file load, in call
    /// order; their rows are lines of that load's file. A refused direct
    /// AddMolecule call throws and records nothing. Property CSV loads are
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
    void CommitFragmenter(const Fragmenter& fragmenter);
    void CommitFragmenter(const Fragmenter& fragmenter,
                          std::optional<std::vector<std::string>> cut_smarts);
    std::vector<MatchedPair> InjectProperties(std::vector<MatchedPair> pairs) const;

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
    // fragmenter after each committed setter and updated by
    // SetRingPerceptionPolicy. It is the store's source for
    // dataset.fragment_options, because the cut strategy has no getter.
    FragmentationSettings fragmentation_settings_;
    // Series enumeration for an MCS method (the fragmentation method ignores
    // it), and the auxiliary pass it builds at Analyze from molecules_.
    bool series_enumeration_ = false;
    std::unique_ptr<AnalysisMethod> series_method_;
    // The auxiliary pass's workers in the last Analyze, or 0 when it ran none.
    unsigned int series_worker_count_ = 0;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_ANALYZER_H
