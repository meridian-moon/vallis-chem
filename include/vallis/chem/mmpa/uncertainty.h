#ifndef VALLIS_MMPA_UNCERTAINTY_H
#define VALLIS_MMPA_UNCERTAINTY_H

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace vallis::chem::mmpa {

/// \brief How FromMeasurements forms replicate groups.
enum class ReplicateStratification {
    /// Every measurement of a compound and property is one group.
    POOLED,
    /// Measurements of a compound and property from one source are one group.
    WITHIN_SOURCE,
};

/// \brief One row of a long-format measurement table.
struct Measurement {
    std::string compound_id;
    std::string property_name;
    double value = 0.0;
    /// Where the measurement came from. Under WITHIN_SOURCE, measurements
    /// without a source form their own group per compound, as oemmpa grouped
    /// a row whose source column was None; an empty source is a different
    /// group.
    std::optional<std::string> source;
};

/// \brief Settings shared by the replicate estimators, FromReplicateGroups
/// and FromMeasurements; the keywords of oemmpa's ``from_replicate_groups``.
struct ReplicateSettings {
    /// Fewest usable replicate groups (two or more values) a property needs.
    /// Signed because oemmpa accepted any integer: zero or a negative value
    /// sets no minimum.
    int min_groups = 2;
    /// Fewest pooled degrees of freedom a property needs; zero or a negative
    /// value sets no minimum, though a property still needs one degree of
    /// freedom.
    int min_df = 3;
    /// Advisory scale label, such as ``"log10"``; not enforced.
    std::optional<std::string> scale;

    /// \brief Check the settings.
    ///
    /// oemmpa accepted any value of these keywords, so nothing is rejected;
    /// the estimators call it so that a check added here covers every entry
    /// point, as the other settings structs do.
    void Validate() const;
};

/// \brief Per-property experimental uncertainty (``sigma_exp``) for the
/// Kramer statistics.
///
/// A property's value is either known (FromSigma, WithSigma), which the Kramer
/// overlay treats with the normal distribution, or estimated from replicates
/// as a pooled within-group standard deviation, which it treats with Student's
/// t on the pooled degrees of freedom. The object is independent of any
/// matched-pair data.
class ExperimentalUncertainty {
public:
    /// \brief An uncertainty that covers no property.
    ExperimentalUncertainty() = default;

    /// \brief Known ``sigma_exp`` values, one per property.
    ///
    /// \param sigma Property name to ``sigma_exp``.
    /// \param scale Advisory scale label, such as ``"log10"``; not enforced.
    /// \returns An uncertainty whose values are all known.
    /// \throws std::invalid_argument When a value is negative or not finite.
    static ExperimentalUncertainty FromSigma(const std::map<std::string, double>& sigma,
                                             const std::optional<std::string>& scale = {});

    /// \brief A known ``sigma_exp`` for one property.
    ///
    /// \param sigma The ``sigma_exp`` value.
    /// \param property_name Property it applies to.
    /// \param scale Advisory scale label.
    /// \returns An uncertainty covering ``property_name``.
    /// \throws std::invalid_argument When ``sigma`` is negative or not finite.
    static ExperimentalUncertainty FromSigma(double sigma, const std::string& property_name,
                                             const std::optional<std::string>& scale = {});

    /// \brief Estimate ``sigma_exp`` from pre-grouped replicate values.
    ///
    /// Each property's estimate is the pooled within-group standard deviation
    /// ``sqrt(SS / df)`` over its groups of two or more values, where ``SS``
    /// sums the squared deviations from each group's mean and ``df`` sums
    /// each group's size less one. Groups of one value are ignored.
    ///
    /// \param groups Property name to its replicate groups.
    /// \param settings Minimum signal and scale label.
    /// \returns An uncertainty whose values are all estimated.
    /// \throws std::invalid_argument When a property has too few usable
    ///     groups or degrees of freedom (the message starts with
    ///     ``insufficient replicate signal``), a pooled sigma is not finite
    ///     (a NaN or infinite value), or no property is given.
    static ExperimentalUncertainty FromReplicateGroups(
        const std::map<std::string, std::vector<std::vector<double>>>& groups,
        const ReplicateSettings& settings = {});

    /// \brief Estimate ``sigma_exp`` for one property from replicate groups.
    ///
    /// \param groups The property's replicate groups.
    /// \param property_name Property they measure.
    /// \param settings Minimum signal and scale label.
    /// \returns An uncertainty covering ``property_name``.
    /// \throws std::invalid_argument As FromReplicateGroups.
    static ExperimentalUncertainty FromReplicateGroups(
        const std::vector<std::vector<double>>& groups, const std::string& property_name,
        const ReplicateSettings& settings = {});

    /// \brief Estimate ``sigma_exp`` from a long-format measurement table.
    ///
    /// Repeated measurements of one compound and property (from one source,
    /// under WITHIN_SOURCE) form a replicate group; the estimate is then
    /// FromReplicateGroups'.
    ///
    /// \param measurements The table's rows.
    /// \param stratify How replicate groups are formed.
    /// \param settings Minimum signal and scale label.
    /// \returns An uncertainty whose values are all estimated.
    /// \throws std::invalid_argument As FromReplicateGroups.
    static ExperimentalUncertainty FromMeasurements(
        const std::vector<Measurement>& measurements,
        ReplicateStratification stratify = ReplicateStratification::POOLED,
        const ReplicateSettings& settings = {});

    /// \brief The ``sigma_exp`` of a property.
    ///
    /// \throws std::out_of_range When the property is not covered; the
    ///     message is the property name.
    double Sigma(const std::string& property_name) const;

    /// \brief Pooled degrees of freedom of an estimated property; std::nullopt
    /// when the value is known or the property is not covered.
    std::optional<unsigned int> DegreesOfFreedom(const std::string& property_name) const;

    /// \brief Whether the property's value was estimated from replicates.
    bool IsEstimated(const std::string& property_name) const;

    /// \brief Usable replicate groups behind an estimated property; zero when
    /// the value is known or the property is not covered.
    unsigned int NGroups(const std::string& property_name) const;

    /// \brief Whether a ``sigma_exp`` is known for the property.
    bool Has(const std::string& property_name) const;

    /// \brief The covered property names, sorted.
    std::vector<std::string> Properties() const;

    /// \brief Label of how the values were obtained: ``"direct"`` or
    /// ``"pooled-replicate-sd"``.
    const std::string& GetMethod() const;

    /// \brief The advisory scale label, if one was given.
    const std::optional<std::string>& GetScale() const;

    /// \brief A copy with some values replaced by known ones.
    ///
    /// \param overrides Property name to its known ``sigma_exp``.
    /// \returns The copy; this object is unchanged.
    /// \throws std::invalid_argument When a value is negative or not finite.
    ExperimentalUncertainty WithSigma(const std::map<std::string, double>& overrides) const;

private:
    struct Entry {
        double sigma = 0.0;
        /// Set exactly when the value was estimated, which is what selects
        /// Student's t over the normal distribution.
        std::optional<unsigned int> degrees_of_freedom;
        unsigned int n_groups = 0;
    };

    const Entry* Find(const std::string& property_name) const;

    /// An uncertainty with no property yet, labelled as a replicate estimate.
    static ExperimentalUncertainty EmptyEstimate(const ReplicateSettings& settings);

    /// Pool one property's replicate groups and record the estimate.
    void AddPooledEstimate(const std::string& property_name,
                           const std::vector<std::vector<double>>& groups,
                           const ReplicateSettings& settings);

    std::map<std::string, Entry> entries_;
    std::string method_ = "direct";
    std::optional<std::string> scale_;
};

} // namespace vallis::chem::mmpa

#endif // VALLIS_MMPA_UNCERTAINTY_H
