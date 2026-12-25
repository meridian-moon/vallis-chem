#include "align_runs.h"
#include "construct.h"
#include "vallis/chem/annotation/annotation_set.h"
#include "vallis/chem/annotation/sequence.h"

#include <oebio.h>
#include <oechem.h>

#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::annotation {

namespace {

std::string fixed3(double value) {
    std::vector<char> buffer(32);
    std::snprintf(buffer.data(), buffer.size(), "%.3f", value);
    return buffer.data();
}

SequenceMap align_component(AnnotationSet& set, const std::string& reference_id,
                            const OEChem::OEMolBase& mol, const std::string& component,
                            const std::string& chain, const AlignmentOptions& options) {
    if (!set.HasReference(reference_id)) {
        throw std::invalid_argument("unknown reference '" + reference_id + "'");
    }
    const ReferenceSequence reference = set.GetReference(reference_id);
    Construct construct = build_construct(mol, chain, component);

    std::string codes;
    codes.reserve(construct.residues.size());
    for (const ConstructResidue& residue : construct.residues) {
        codes.push_back(residue.code);
    }
    SequenceMap map(reference_id, chain, component,
                    align_runs(reference.sequence, codes, AlignmentMode::SEMI_GLOBAL,
                               options.gap_open, options.gap_extend),
                    std::move(construct.residues));
    map.Recompute(reference);
    if (map.GetIdentity() < options.min_identity || map.GetCoverage() < options.min_coverage) {
        throw std::invalid_argument(
            "alignment of chain " + chain + " to " + reference_id + " reached identity " +
            fixed3(map.GetIdentity()) + " and coverage " + fixed3(map.GetCoverage()) + ", below " +
            fixed3(options.min_identity) + " / " + fixed3(options.min_coverage));
    }
    set.AddSequenceMap(map);
    return map;
}

} // namespace

std::vector<Run> align_sequences(const std::string& reference, const std::string& construct,
                                 AlignmentMode mode, int gap_open, int gap_extend) {
    return align_runs(reference, construct, mode, gap_open, gap_extend);
}

SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id,
                               const OEChem::OEMolBase& mol, const std::string& chain,
                               const AlignmentOptions& options) {
    return align_component(set, reference_id, mol, "", chain, options);
}

SequenceMap align_to_reference(AnnotationSet& set, const std::string& reference_id,
                               const OEBio::OEDesignUnit& du, const std::string& component,
                               const std::string& chain, const AlignmentOptions& options) {
    for (OESystem::OEIter<std::pair<std::string, const OEChem::OEMolBase&>> tagged =
             du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All);
         tagged; ++tagged) {
        if (tagged->first == component) {
            return align_component(set, reference_id, tagged->second, component, chain, options);
        }
    }
    throw std::invalid_argument("design unit has no component '" + component + "'");
}

} // namespace vallis::chem::annotation
