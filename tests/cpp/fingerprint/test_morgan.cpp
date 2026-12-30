#include <gtest/gtest.h>

#include "vallis/chem/descriptor/counted_keys.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/morgan.h"

#include <oechem.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

OEChem::OEGraphMol mol_from_smiles(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("Failed to parse test SMILES: " + smiles);
    }
    return mol;
}

const descriptor::CountedIntegerKeys& morgan_values(const descriptor::Row& descriptors) {
    return descriptors.Value("morgan").CountedIntegerKeys();
}

std::uint64_t total_count(const descriptor::CountedIntegerKeys& values) {
    return std::accumulate(values.counts.begin(), values.counts.end(), std::uint64_t{0});
}

} // namespace

TEST(MorganTest, DefaultOptionsMatchExpectedPublicDefaults) {
    const MorganOptions options;

    EXPECT_EQ(options.radius, 2u);
    EXPECT_EQ(options.num_bits, 2048u);
    EXPECT_FALSE(options.use_chirality);
    EXPECT_TRUE(options.use_bond_types);
    EXPECT_FALSE(options.only_nonzero_invariants);
    EXPECT_TRUE(options.include_ring_membership);
    EXPECT_FALSE(options.include_redundant_environments);
    EXPECT_FALSE(options.count_simulation);
    EXPECT_EQ(options.count_bounds, std::vector<std::uint32_t>({1u, 2u, 4u, 8u}));
}

TEST(MorganTest, RejectsInvalidOptions) {
    const auto mol = mol_from_smiles("CCO");

    MorganOptions zero_bits;
    zero_bits.num_bits = 0;
    EXPECT_THROW(morgan(mol, zero_bits), std::invalid_argument);

    MorganOptions empty_count_bounds;
    empty_count_bounds.count_simulation = true;
    empty_count_bounds.count_bounds.clear();
    EXPECT_THROW(morgan(mol, empty_count_bounds), std::invalid_argument);

    MorganOptions too_many_count_bounds;
    too_many_count_bounds.count_simulation = true;
    too_many_count_bounds.num_bits = 4;
    too_many_count_bounds.count_bounds = {1u, 2u, 4u, 8u};
    EXPECT_THROW(morgan(mol, too_many_count_bounds), std::invalid_argument);

    MorganOptions simulated_count_fp;
    simulated_count_fp.count_simulation = true;
    EXPECT_THROW(morgan_count(mol, simulated_count_fp), std::invalid_argument);
}

TEST(MorganTest, GeneratedFingerprintCarriesStrictMorganSpec) {
    const auto mol = mol_from_smiles("c1ccccc1");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 128;
    options.use_bond_types = false;
    options.only_nonzero_invariants = true;
    options.include_ring_membership = false;
    options.include_redundant_environments = true;
    options.count_simulation = true;
    options.count_bounds = {1u, 3u, 7u};

    const auto fp = morgan(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 128u);
    EXPECT_EQ(spec.size_bits, 128u);
    EXPECT_EQ(spec.value_type, ValueType::BINARY);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "Morgan");
    EXPECT_EQ(spec.source_version, "Morgan-2026.03.1");
    EXPECT_EQ(spec.parameters,
              "radius=1;num_bits=128;use_chirality=false;use_features=false;"
              "use_bond_types=false;"
              "only_nonzero_invariants=true;include_ring_membership=false;"
              "include_redundant_environments=true;count_simulation=true;"
              "count_bounds=1,3,7");
}

TEST(MorganGeneratorTest, FingerprintMatchesFunctionalApiForDefaultOptions) {
    const auto mol = mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O");
    const MorganOptions options;

    const MorganGenerator generator(options);
    const auto generated = generator.Fingerprint(mol);
    const auto functional = morgan(mol, options);

    EXPECT_EQ(generated.Spec(), functional.Spec());
    EXPECT_EQ(generated.Words(), functional.Words());
    EXPECT_EQ(generated.CountOnBits(), functional.CountOnBits());
}

TEST(MorganGeneratorTest, FingerprintMatchesFunctionalApiForNonDefaultOptions) {
    const auto mol = mol_from_smiles("c1ccc(O)cc1");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 512;
    options.use_bond_types = false;
    options.only_nonzero_invariants = true;
    options.include_ring_membership = false;
    options.include_redundant_environments = true;

    const MorganGenerator generator(options);
    const auto generated = generator.Fingerprint(mol);
    const auto functional = morgan(mol, options);

    EXPECT_EQ(generated.Spec(), functional.Spec());
    EXPECT_EQ(generated.Words(), functional.Words());
    EXPECT_EQ(generated.CountOnBits(), functional.CountOnBits());
}

TEST(MorganGeneratorTest, AcceptsChiralityOption) {
    const auto mol = mol_from_smiles("F[C@](Cl)(Br)I");
    MorganOptions options;
    options.use_chirality = true;

    const MorganGenerator generator(options);
    const auto generated = generator.Fingerprint(mol);
    const auto functional = morgan(mol, options);

    EXPECT_EQ(generated.Spec(), functional.Spec());
    EXPECT_EQ(generated.Words(), functional.Words());
    EXPECT_GT(generated.CountOnBits(), 0u);
    EXPECT_NE(generated.Spec().parameters.find("use_chirality=true"), std::string::npos);
}

TEST(MorganGeneratorTest, CountSimulationMatchesFunctionalApi) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.num_bits = 256;
    options.count_simulation = true;
    options.count_bounds = {1u, 2u, 4u};

    const MorganGenerator generator(options);
    const auto generated = generator.Fingerprint(mol);
    const auto functional = morgan(mol, options);

    EXPECT_EQ(generated.Spec(), functional.Spec());
    EXPECT_EQ(generated.Words(), functional.Words());
    EXPECT_EQ(generated.CountOnBits(), functional.CountOnBits());
}

TEST(MorganGeneratorTest, ProfileReportsStageTimingsAndGeneratedBits) {
    const auto mol = mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O");
    MorganOptions options;
    options.num_bits = 256;

    const auto profile = profile_morgan(mol, options);
    const auto fingerprint = morgan(mol, options);

    EXPECT_EQ(profile.atom_count, mol.NumAtoms());
    EXPECT_EQ(profile.bond_count, mol.NumBonds());
    EXPECT_GT(profile.event_count, 0u);
    EXPECT_EQ(profile.on_bit_count, fingerprint.CountOnBits());
    EXPECT_GE(profile.graph_seconds, 0.0);
    EXPECT_GE(profile.invariant_seconds, 0.0);
    EXPECT_GE(profile.radius_zero_seconds, 0.0);
    EXPECT_GE(profile.neighborhood_seconds, 0.0);
    EXPECT_GE(profile.duplicate_seconds, 0.0);
    EXPECT_GE(profile.bit_folding_seconds, 0.0);
    EXPECT_GT(profile.TotalSeconds(), 0.0);
}

TEST(MorganGeneratorTest, ConstructorRejectsInvalidOptions) {
    MorganOptions zero_bits;
    zero_bits.num_bits = 0;
    EXPECT_THROW(static_cast<void>(MorganGenerator{zero_bits}), std::invalid_argument);

    MorganOptions empty_count_bounds;
    empty_count_bounds.count_simulation = true;
    empty_count_bounds.count_bounds.clear();
    EXPECT_THROW(static_cast<void>(MorganGenerator{empty_count_bounds}), std::invalid_argument);
}

TEST(MorganGeneratorTest, CountSimulationRejectsSparseAndCountSpecs) {
    MorganOptions options;
    options.count_simulation = true;
    const MorganGenerator gen{options};
    EXPECT_THROW(static_cast<void>(gen.SparseSpec()), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(gen.CountSpec()), std::invalid_argument);
    try {
        static_cast<void>(gen.SparseSpec());
        FAIL() << "SparseSpec did not throw";
    } catch (const std::invalid_argument& error) {
        EXPECT_STREQ(error.what(),
                     "Morgan count simulation is only supported for binary "
                     "fingerprints.");
    }
}

TEST(MorganTest, MatchingOptionsBatchAndDifferentOptionsReject) {
    const auto mol_a = mol_from_smiles("CCO");
    const auto mol_b = mol_from_smiles("CCN");

    MorganOptions options;
    options.num_bits = 128;
    const auto fp_a = morgan(mol_a, options);
    const auto fp_b = morgan(mol_b, options);

    const auto batch = Batch::FromFingerprints({fp_a, fp_b});
    EXPECT_EQ(batch.Size(), 2u);
    EXPECT_EQ(batch.Spec(), fp_a.Spec());

    MorganOptions different_radius = options;
    different_radius.radius = 1;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_radius)}),
                 std::invalid_argument);

    MorganOptions different_bond_types = options;
    different_bond_types.use_bond_types = false;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_bond_types)}),
                 std::invalid_argument);

    MorganOptions different_nonzero = options;
    different_nonzero.only_nonzero_invariants = true;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_nonzero)}),
                 std::invalid_argument);

    MorganOptions different_ring_membership = options;
    different_ring_membership.include_ring_membership = false;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_ring_membership)}),
                 std::invalid_argument);

    MorganOptions different_redundant_environments = options;
    different_redundant_environments.include_redundant_environments = true;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_redundant_environments)}),
                 std::invalid_argument);

    MorganOptions different_count_simulation = options;
    different_count_simulation.count_simulation = true;
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_count_simulation)}),
                 std::invalid_argument);

    MorganOptions different_count_bounds = options;
    different_count_bounds.count_bounds = {1u, 4u, 16u};
    EXPECT_THROW(Batch::FromFingerprints({fp_a, morgan(mol_a, different_count_bounds)}),
                 std::invalid_argument);
}

TEST(MorganTest, GeneratesNonEmptyFingerprintForSimpleMolecule) {
    const auto mol = mol_from_smiles("CCO");

    const auto fp = morgan(mol);

    EXPECT_GT(fp.CountOnBits(), 0u);
}

TEST(MorganTest, GeneratesNonEmptyFingerprintsWithChirality) {
    const auto mol = mol_from_smiles("F[C@](Cl)(Br)I");
    MorganOptions options;
    options.use_chirality = true;

    EXPECT_GT(morgan(mol, options).CountOnBits(), 0u);
    EXPECT_GT(morgan_sparse(mol, options).CountOnBits(), 0u);
    EXPECT_GT(morgan_count(mol, options).NonzeroCount(), 0u);
    EXPECT_GT(morgan_sparse_count(mol, options).NonzeroCount(), 0u);
    EXPECT_GT(descriptor::morgan(mol, options).Size(), 0u);
}

TEST(MorganTest, GeneratesFoldedBinaryFingerprintWithBitMappings) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 2048;

    const auto result = morgan_with_mapping(mol, options);
    const auto fp = result.Fingerprint();
    const auto mappings = result.Mapping();
    const auto bit_ids = mappings.BitIds(0);

    EXPECT_EQ(fp.CountOnBits(), bit_ids.size());
    for (const auto bit_id : bit_ids) {
        EXPECT_TRUE(fp.TestBit(bit_id));
        EXPECT_FALSE(mappings.EnvironmentsForBit(0, bit_id).empty());
    }

    const auto environments = mappings.EnvironmentsForBit(0, 80);
    ASSERT_EQ(environments.size(), 3u);
    EXPECT_EQ(environments[0].AtomId(), 1u);
    EXPECT_EQ(environments[0].Radius(), 0u);
    EXPECT_EQ(environments[1].AtomId(), 3u);
    EXPECT_EQ(environments[1].Radius(), 0u);
    EXPECT_EQ(environments[2].AtomId(), 5u);
    EXPECT_EQ(environments[2].Radius(), 0u);
}

TEST(MorganTest, GeneratesSparseBinaryFingerprintWithRawBitMappings) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.radius = 1;

    const auto result = morgan_sparse_with_mapping(mol, options);
    const auto fp = result.Fingerprint();
    const auto mappings = result.Mapping();
    const auto bit_ids = mappings.BitIds(0);

    EXPECT_EQ(fp.CountOnBits(), bit_ids.size());
    for (const auto bit_id : bit_ids) {
        EXPECT_NE(std::find(fp.Indices().begin(), fp.Indices().end(), bit_id), fp.Indices().end());
        EXPECT_FALSE(mappings.EnvironmentsForBit(0, bit_id).empty());
    }
    EXPECT_FALSE(mappings.EnvironmentsForBit(0, 2245384272u).empty());
}

TEST(MorganTest, GeneratesFoldedCountFingerprintWithBitMappings) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 2048;

    const auto result = morgan_count_with_mapping(mol, options);
    const auto fp = result.Fingerprint();
    const auto mappings = result.Mapping();
    const auto bit_ids = mappings.BitIds(0);

    EXPECT_EQ(fp.NonzeroCount(), bit_ids.size());
    for (const auto bit_id : bit_ids) {
        const auto bit_id32 = static_cast<std::uint32_t>(bit_id);
        EXPECT_NE(std::find(fp.Indices().begin(), fp.Indices().end(), bit_id32),
                  fp.Indices().end());
        EXPECT_FALSE(mappings.EnvironmentsForBit(0, bit_id).empty());
    }

    const auto environments = mappings.EnvironmentsForBit(0, 80);
    ASSERT_EQ(environments.size(), 3u);
    EXPECT_EQ(environments[0].AtomId(), 1u);
    EXPECT_EQ(environments[0].Radius(), 0u);
    EXPECT_EQ(environments[1].AtomId(), 3u);
    EXPECT_EQ(environments[1].Radius(), 0u);
    EXPECT_EQ(environments[2].AtomId(), 5u);
    EXPECT_EQ(environments[2].Radius(), 0u);
}

TEST(MorganTest, GeneratesSparseCountFingerprintWithRawBitMappings) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.radius = 1;

    const auto result = morgan_sparse_count_with_mapping(mol, options);
    const auto fp = result.Fingerprint();
    const auto mappings = result.Mapping();
    const auto bit_ids = mappings.BitIds(0);

    EXPECT_EQ(fp.NonzeroCount(), bit_ids.size());
    for (const auto bit_id : bit_ids) {
        const auto bit_id32 = static_cast<std::uint32_t>(bit_id);
        EXPECT_NE(std::find(fp.Indices().begin(), fp.Indices().end(), bit_id32),
                  fp.Indices().end());
        EXPECT_FALSE(mappings.EnvironmentsForBit(0, bit_id).empty());
    }
    EXPECT_FALSE(mappings.EnvironmentsForBit(0, 2245384272u).empty());
}

TEST(MorganTest, GeneratesCountSimulatedFingerprintWithBitMappings) {
    const auto mol = mol_from_smiles("CCC(CC)CO");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 64;
    options.count_simulation = true;
    options.count_bounds = {1u, 2u, 4u};

    const auto result = morgan_with_mapping(mol, options);
    const auto fp = result.Fingerprint();
    const auto mappings = result.Mapping();
    const auto expected_fp = morgan(mol, options);

    EXPECT_EQ(fp, expected_fp);
    EXPECT_EQ(fp.CountOnBits(), mappings.BitIds(0).size());

    const auto environments = mappings.EnvironmentsForBit(0, 33);
    ASSERT_EQ(environments.size(), 4u);
    EXPECT_EQ(environments[0].AtomId(), 2u);
    EXPECT_EQ(environments[0].Radius(), 0u);
    EXPECT_EQ(environments[1].AtomId(), 2u);
    EXPECT_EQ(environments[1].Radius(), 1u);
    EXPECT_EQ(environments[2].AtomId(), 6u);
    EXPECT_EQ(environments[2].Radius(), 1u);
    EXPECT_EQ(environments[3].AtomId(), 5u);
    EXPECT_EQ(environments[3].Radius(), 1u);
    EXPECT_EQ(mappings.EnvironmentsForBit(0, 34), environments);
    EXPECT_EQ(mappings.EnvironmentsForBit(0, 35), environments);
}

TEST(MorganTest, CountSimulationSetsThresholdBits) {
    const auto mol = mol_from_smiles("CC");
    MorganOptions options;
    options.radius = 0;
    options.num_bits = 16;
    options.count_simulation = true;
    options.count_bounds = {1u, 2u, 4u};

    const auto fp = morgan(mol, options);
    const auto bit_count = options.count_bounds.size();

    EXPECT_EQ(fp.CountOnBits(), 2u);

    std::vector<std::uint64_t> on_bits;
    for (std::uint64_t bit = 0; bit < fp.SizeBits(); ++bit) {
        if (fp.TestBit(bit)) {
            on_bits.push_back(bit);
        }
    }
    ASSERT_EQ(on_bits.size(), 2u);
    EXPECT_EQ(on_bits[0] % bit_count, 0u);
    EXPECT_EQ(on_bits[1], on_bits[0] + 1u);
    EXPECT_FALSE(fp.TestBit(on_bits[0] + 2u));
}

TEST(MorganTest, GeneratesCountFingerprintWithStrictMorganSpec) {
    const auto mol = mol_from_smiles("CCO");
    MorganOptions options;
    options.num_bits = 128;

    const auto fp = morgan_count(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 128u);
    EXPECT_EQ(spec.size_bits, 128u);
    EXPECT_EQ(spec.value_type, ValueType::COUNTED);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "Morgan");
    EXPECT_EQ(spec.source_version, "Morgan-2026.03.1");
    EXPECT_NE(spec.parameters.find("num_bits=128"), std::string::npos);
    EXPECT_GT(fp.NonzeroCount(), 0u);
    EXPECT_GE(fp.TotalCount(), fp.NonzeroCount());
}

TEST(MorganTest, GeneratesSparseCountFingerprintWithRawIdentifiers) {
    const auto mol = mol_from_smiles("CCO");
    MorganOptions options;
    options.num_bits = 128;

    const auto fp = morgan_sparse_count(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), std::numeric_limits<std::uint64_t>::max());
    EXPECT_EQ(spec.size_bits, std::numeric_limits<std::uint64_t>::max());
    EXPECT_EQ(spec.value_type, ValueType::COUNTED);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "Morgan");
    EXPECT_EQ(spec.source_version, "Morgan-2026.03.1");
    EXPECT_EQ(spec.parameters,
              "radius=2;use_chirality=false;use_features=false;use_bond_types=true;"
              "only_nonzero_invariants=false;include_ring_membership=true;"
              "include_redundant_environments=false;output=sparse_count");
    EXPECT_GT(fp.NonzeroCount(), 0u);
    EXPECT_GE(fp.TotalCount(), fp.NonzeroCount());
    EXPECT_GT(fp.Indices().back(), options.num_bits);
}

TEST(MorganTest, GeneratesSparseFingerprintWithRawIdentifiers) {
    const auto mol = mol_from_smiles("CCO");
    MorganOptions options;
    options.num_bits = 128;

    const auto fp = morgan_sparse(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), std::numeric_limits<std::uint64_t>::max());
    EXPECT_EQ(spec.size_bits, std::numeric_limits<std::uint64_t>::max());
    EXPECT_EQ(spec.value_type, ValueType::BINARY);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "Morgan");
    EXPECT_EQ(spec.source_version, "Morgan-2026.03.1");
    EXPECT_EQ(spec.parameters,
              "radius=2;use_chirality=false;use_features=false;use_bond_types=true;"
              "only_nonzero_invariants=false;include_ring_membership=true;"
              "include_redundant_environments=false;output=sparse_binary");
    EXPECT_GT(fp.CountOnBits(), 0u);
    EXPECT_GT(fp.Indices().back(), options.num_bits);
}

TEST(MorganTest, GeneratedDescriptorsCarryStrictMorganSpec) {
    const auto mol = mol_from_smiles("c1ccccc1");
    MorganOptions options;
    options.radius = 1;
    options.num_bits = 128;
    options.use_bond_types = false;
    options.only_nonzero_invariants = true;
    options.include_ring_membership = false;
    options.include_redundant_environments = true;

    const auto descriptors = descriptor::morgan(mol, options);
    const auto& schema = descriptors.Schema();
    const auto& definition = schema.Definition(schema.IndexOf("morgan"));

    EXPECT_EQ(definition.value_kind, descriptor::ValueKind::COUNTED_INTEGER_KEYS);
    EXPECT_EQ(definition.source_name, "vallis-chem");
    EXPECT_EQ(definition.source_type, "Morgan");
    EXPECT_EQ(definition.source_version, "Morgan-2026.03.1");
    EXPECT_EQ(definition.parameters,
              "radius=1;use_chirality=false;use_features=false;use_bond_types=false;"
              "only_nonzero_invariants=true;include_ring_membership=false;"
              "include_redundant_environments=true;output=descriptors");
}

TEST(MorganTest, GeneratedDescriptorsUseRawMorganIdsAndCounts) {
    const auto mol = mol_from_smiles("CCO");
    MorganOptions options;
    options.radius = 1;

    const auto descriptors = descriptor::morgan(mol, options);
    const auto& values = morgan_values(descriptors);

    EXPECT_EQ(total_count(values), 6u);
    EXPECT_EQ(values.keys, std::vector<std::int64_t>({864662311, 1535166686, 2245384272, 2246728737,
                                                      3542456614, 4018048386}));
    EXPECT_EQ(values.counts, std::vector<std::uint32_t>({1u, 1u, 1u, 1u, 1u, 1u}));
}

TEST(MorganTest, GeneratedDescriptorsUseCountedIntegerKeys) {
    const auto descriptors = descriptor::morgan(mol_from_smiles("CCO"));

    EXPECT_TRUE(descriptors.Schema().Contains("morgan"));
    const auto& value = descriptors.Value("morgan");
    EXPECT_EQ(value.Kind(), descriptor::ValueKind::COUNTED_INTEGER_KEYS);
    EXPECT_GT(value.CountedIntegerKeys().size(), 0u);
}

TEST(MorganTest, GeneratedDescriptorsCoverAromaticityValenceAndBranching) {
    struct Expectation {
        std::string smiles;
        std::vector<std::int64_t> keys;
        std::vector<std::uint32_t> counts;
    };

    const std::vector<Expectation> cases{
        {
            "CC(C)(C)Cl",
            {170894115, 1016841875, 1396662131, 2245277810, 2246728737, 3537123720},
            {1u, 1u, 1u, 1u, 3u, 3u},
        },
        {
            "c1ccccc1",
            {98513984, 3218693969},
            {6u, 6u},
        },
        {
            "c1ccncc1",
            {98513984, 2041434490, 3118255683, 3218693969, 3776905034},
            {3u, 1u, 1u, 5u, 2u},
        },
        {
            "CC=O",
            {446538036, 864942730, 1510337516, 2246703798, 2246728737, 3545353036},
            {1u, 1u, 1u, 1u, 1u, 1u},
        },
        {
            "C1CCCCC1",
            {2142032900, 2968968094},
            {6u, 6u},
        },
    };

    MorganOptions options;
    options.radius = 1;

    for (const auto& expected : cases) {
        SCOPED_TRACE(expected.smiles);
        const auto descriptors = descriptor::morgan(mol_from_smiles(expected.smiles), options);
        const auto& values = morgan_values(descriptors);
        EXPECT_EQ(total_count(values), 2u * mol_from_smiles(expected.smiles).NumAtoms());
        EXPECT_EQ(values.keys, expected.keys);
        EXPECT_EQ(values.counts, expected.counts);
    }
}

TEST(MorganTest, DescriptorGenerationRejectsCountSimulation) {
    const auto mol = mol_from_smiles("CCO");
    MorganOptions options;
    options.count_simulation = true;

    EXPECT_THROW(descriptor::morgan(mol, options), std::invalid_argument);
}

TEST(MorganTest, UseFeaturesDefaultsFalseAndRecordsInSpec) {
    const auto mol = mol_from_smiles("CCO");

    MorganOptions defaults;
    EXPECT_FALSE(defaults.use_features);

    MorganOptions features;
    features.use_features = true;
    features.num_bits = 128;
    const auto fp = morgan(mol, features);
    EXPECT_NE(fp.Spec().parameters.find("use_features=true"), std::string::npos);

    const auto ecfp = morgan(mol, MorganOptions{});
    EXPECT_NE(ecfp.Spec().parameters.find("use_features=false"), std::string::npos);
}

TEST(MorganTest, FeatureInvariantsSeedRawFeatureMaskAtRadiusZero) {
    // RDKit GetFeatureInvariants("CCN") -> [0, 0, 19]; at radius 0 the FCFP
    // sparse-count keys are exactly those raw masks (0 and 19). Bits:
    // Donor=1, Acceptor=2, Aromatic=4, Halogen=8, Basic=16, Acidic=32.
    const auto mol = mol_from_smiles("CCN");
    MorganOptions options;
    options.use_features = true;
    options.radius = 0;

    const auto fp = morgan_sparse_count(mol, options);
    std::vector<std::uint32_t> keys(fp.Indices().begin(), fp.Indices().end());
    std::sort(keys.begin(), keys.end());

    EXPECT_EQ(keys, std::vector<std::uint32_t>({0u, 19u}));
}

TEST(MorganTest, FeatureInvariantsDifferFromConnectivityInvariants) {
    const auto mol = mol_from_smiles("c1ccccc1O");
    MorganOptions ecfp;
    MorganOptions fcfp;
    fcfp.use_features = true;

    const auto ecfp_fp = morgan_sparse_count(mol, ecfp);
    const auto fcfp_fp = morgan_sparse_count(mol, fcfp);

    EXPECT_NE(std::vector<std::uint32_t>(ecfp_fp.Indices().begin(), ecfp_fp.Indices().end()),
              std::vector<std::uint32_t>(fcfp_fp.Indices().begin(), fcfp_fp.Indices().end()));
}

} // namespace vallis::chem::fingerprint::test
