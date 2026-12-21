#include <gtest/gtest.h>

#include "vallis/chem/descriptor/counted_keys.h"
#include "vallis/chem/fingerprint/topological_torsion.h"

#include <oechem.h>

#include <cstdint>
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

const descriptor::CountedStringKeys& torsion_values(const descriptor::Row& descriptors) {
    return descriptors.Value("topological_torsions").CountedStringKeys();
}

std::uint64_t total_count(const descriptor::CountedStringKeys& values) {
    return std::accumulate(values.counts.begin(), values.counts.end(), std::uint64_t{0});
}

} // namespace

TEST(TopologicalTorsionTest, DefaultOptionsMatchRdkitGeneratorDefaults) {
    const TopologicalTorsionOptions options;

    EXPECT_EQ(options.torsion_atom_count, 4u);
    EXPECT_EQ(options.num_bits, 2048u);
    EXPECT_FALSE(options.use_chirality);
    EXPECT_TRUE(options.count_simulation);
    EXPECT_EQ(options.count_bounds, std::vector<std::uint32_t>({1u, 2u, 4u, 8u}));
}

TEST(TopologicalTorsionTest, RejectsInvalidOptions) {
    const auto mol = mol_from_smiles("CCCC");

    TopologicalTorsionOptions zero_bits;
    zero_bits.num_bits = 0;
    EXPECT_THROW(topological_torsion(mol, zero_bits), std::invalid_argument);

    TopologicalTorsionOptions zero_atoms;
    zero_atoms.torsion_atom_count = 0;
    EXPECT_THROW(topological_torsion(mol, zero_atoms), std::invalid_argument);

    TopologicalTorsionOptions too_many_atoms;
    too_many_atoms.torsion_atom_count = 8;
    EXPECT_THROW(topological_torsion(mol, too_many_atoms), std::invalid_argument);

    // Chirality widens each atom code by two bits, so it can only be combined
    // with torsion lengths whose total raw code stays within 64 bits.
    TopologicalTorsionOptions chiral_overflow;
    chiral_overflow.use_chirality = true;
    chiral_overflow.torsion_atom_count = 6;
    EXPECT_THROW(topological_torsion_sparse_count(mol, chiral_overflow), std::invalid_argument);

    TopologicalTorsionOptions empty_count_bounds;
    empty_count_bounds.count_bounds.clear();
    EXPECT_THROW(topological_torsion(mol, empty_count_bounds), std::invalid_argument);
}

TEST(TopologicalTorsionTest, GeneratedFingerprintCarriesStrictSpec) {
    const auto mol = mol_from_smiles("CCCC");
    TopologicalTorsionOptions options;
    options.torsion_atom_count = 4;
    options.num_bits = 128;
    options.count_simulation = false;

    const auto fp = topological_torsion(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 128u);
    EXPECT_EQ(spec.size_bits, 128u);
    EXPECT_EQ(spec.value_type, ValueType::BINARY);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "TopologicalTorsions");
    EXPECT_EQ(spec.source_version, "TopologicalTorsions-1.0.0");
    EXPECT_EQ(spec.parameters,
              "torsion_atom_count=4;num_bits=128;use_chirality=false;"
              "count_simulation=false;count_bounds=1,2,4,8");
}

TEST(TopologicalTorsionGeneratorTest, FingerprintMatchesFunctionalApi) {
    const auto mol = mol_from_smiles("CC(C)CCO");
    TopologicalTorsionOptions options;
    options.num_bits = 512;

    const TopologicalTorsionGenerator generator(options);

    const auto generated = generator.Fingerprint(mol);
    const auto functional = topological_torsion(mol, options);

    EXPECT_EQ(generated.Spec(), functional.Spec());
    EXPECT_EQ(generated.Words(), functional.Words());
}

TEST(TopologicalTorsionTest, GeneratedCountFingerprintCarriesStrictSpec) {
    const auto mol = mol_from_smiles("CCCC");
    TopologicalTorsionOptions options;
    options.num_bits = 128;

    const auto fp = topological_torsion_count(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 128u);
    EXPECT_EQ(spec.value_type, ValueType::COUNTED);
    EXPECT_EQ(spec.source_type, "TopologicalTorsions");
    EXPECT_EQ(spec.parameters,
              "torsion_atom_count=4;num_bits=128;use_chirality=false;"
              "count_simulation=false;count_bounds=1,2,4,8");
}

TEST(TopologicalTorsionTest, GeneratedSparseFingerprintCarriesStrictSpec) {
    const auto mol = mol_from_smiles("CCCC");
    TopologicalTorsionOptions options;
    options.count_simulation = false;

    const auto fp = topological_torsion_sparse(mol, options);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 4294967295u);
    EXPECT_EQ(spec.value_type, ValueType::BINARY);
    EXPECT_EQ(spec.source_type, "TopologicalTorsions");
    EXPECT_EQ(spec.parameters,
              "torsion_atom_count=4;use_chirality=false;"
              "count_simulation=false;count_bounds=1,2,4,8;output=sparse_binary");
}

TEST(TopologicalTorsionTest, GeneratedSparseCountFingerprintCarriesStrictSpec) {
    const auto mol = mol_from_smiles("CCCC");

    const auto fp = topological_torsion_sparse_count(mol);
    const auto& spec = fp.Spec();

    EXPECT_EQ(fp.SizeBits(), 1ULL << 36u);
    EXPECT_EQ(spec.value_type, ValueType::COUNTED);
    EXPECT_EQ(spec.source_name, "RDKit-compatible");
    EXPECT_EQ(spec.source_type, "TopologicalTorsions");
    EXPECT_EQ(spec.source_version, "TopologicalTorsions-1.0.0");
    EXPECT_EQ(spec.parameters, "torsion_atom_count=4;use_chirality=false;output=sparse_count");
}

TEST(TopologicalTorsionTest, GeneratedSparseCountFingerprintUsesRawRdkitIds) {
    const auto butane = topological_torsion_sparse_count(mol_from_smiles("CCCC"));

    EXPECT_EQ(butane.TotalCount(), 1u);
    EXPECT_EQ(butane.Indices(), std::vector<std::uint64_t>({4303372320ULL}));
    EXPECT_EQ(butane.Counts(), std::vector<std::uint32_t>({1u}));

    const auto pentane = topological_torsion_sparse_count(mol_from_smiles("CCCCC"));

    EXPECT_EQ(pentane.TotalCount(), 2u);
    EXPECT_EQ(pentane.Indices(), std::vector<std::uint64_t>({4437590048ULL}));
    EXPECT_EQ(pentane.Counts(), std::vector<std::uint32_t>({2u}));
}

TEST(TopologicalTorsionTest, GeneratedDescriptorsCarryStrictSpec) {
    const auto mol = mol_from_smiles("CCCC");
    TopologicalTorsionOptions options;
    options.torsion_atom_count = 4;

    const auto descriptors = descriptor::topological_torsion(mol, options);
    const auto& schema = descriptors.Schema();
    const auto& definition = schema.Definition(schema.IndexOf("topological_torsions"));

    EXPECT_EQ(definition.value_kind, descriptor::ValueKind::COUNTED_STRING_KEYS);
    EXPECT_EQ(definition.source_name, "vallis-chem");
    EXPECT_EQ(definition.source_type, "TopologicalTorsions");
    EXPECT_EQ(definition.source_version, "TopologicalTorsions-1.0.0");
    EXPECT_EQ(definition.parameters, "torsion_atom_count=4;use_chirality=false;output=descriptors");
    EXPECT_EQ(definition.prerequisites, descriptor::PREREQUISITE_GRAPH);
    EXPECT_EQ(definition.prerequisites & descriptor::PREREQUISITE_COORDINATES_2D, 0u);
    EXPECT_EQ(definition.prerequisites & descriptor::PREREQUISITE_COORDINATES_3D, 0u);
}

TEST(TopologicalTorsionTest, GeneratedDescriptorsUseCanonicalPathCodeKeys) {
    const auto butane = descriptor::topological_torsion(mol_from_smiles("CCCC"));
    const auto& butane_values = torsion_values(butane);

    EXPECT_EQ(total_count(butane_values), 1u);
    EXPECT_EQ(butane_values.keys, std::vector<std::string>({"32_32_32_32"}));
    EXPECT_EQ(butane_values.counts, std::vector<std::uint32_t>({1u}));

    const auto pentane = descriptor::topological_torsion(mol_from_smiles("CCCCC"));
    const auto& pentane_values = torsion_values(pentane);

    EXPECT_EQ(total_count(pentane_values), 2u);
    EXPECT_EQ(pentane_values.keys, std::vector<std::string>({"32_32_32_33"}));
    EXPECT_EQ(pentane_values.counts, std::vector<std::uint32_t>({2u}));

    const auto cyclopropane = descriptor::topological_torsion(mol_from_smiles("C1CC1"));
    const auto& cyclopropane_values = torsion_values(cyclopropane);

    EXPECT_EQ(total_count(cyclopropane_values), 1u);
    EXPECT_EQ(cyclopropane_values.keys, std::vector<std::string>({"33_32_32_33"}));
    EXPECT_EQ(cyclopropane_values.counts, std::vector<std::uint32_t>({1u}));
}

TEST(TopologicalTorsionTest, ChiralSparseCountMatchesRdkitRawIds) {
    TopologicalTorsionOptions options;
    options.use_chirality = true;

    const auto r_form =
        topological_torsion_sparse_count(mol_from_smiles("C[C@](F)(Cl)CC"), options);

    EXPECT_EQ(r_form.Indices(),
              std::vector<std::uint64_t>({279315546144ULL, 1103949266976ULL, 2203460894752ULL}));
    EXPECT_EQ(r_form.Counts(), std::vector<std::uint32_t>({1u, 1u, 1u}));
}

TEST(TopologicalTorsionTest, ChiralEncodingDistinguishesEnantiomers) {
    TopologicalTorsionOptions options;
    options.use_chirality = true;

    const auto r_form =
        topological_torsion_sparse_count(mol_from_smiles("C[C@](F)(Cl)CC"), options);
    const auto s_form =
        topological_torsion_sparse_count(mol_from_smiles("C[C@@](F)(Cl)CC"), options);

    EXPECT_NE(r_form.Indices(), s_form.Indices());
}

TEST(TopologicalTorsionTest, ChiralityLeavesFoldedAchiralOutputUnchanged) {
    const auto mol = mol_from_smiles("CCCC");

    TopologicalTorsionOptions with_chirality;
    with_chirality.use_chirality = true;
    with_chirality.num_bits = 128;

    TopologicalTorsionOptions without_chirality;
    without_chirality.num_bits = 128;

    const auto chiral_fp = topological_torsion_count(mol, with_chirality);
    const auto achiral_fp = topological_torsion_count(mol, without_chirality);

    EXPECT_EQ(chiral_fp.Indices(), achiral_fp.Indices());
    EXPECT_EQ(chiral_fp.Counts(), achiral_fp.Counts());
}

} // namespace vallis::chem::fingerprint::test
