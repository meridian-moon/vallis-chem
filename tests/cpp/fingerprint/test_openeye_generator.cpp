#include <gtest/gtest.h>

#include "vallis/chem/build.h"
#include "vallis/chem/detail/record_producer.h"
#include "vallis/chem/fingerprint/batch.h"
#include "vallis/chem/fingerprint/count_batch.h"
#include "vallis/chem/fingerprint/detail/build.h"
#include "vallis/chem/fingerprint/openeye.h"
#include "vallis/chem/fingerprint/openeye_generator.h"
#include "vallis/chem/fingerprint/sparse_batch.h"

#include <oechem.h>
#include <oegraphsim.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::fingerprint::test {
namespace {

/// One OpenEye type, its OEGraphSim number and the name the messages use.
struct TypeCase {
    OpenEyeType type;
    unsigned int code;
    const char* name;
};

constexpr std::array<TypeCase, 3> PARAMETERIZED_TYPES{{
    {OpenEyeType::CIRCULAR, OEGraphSim::OEFPType::Circular, "circular"},
    {OpenEyeType::TREE, OEGraphSim::OEFPType::Tree, "tree"},
    {OpenEyeType::PATH, OEGraphSim::OEFPType::Path, "path"},
}};

constexpr std::array<TypeCase, 4> ALL_TYPES{{
    PARAMETERIZED_TYPES[0],
    PARAMETERIZED_TYPES[1],
    PARAMETERIZED_TYPES[2],
    {OpenEyeType::MACCS, OEGraphSim::OEFPType::MACCS166, "maccs"},
}};

constexpr std::array<const char*, 5> SMILES{"CC(=O)Oc1ccccc1C(=O)O", "CCO", "c1ccccc1",
                                            "c1ccc(O)cc1", "CCCCCCCC"};

OEChem::OEGraphMol mol_from_smiles(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    return mol;
}

OpenEyeOptions options_of(OpenEyeType type) {
    OpenEyeOptions options;
    options.type = type;
    return options;
}

/// Make a fingerprint with the function the type is named after and its own defaults.
bool make_default_fingerprint(OEGraphSim::OEFingerPrint& fp, const OEChem::OEMolBase& mol,
                              OpenEyeType type) {
    switch (type) {
        case OpenEyeType::CIRCULAR:
            return OEGraphSim::OEMakeCircularFP(fp, mol);
        case OpenEyeType::TREE:
            return OEGraphSim::OEMakeTreeFP(fp, mol);
        case OpenEyeType::PATH:
            return OEGraphSim::OEMakePathFP(fp, mol);
        case OpenEyeType::MACCS:
            return OEGraphSim::OEMakeMACCS166FP(fp, mol);
    }
    return false;
}

std::vector<std::uint32_t> on_bits(const OEGraphSim::OEFingerPrint& fp) {
    std::vector<std::uint32_t> bits;
    for (unsigned int bit = 0; bit < fp.GetSize(); ++bit) {
        if (fp.IsBitOn(bit)) {
            bits.push_back(bit);
        }
    }
    return bits;
}

/// Run \p action and return the message of the \p Error it throws.
template <typename Error, typename Action>
std::string error_message(Action&& action) {
    try {
        action();
    } catch (const Error& error) {
        return error.what();
    }
    ADD_FAILURE() << "expected an exception";
    return {};
}

void expect_contains(const std::string& message, const std::string& text) {
    EXPECT_NE(message.find(text), std::string::npos) << message;
}

/// Counts how often a build asks for a record; it has none to give.
class CountingProducer final : public chem::detail::RecordProducer {
public:
    bool Next(chem::detail::ProducedRecord& /*out*/) override {
        ++calls_;
        return false;
    }

    int Calls() const { return calls_; }

private:
    int calls_ = 0;
};

/// Gives the molecules of SMILES over and over, titled with their record index.
class RepeatingProducer final : public chem::detail::RecordProducer {
public:
    explicit RepeatingProducer(std::uint64_t count) : count_(count) {}

    bool Next(chem::detail::ProducedRecord& out) override {
        if (next_ == count_) {
            return false;
        }
        std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMolBase());
        OEChem::OESmilesToMol(*mol, SMILES.at(next_ % SMILES.size()));
        out.title = std::to_string(next_);
        out.record_index = next_++;
        out.mol = std::move(mol);
        out.error.clear();
        out.ends_input = false;
        return true;
    }

private:
    std::uint64_t count_;
    std::uint64_t next_ = 0;
};

} // namespace

TEST(OpenEyeGeneratorTest, MatchesOEGraphSimForEveryType) {
    for (const TypeCase& type : ALL_TYPES) {
        const OpenEyeGenerator generator(options_of(type.type));
        for (const char* smiles : SMILES) {
            const auto mol = mol_from_smiles(smiles);
            OEGraphSim::OEFingerPrint made;
            ASSERT_TRUE(make_default_fingerprint(made, mol, type.type));
            OEGraphSim::OEFingerPrint by_code;
            ASSERT_TRUE(OEGraphSim::OEMakeFP(by_code, mol, type.code));

            const auto fp = generator.Fingerprint(mol);
            EXPECT_EQ(fp, from_openeye(made)) << type.name << ' ' << smiles;
            EXPECT_EQ(fp, from_openeye(by_code)) << type.name << ' ' << smiles;
            EXPECT_EQ(fp.Spec(), generator.BinarySpec()) << type.name << ' ' << smiles;

            const auto sparse = generator.Sparse(mol);
            EXPECT_EQ(sparse.Indices(), on_bits(made)) << type.name << ' ' << smiles;
            EXPECT_EQ(sparse.Spec(), generator.SparseSpec()) << type.name << ' ' << smiles;
            EXPECT_EQ(sparse.SizeBits(), made.GetSize()) << type.name << ' ' << smiles;
        }
    }
}

// OEGraphSim makes no fingerprint of an empty molecule, so there are no bits to match.
TEST(OpenEyeGeneratorTest, RefusesAnEmptyMolecule) {
    const OEChem::OEGraphMol empty;
    for (const TypeCase& type : ALL_TYPES) {
        OEGraphSim::OEFingerPrint made;
        ASSERT_FALSE(make_default_fingerprint(made, empty, type.type)) << type.name;

        const OpenEyeGenerator generator(options_of(type.type));
        const std::string expected = "OEGraphSim returned no '" + std::string(type.name) +
                                     "' fingerprint, which it does for an empty molecule";
        EXPECT_EQ(error_message<std::invalid_argument>([&] { generator.Fingerprint(empty); }),
                  expected);
        EXPECT_EQ(error_message<std::invalid_argument>([&] { generator.Sparse(empty); }), expected);
    }
}

TEST(OpenEyeGeneratorTest, ExplicitParametersMatchOEGraphSim) {
    const unsigned int atom_mask = OEGraphSim::OEGetFPAtomType("AtmNum|Arom");
    const unsigned int bond_mask = OEGraphSim::OEGetFPBondType("Order");
    for (const TypeCase& type : PARAMETERIZED_TYPES) {
        OpenEyeOptions options = options_of(type.type);
        options.num_bits = 1000;
        options.min_distance = 1;
        options.max_distance = 3;
        options.atom_type = "AtmNum|Arom";
        options.bond_type = "Order";
        const OpenEyeGenerator generator(options);

        for (const char* smiles : SMILES) {
            const auto mol = mol_from_smiles(smiles);
            OEGraphSim::OEFingerPrint made;
            bool ok = false;
            if (type.type == OpenEyeType::CIRCULAR) {
                ok = OEGraphSim::OEMakeCircularFP(made, mol, 1000, 1, 3, atom_mask, bond_mask);
            } else if (type.type == OpenEyeType::TREE) {
                ok = OEGraphSim::OEMakeTreeFP(made, mol, 1000, 1, 3, atom_mask, bond_mask);
            } else {
                ok = OEGraphSim::OEMakePathFP(made, mol, 1000, 1, 3, atom_mask, bond_mask);
            }
            ASSERT_TRUE(ok) << type.name;

            const auto fp = generator.Fingerprint(mol);
            EXPECT_EQ(fp.SizeBits(), 1000u) << type.name;
            EXPECT_EQ(fp, from_openeye(made)) << type.name << ' ' << smiles;
            EXPECT_EQ(fp.Spec(), generator.BinarySpec()) << type.name;
        }
    }
}

TEST(OpenEyeGeneratorTest, FillsTheToolkitDefaults) {
    for (const TypeCase& type : PARAMETERIZED_TYPES) {
        const OpenEyeGenerator generator(options_of(type.type));
        const OpenEyeOptions& options = generator.Options();
        const OEGraphSim::OEFPTypeParams defaults(OEGraphSim::OEGetFPType(type.code));
        EXPECT_EQ(options.type, type.type);
        EXPECT_EQ(options.num_bits, static_cast<int>(defaults.GetNumBits())) << type.name;
        EXPECT_EQ(options.min_distance, static_cast<int>(defaults.GetMinDistance())) << type.name;
        EXPECT_EQ(options.max_distance, static_cast<int>(defaults.GetMaxDistance())) << type.name;
        EXPECT_EQ(options.atom_type, OEGraphSim::OEGetFPAtomType(defaults.GetAtomTypes()))
            << type.name;
        EXPECT_EQ(options.bond_type, OEGraphSim::OEGetFPBondType(defaults.GetBondTypes()))
            << type.name;
        // The resolved options make the same generator again.
        EXPECT_EQ(OpenEyeGenerator(options).BinarySpec(), generator.BinarySpec()) << type.name;
    }
}

TEST(OpenEyeGeneratorTest, KeepsExplicitValuesAndCanonicalisesMasks) {
    OpenEyeOptions options;
    options.num_bits = 1024;
    options.min_distance = 1;
    options.max_distance = 3;
    options.atom_type = "DefaultTreeAtom";
    options.bond_type = "Order|Chiral";

    const OpenEyeGenerator generator(options);
    const OpenEyeOptions& resolved = generator.Options();
    EXPECT_EQ(resolved.type, OpenEyeType::CIRCULAR);
    EXPECT_EQ(resolved.num_bits, 1024);
    EXPECT_EQ(resolved.min_distance, 1);
    EXPECT_EQ(resolved.max_distance, 3);
    EXPECT_EQ(resolved.atom_type, "AtmNum|Arom|Chiral|FCharge|HvyDeg|Hyb");
    EXPECT_EQ(resolved.bond_type, "Order|Chiral");
}

TEST(OpenEyeGeneratorTest, RefusesInvalidValues) {
    struct Case {
        const char* label;
        OpenEyeOptions options;
        std::string message;
    };
    const auto circular_with = [](auto edit) {
        OpenEyeOptions options;
        edit(options);
        return options;
    };
    const std::vector<Case> cases{
        {"zero num_bits", circular_with([](OpenEyeOptions& o) { o.num_bits = 0; }),
         "OpenEye 'circular' fingerprint num_bits must be positive, or -1 for OpenEye's default; "
         "got 0"},
        {"negative num_bits", circular_with([](OpenEyeOptions& o) { o.num_bits = -3; }),
         "OpenEye 'circular' fingerprint num_bits must be positive, or -1 for OpenEye's default; "
         "got -3"},
        {"negative min", circular_with([](OpenEyeOptions& o) { o.min_distance = -2; }),
         "OpenEye 'circular' fingerprint min_distance must be non-negative, or -1 for OpenEye's "
         "default; got -2"},
        {"negative max", circular_with([](OpenEyeOptions& o) { o.max_distance = -5; }),
         "OpenEye 'circular' fingerprint max_distance must be non-negative, or -1 for OpenEye's "
         "default; got -5"},
        {"min above max", circular_with([](OpenEyeOptions& o) {
             o.min_distance = 4;
             o.max_distance = 2;
         }),
         "OpenEye 'circular' fingerprint min_distance (4) is greater than max_distance (2)"},
        {"min above the default max", circular_with([](OpenEyeOptions& o) { o.min_distance = 6; }),
         "OpenEye 'circular' fingerprint min_distance (6) is greater than max_distance (5)"},
        {"unparseable atom type",
         circular_with([](OpenEyeOptions& o) { o.atom_type = "AtomicNumber"; }),
         "atom_type 'AtomicNumber' is not an OpenEye atom type expression. Join OpenEye's atom "
         "type names with '|', for example 'AtmNum|Arom|Chiral', or use a preset such as "
         "'DefaultCircularAtom'"},
        {"unparseable bond type", circular_with([](OpenEyeOptions& o) { o.bond_type = "Bogus"; }),
         "bond_type 'Bogus' is not an OpenEye bond type expression. Join OpenEye's bond type "
         "names with '|', for example 'Order|Chiral', or use a preset such as 'DefaultPathBond'"},
    };

    for (const Case& c : cases) {
        EXPECT_EQ(
            error_message<std::invalid_argument>([&] { OpenEyeGenerator generator(c.options); }),
            c.message)
            << c.label;
    }
}

TEST(OpenEyeGeneratorTest, MaccsRefusesEveryOptionButTheType) {
    const auto maccs_with = [](auto edit) {
        OpenEyeOptions options;
        options.type = OpenEyeType::MACCS;
        edit(options);
        return options;
    };
    const std::vector<std::pair<std::string, OpenEyeOptions>> cases{
        {"num_bits", maccs_with([](OpenEyeOptions& o) { o.num_bits = 166; })},
        {"min_distance", maccs_with([](OpenEyeOptions& o) { o.min_distance = 0; })},
        {"max_distance", maccs_with([](OpenEyeOptions& o) { o.max_distance = 5; })},
        {"atom_type", maccs_with([](OpenEyeOptions& o) { o.atom_type = "AtmNum"; })},
        {"bond_type", maccs_with([](OpenEyeOptions& o) { o.bond_type = "Order"; })},
    };
    for (const auto& [name, options] : cases) {
        std::string expected = name;
        expected +=
            " does not apply to type='maccs': maccs is a fixed 166-key fingerprint and "
            "takes no parameters. Drop ";
        expected += name;
        expected += ", or select another type.";
        EXPECT_EQ(error_message<std::invalid_argument>(
                      [&options = options] { OpenEyeGenerator generator(options); }),
                  expected);
    }

    // The type has no options to resolve, so the fields stay as they were given.
    const OpenEyeGenerator generator(maccs_with([](OpenEyeOptions&) {}));
    EXPECT_EQ(generator.Options().type, OpenEyeType::MACCS);
    EXPECT_EQ(generator.Options().num_bits, -1);
    EXPECT_TRUE(generator.Options().atom_type.empty());
    EXPECT_EQ(generator.BinarySpec().size_bits, 166u);
}

TEST(OpenEyeGeneratorTest, RefusesABitCountOEGraphSimWouldReplace) {
    for (const TypeCase& type : PARAMETERIZED_TYPES) {
        for (const int num_bits : {8, 1 << 20}) {
            OpenEyeOptions options = options_of(type.type);
            options.num_bits = num_bits;
            EXPECT_EQ(
                error_message<std::invalid_argument>([&] { OpenEyeGenerator generator(options); }),
                "OEGraphSim built the '" + std::string(type.name) +
                    "' fingerprint with num_bits=4096 instead of the requested " +
                    std::to_string(num_bits) +
                    ". OEGraphSim replaces a value outside the range it supports for this type; "
                    "choose one it accepts");
        }
    }
}

TEST(OpenEyeGeneratorTest, RefusesValuesOEGraphSimWouldReplace) {
    OpenEyeOptions narrow = options_of(OpenEyeType::PATH);
    narrow.num_bits = 8;
    const std::string narrow_message =
        error_message<std::invalid_argument>([&] { OpenEyeGenerator generator(narrow); });
    expect_contains(narrow_message, "num_bits=4096");
    expect_contains(narrow_message, "requested 8");

    OpenEyeOptions deep = options_of(OpenEyeType::CIRCULAR);
    deep.max_distance = 11;
    const std::string deep_message =
        error_message<std::invalid_argument>([&] { OpenEyeGenerator generator(deep); });
    expect_contains(deep_message, "max_distance=5");
    expect_contains(deep_message, "requested 11");
}

TEST(OpenEyeGeneratorTest, CountThrowsLogicError) {
    const auto mol = mol_from_smiles("CCO");
    for (const TypeCase& type : ALL_TYPES) {
        const OpenEyeGenerator generator(options_of(type.type));
        const std::string source_type = generator.BinarySpec().source_type;
        EXPECT_FALSE(source_type.empty());
        const std::string expected = source_type + " has no count form";
        EXPECT_EQ(error_message<std::logic_error>([&] { generator.Count(mol); }), expected);
        EXPECT_EQ(error_message<std::logic_error>([&] { generator.CountSpec(); }), expected);
    }
}

TEST(OpenEyeGeneratorTest, CountBatchFailsBeforeReadingARecord) {
    const OpenEyeGenerator generator;
    CountingProducer producer;
    EXPECT_THROW(detail::count_batch_from_producer(producer, generator, {}, {}), std::logic_error);
    EXPECT_THROW(
        detail::count_batch_from_producer(producer, generator, {}, {}, CountForm::UNFOLDED),
        std::logic_error);
    EXPECT_EQ(producer.Calls(), 0);
}

TEST(OpenEyeGeneratorTest, BatchesAreTheSameWithOneThreadAndWithMany) {
    constexpr std::uint64_t ROWS = 400;
    BuildOptions one;
    one.threads = 1;
    BuildOptions many;
    many.threads = 8;
    many.chunk_size = 3;
    for (const TypeCase& type : ALL_TYPES) {
        const OpenEyeGenerator generator(options_of(type.type));
        RepeatingProducer serial(ROWS);
        RepeatingProducer parallel(ROWS);
        const Batch batch = detail::dense_batch_from_producer(serial, generator, one, {});
        EXPECT_EQ(batch.Size(), ROWS) << type.name;
        EXPECT_EQ(batch, detail::dense_batch_from_producer(parallel, generator, many, {}))
            << type.name;

        RepeatingProducer sparse_serial(ROWS);
        RepeatingProducer sparse_parallel(ROWS);
        EXPECT_EQ(detail::sparse_batch_from_producer(sparse_serial, generator, one, {}),
                  detail::sparse_batch_from_producer(sparse_parallel, generator, many, {}))
            << type.name;
    }
}

TEST(OpenEyeGeneratorTest, RunsOnTheCallingThreadUnderAnUnsafePool) {
    const OpenEyeGenerator generator;
    EXPECT_TRUE(generator.RunsOpenEyeCode());
    EXPECT_TRUE(
        detail::build_stays_on_calling_thread(generator, OESystem::OEMemPoolMode::UnboundedCache));
    // The tests of parallel builds above are parallel only when this holds.
    EXPECT_FALSE(detail::build_stays_on_calling_thread(generator));
}

} // namespace vallis::chem::fingerprint::test
