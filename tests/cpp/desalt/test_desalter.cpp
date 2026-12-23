#include <gtest/gtest.h>

#include "vallis/chem/desalt.h"

#include <oechem.h>

#include <fstream>
#include <ios>
#include <string>
#include <utility>
#include <vector>

namespace vallis::chem::desalt::test {
namespace {

OEChem::OEGraphMol MolFromSmiles(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OESmilesToMol(mol, smiles));
    return mol;
}

std::string CanonicalSmiles(const OEChem::OEMolBase& mol) { return OEChem::OEMolToSmiles(mol); }

// A tiny inline salt file: halide + sodium, whole-fragment convention.
std::string WriteTempSaltFile(const std::string& body) {
    // Named after the test, because ctest runs tests as separate, possibly parallel processes.
    const std::string test = ::testing::UnitTest::GetInstance()->current_test_info()->name();
    const std::string path = ::testing::TempDir() + "/vallis_desalt_test_" + test + ".smarts";
    std::ofstream out(path);
    out << body;
    out.close();
    return path;
}

const char* kMiniSalts =
    "// mini salt set\n"
    "[F,Cl,Br,I]        Halides\n"
    "[Li,Na,K,Rb,Cs]    Alkali metals\n"
    "\n"
    "C(=O)O             Carboxylate counterion\n";

const char* kMiniSolvents =
    "// mini solvent set\n"
    "O                  Water\n";

Desalter MakeMiniDesalter() { return Desalter(load_salt_patterns(WriteTempSaltFile(kMiniSalts))); }

// A molecule titled "t" carrying a repeated SD tag and a repeated generic data tag.
OEChem::OEGraphMol MolWithData(const std::string& smiles) {
    OEChem::OEGraphMol mol = MolFromSmiles(smiles);
    mol.SetTitle("t");
    EXPECT_TRUE(OEChem::OEAddSDData(mol, "ID", "42"));
    EXPECT_TRUE(OEChem::OEAddSDData(mol, "ID", "43"));
    EXPECT_TRUE(mol.AddData<int>("multi", 1));
    EXPECT_TRUE(mol.AddData<int>("multi", 2));
    return mol;
}

using SDPairs = std::vector<std::pair<std::string, std::string>>;

SDPairs SDDataOf(const OEChem::OEMolBase& mol) {
    SDPairs pairs;
    for (OESystem::OEIter<OEChem::OESDDataPair> pair = OEChem::OEGetSDDataPairs(mol); pair;
         ++pair) {
        pairs.emplace_back(pair->GetTag(), pair->GetValue());
    }
    return pairs;
}

std::vector<int> MultiValuesOf(const OEChem::OEMolBase& mol) {
    std::vector<int> values;
    for (OESystem::OEIter<OESystem::OEBaseData> data = mol.GetDataIter(OESystem::OEGetTag("multi"));
         data; ++data) {
        values.push_back(static_cast<const OESystem::OEBaseDataT<int>&>(*data).GetData());
    }
    return values;
}

// A molecule with two conformers, the second active. The parent and both conformers carry their
// own title and values, and the "BOTH" and "multi" tags are present at every level.
OEChem::OEMol TwoConformerMol(const std::string& smiles) {
    OEChem::OEMol mol;
    EXPECT_TRUE(OEChem::OESmilesToMol(mol, smiles));
    OEChem::OEConfBase* first = mol.GetActive();
    OEChem::OEConfBase* second = mol.NewConf(first);
    EXPECT_TRUE(mol.SetActive(second));

    mol.SetTitle("parent");
    EXPECT_TRUE(OEChem::OEAddSDData(mol, "BOTH", "parent"));
    EXPECT_TRUE(OEChem::OEAddSDData(mol, "PARENT", "parent"));
    EXPECT_TRUE(mol.AddData<int>("multi", 1));

    first->SetTitle("inactive");
    EXPECT_TRUE(OEChem::OEAddSDData(*first, "BOTH", "inactive"));
    EXPECT_TRUE(OEChem::OEAddSDData(*first, "CONF", "inactive"));
    EXPECT_TRUE(first->AddData<int>("multi", 2));

    second->SetTitle("active");
    EXPECT_TRUE(OEChem::OEAddSDData(*second, "BOTH", "active"));
    EXPECT_TRUE(OEChem::OEAddSDData(*second, "CONF", "active"));
    EXPECT_TRUE(second->AddData<int>("multi", 3));
    return mol;
}

} // namespace

TEST(Desalter, LoadsPatternsIgnoringCommentsAndBlanks) {
    const auto patterns = load_salt_patterns(WriteTempSaltFile(kMiniSalts));
    EXPECT_EQ(patterns.size(), 3u);
}

TEST(Desalter, CapturesMultiWordNameAsLineRemainder) {
    const std::string path = WriteTempSaltFile("[Cr,Mn,Fe]   Common transition / post-tx metals\n");
    const auto patterns = load_salt_patterns(path);
    ASSERT_EQ(patterns.size(), 1u);
    EXPECT_EQ(patterns[0].name, "Common transition / post-tx metals");
}

TEST(Desalter, MalformedSmartsThrowsNamingFileAndLine) {
    const std::string path = WriteTempSaltFile("// comment\n[Cl        Halide\n");
    try {
        load_salt_patterns(path);
        FAIL() << "Expected InvalidPatternError to be thrown";
    } catch (const InvalidPatternError& exc) {
        const std::string message(exc.what());
        EXPECT_NE(message.find(":2:"), std::string::npos)
            << "Error message should contain line number ':2:' but got: " << message;
    }
}

TEST(Desalter, MissingFileThrows) {
    EXPECT_THROW(load_salt_patterns("/no/such/file.smarts"), PatternFileError);
}

TEST(Desalter, DirectoryAsPatternFileThrows) {
    const std::string path = ::testing::TempDir();
    try {
        load_salt_patterns(path);
        FAIL() << "Expected PatternFileError to be thrown";
    } catch (const PatternFileError& exc) {
        const std::string message(exc.what());
        EXPECT_NE(message.find(path), std::string::npos) << message;
        EXPECT_NE(message.find("is a directory"), std::string::npos) << message;
    }
}

TEST(Desalter, EmbeddedNulInPathThrows) {
    // The part before the NUL names a valid file, so a path cut there would load.
    const std::string path = WriteTempSaltFile(kMiniSalts) + '\0' + "-x";
    try {
        load_salt_patterns(path);
        FAIL() << "Expected PatternFileError to be thrown";
    } catch (const PatternFileError& exc) {
        // what() ends at the first NUL, so this also shows that the message leaves it out.
        const std::string message(exc.what());
        EXPECT_NE(message.find("embedded NUL"), std::string::npos) << message;
    }
}

TEST(Desalter, StripsWholeFragmentCounterion) {
    // Aspirin . HCl -> aspirin survives, Cl stripped as "Halides".
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O.Cl"));
    EXPECT_EQ(CanonicalSmiles(result.mol), CanonicalSmiles(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")));
    ASSERT_EQ(result.stripped_names.size(), 1u);
    EXPECT_EQ(result.stripped_names[0], "Halides");
}

TEST(Desalter, DoesNotStripCovalentHalogen) {
    // Linchpin safety test: a mono-fragment aryl chloride is untouched — the
    // [F,Cl,Br,I] pattern must NOT delete a covalently-bound Cl, because it is
    // not a whole component.
    const std::string input = "Clc1ccccc1C(=O)O";
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles(input));
    EXPECT_EQ(CanonicalSmiles(result.mol), CanonicalSmiles(MolFromSmiles(input)));
    EXPECT_TRUE(result.stripped_names.empty());
}

TEST(Desalter, ChargeAgnosticStripsSodiumCation) {
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles("CC(=O)[O-].[Na+]"));
    EXPECT_TRUE(result.mol.NumAtoms() == 0 ||
                CanonicalSmiles(result.mol).find("Na") == std::string::npos);
    EXPECT_FALSE(result.stripped_names.empty());
}

TEST(Desalter, StripsMultipleCounterions) {
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles("c1ccncc1C(=O)NC.Cl.[Na]"));
    EXPECT_EQ(result.stripped_names.size(), 2u);
    EXPECT_GT(result.mol.NumAtoms(), 0u);
}

TEST(Desalter, KeepsAllNonSaltFragments) {
    const std::string input = "c1ccccc1CCN.c1ccccc1CCO";
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles(input));
    EXPECT_NE(CanonicalSmiles(result.mol).find('.'), std::string::npos);
    EXPECT_TRUE(result.stripped_names.empty());
}

TEST(Desalter, AllSaltYieldsEmptyMolecule) {
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles("[Na].Cl"));
    EXPECT_EQ(result.mol.NumAtoms(), 0u);
    EXPECT_EQ(result.stripped_names.size(), 2u);
}

TEST(Desalter, SingleComponentSaltFormerSurvivesByDefault) {
    const std::string input = "OC=O"; // formic acid, single component
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles(input));
    EXPECT_EQ(CanonicalSmiles(result.mol), CanonicalSmiles(MolFromSmiles(input)));
    EXPECT_TRUE(result.stripped_names.empty());
}

TEST(Desalter, AggressiveStripsSingleComponentSaltFormer) {
    const auto desalter = Desalter(load_salt_patterns(WriteTempSaltFile(kMiniSalts)),
                                   /*aggressive=*/true);
    const auto result = desalter.Desalt(MolFromSmiles("OC=O"));
    EXPECT_EQ(result.mol.NumAtoms(), 0u);
    ASSERT_EQ(result.stripped_names.size(), 1u);
    EXPECT_EQ(result.stripped_names[0], "Carboxylate counterion");
}

TEST(Desalter, NonAggressiveStillDesaltsMultiComponentInputs) {
    const auto result = MakeMiniDesalter().Desalt(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O.Cl"));
    EXPECT_EQ(CanonicalSmiles(result.mol), CanonicalSmiles(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")));
    ASSERT_EQ(result.stripped_names.size(), 1u);
    EXPECT_EQ(result.stripped_names[0], "Halides");
}

TEST(Desalter, IsAggressiveReflectsConstruction) {
    EXPECT_FALSE(MakeMiniDesalter().IsAggressive());
    const auto aggressive = Desalter(load_salt_patterns(WriteTempSaltFile(kMiniSalts)),
                                     /*aggressive=*/true);
    EXPECT_TRUE(aggressive.IsAggressive());
}

TEST(Desalter, SolventsStrippedOnlyWhenSolventFileLoaded) {
    const std::string salt_path = WriteTempSaltFile(kMiniSalts);
    const std::string solvent_path =
        std::string(::testing::TempDir()) + "/vallis_desalt_test_solvents.smarts";
    {
        std::ofstream out(solvent_path);
        out << kMiniSolvents;
    }

    const std::string input = "c1ccncc1C(=O)NC.O"; // drug . water
    const auto salts_only = Desalter::FromFiles(salt_path).Desalt(MolFromSmiles(input));
    EXPECT_NE(CanonicalSmiles(salts_only.mol).find('.'), std::string::npos);
    const auto with_solvents =
        Desalter::FromFiles(salt_path, solvent_path).Desalt(MolFromSmiles(input));
    EXPECT_EQ(CanonicalSmiles(with_solvents.mol).find('.'), std::string::npos);
}

TEST(Desalter, PreservesTitleAcrossDesalting) {
    const auto desalter = MakeMiniDesalter();

    OEChem::OEGraphMol aspirin_hcl = MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O.Cl");
    aspirin_hcl.SetTitle("aspirin_hcl");
    const auto result1 = desalter.Desalt(aspirin_hcl);
    EXPECT_EQ(result1.mol.GetTitle(), std::string("aspirin_hcl"));

    OEChem::OEGraphMol cocrystal = MolFromSmiles("c1ccccc1CCN.c1ccccc1CCO");
    cocrystal.SetTitle("cocrystal");
    const auto result2 = desalter.Desalt(cocrystal);
    EXPECT_EQ(result2.mol.GetTitle(), std::string("cocrystal"));

    OEChem::OEGraphMol all_salt = MolFromSmiles("[Na].Cl");
    all_salt.SetTitle("salt_only");
    const auto result3 = desalter.Desalt(all_salt);
    EXPECT_EQ(result3.mol.GetTitle(), std::string("salt_only"));
}

TEST(BundledPatterns, LoadsNonEmptySaltSet) {
    const auto desalter = Desalter::WithBundledPatterns();
    EXPECT_GT(desalter.PatternCount(), 0u);
    EXPECT_FALSE(desalter.IsAggressive());
}

TEST(BundledPatterns, StripsKnownCounterionWithoutAnyFile) {
    // Bundled defaults must desalt aspirin . HCl to aspirin, with no file I/O.
    const auto desalter = Desalter::WithBundledPatterns();
    const auto result = desalter.Desalt(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O.Cl"));
    EXPECT_EQ(CanonicalSmiles(result.mol), CanonicalSmiles(MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")));
    ASSERT_EQ(result.stripped_names.size(), 1u);
    EXPECT_EQ(result.stripped_names[0], "Halides");
}

TEST(BundledPatterns, SolventsAddMorePatternsWhenEnabled) {
    const auto salts_only = Desalter::WithBundledPatterns(/*strip_solvents=*/false);
    const auto with_solvents = Desalter::WithBundledPatterns(/*strip_solvents=*/true);
    EXPECT_GT(with_solvents.PatternCount(), salts_only.PatternCount());
}

TEST(BundledPatterns, SolventsOffByDefaultKeepsWater) {
    // drug . water — bundled salts alone must leave the water component intact.
    const auto salts_only = Desalter::WithBundledPatterns(/*strip_solvents=*/false);
    const auto result = salts_only.Desalt(MolFromSmiles("c1ccncc1C(=O)NC.O"));
    EXPECT_NE(CanonicalSmiles(result.mol).find('.'), std::string::npos);
}

TEST(BundledPatterns, CountsMatchThePatternFiles) {
    EXPECT_EQ(bundled_salt_patterns().size(), 103U);
    EXPECT_EQ(bundled_solvent_patterns().size(), 45U);
    EXPECT_EQ(Desalter::WithBundledPatterns(true).PatternCount(), 148U);
}

TEST(BundledPatterns, CombineWithACustomSaltFile) {
    std::vector<SaltPattern> patterns = load_salt_patterns(WriteTempSaltFile("[Cl] Chloride\n"));
    for (SaltPattern& solvent : bundled_solvent_patterns()) {
        patterns.push_back(std::move(solvent));
    }
    const auto result = Desalter(std::move(patterns)).Desalt(MolFromSmiles("c1ccncc1C(=O)NC.O.Cl"));
    EXPECT_EQ(
        result.stripped_names,
        (std::vector<std::string>{"Water / hydroxide / oxide / ammonia (lone O,N)", "Chloride"}));
}

TEST(Desalter, EmptyMoleculeGivesAnEmptyResult) {
    for (const bool aggressive : {false, true}) {
        SCOPED_TRACE(aggressive);
        const auto desalter = Desalter::WithBundledPatterns(false, aggressive);
        const auto result = desalter.Desalt(OEChem::OEGraphMol());
        EXPECT_EQ(result.mol.NumAtoms(), 0U);
        EXPECT_TRUE(result.stripped_names.empty());
    }
}

TEST(Desalter, ExplicitHydrogensDoNotHideACounterion) {
    const auto desalter = Desalter::WithBundledPatterns();
    OEChem::OEGraphMol all_explicit = MolFromSmiles("c1ccncc1C(=O)NC.Cl");
    ASSERT_TRUE(OEChem::OEAddExplicitHydrogens(all_explicit));

    for (const auto& mol : {MolFromSmiles("c1ccncc1C(=O)NC.[H]Cl"), all_explicit}) {
        const auto result = desalter.Desalt(mol);
        EXPECT_EQ(result.stripped_names, std::vector<std::string>{"Halides"});
    }
}

TEST(Desalter, LoneProtonIsKept) {
    const auto result =
        Desalter::WithBundledPatterns().Desalt(MolFromSmiles("c1ccncc1C(=O)NC.[H+]"));
    EXPECT_TRUE(result.stripped_names.empty());
    EXPECT_EQ(result.mol.NumAtoms(), 11U);
}

TEST(Desalter, ReadsCrlfPatternFiles) {
    const std::string path = std::string(::testing::TempDir()) + "/vallis_desalt_test_crlf.smarts";
    {
        // Binary mode, so the bytes are the same on every platform.
        std::ofstream out(path, std::ios::binary);
        out << "// x\r\n[Cl]  Halide\r\n";
    }
    const auto patterns = load_salt_patterns(path);
    ASSERT_EQ(patterns.size(), 1U);
    EXPECT_EQ(patterns.at(0).name, "Halide");
}

TEST(Desalter, UnnamedPatternReportsAnEmptyName) {
    const auto desalter = Desalter(load_salt_patterns(WriteTempSaltFile("[Cl]\n")));
    const auto result = desalter.Desalt(MolFromSmiles("c1ccncc1C(=O)NC.Cl"));
    EXPECT_EQ(result.stripped_names, std::vector<std::string>{""});
}

TEST(Desalter, KeepsEachDataEntryOnce) {
    const auto result = MakeMiniDesalter().Desalt(MolWithData("c1ccccc1CCN.Cl.c1ccccc1CCO"));
    EXPECT_EQ(SDDataOf(result.mol), (SDPairs{{"ID", "42"}, {"ID", "43"}}));
    EXPECT_EQ(MultiValuesOf(result.mol), (std::vector<int>{1, 2}));
}

TEST(Desalter, DataFixKeepsAtomOrderAndTitle) {
    const auto result = MakeMiniDesalter().Desalt(MolWithData("c1ccccc1CCN.Cl.c1ccccc1CCO"));
    std::vector<unsigned int> atomic_numbers;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = result.mol.GetAtoms(); atom; ++atom) {
        atomic_numbers.push_back(atom->GetAtomicNum());
    }
    // Recorded from the output before the data fix, which must not reorder atoms.
    EXPECT_EQ(atomic_numbers,
              (std::vector<unsigned int>{6, 6, 6, 6, 6, 6, 6, 6, 7, 6, 6, 6, 6, 6, 6, 6, 6, 8}));
    EXPECT_EQ(result.mol.GetTitle(), std::string("t"));
    EXPECT_EQ(CanonicalSmiles(result.mol),
              CanonicalSmiles(MolFromSmiles("c1ccccc1CCN.c1ccccc1CCO")));
}

TEST(Desalter, SingleSurvivorKeepsItsData) {
    const auto result = MakeMiniDesalter().Desalt(MolWithData("c1ccccc1CCN.Cl"));
    EXPECT_EQ(SDDataOf(result.mol), (SDPairs{{"ID", "42"}, {"ID", "43"}}));
    EXPECT_EQ(MultiValuesOf(result.mol), (std::vector<int>{1, 2}));
}

TEST(Desalter, AllSaltResultHasOnlyTheTitle) {
    const auto result = MakeMiniDesalter().Desalt(MolWithData("[Na].Cl"));
    EXPECT_TRUE(SDDataOf(result.mol).empty());
    EXPECT_TRUE(MultiValuesOf(result.mol).empty());
    EXPECT_EQ(result.mol.GetTitle(), std::string("t"));
}

TEST(Desalter, ActiveConformerDataFollowsTheParentData) {
    // One survivor, two survivors, and a single component, which is copied without matching.
    const std::vector<std::string> inputs = {"c1ccccc1CCN.Cl", "c1ccccc1CCN.Cl.c1ccccc1CCO",
                                             "c1ccccc1CCN"};
    const SDPairs parent_then_active = {
        {"BOTH", "parent"}, {"PARENT", "parent"}, {"BOTH", "active"}, {"CONF", "active"}};
    for (const std::string& smiles : inputs) {
        SCOPED_TRACE(smiles);
        const auto result = MakeMiniDesalter().Desalt(TwoConformerMol(smiles));
        EXPECT_EQ(SDDataOf(result.mol), parent_then_active);
        EXPECT_EQ(MultiValuesOf(result.mol), (std::vector<int>{1, 3}));
        EXPECT_EQ(result.mol.GetTitle(), std::string("parent"));
    }
}

TEST(Desalter, AllSaltMultiConformerResultHasOnlyTheTitle) {
    const auto result = MakeMiniDesalter().Desalt(TwoConformerMol("[Na].Cl"));
    EXPECT_EQ(result.mol.NumAtoms(), 0U);
    EXPECT_TRUE(SDDataOf(result.mol).empty());
    EXPECT_TRUE(MultiValuesOf(result.mol).empty());
    EXPECT_EQ(result.mol.GetTitle(), std::string("parent"));
}

TEST(Desalter, MultiConformerInputIsNotModified) {
    const OEChem::OEMol mol = TwoConformerMol("c1ccccc1CCN.Cl");
    MakeMiniDesalter().Desalt(mol);
    EXPECT_EQ(SDDataOf(mol), (SDPairs{{"BOTH", "parent"}, {"PARENT", "parent"}}));
    EXPECT_EQ(MultiValuesOf(mol), std::vector<int>{1});
    EXPECT_EQ(SDDataOf(*mol.GetActive()), (SDPairs{{"BOTH", "active"}, {"CONF", "active"}}));
    EXPECT_EQ(MultiValuesOf(*mol.GetActive()), std::vector<int>{3});
}

TEST(Desalter, ConformerInputKeepsOnlyItsOwnData) {
    const OEChem::OEMol mol = TwoConformerMol("c1ccccc1CCN.Cl");
    const auto result = MakeMiniDesalter().Desalt(*mol.GetActive());
    EXPECT_EQ(SDDataOf(result.mol), (SDPairs{{"BOTH", "active"}, {"CONF", "active"}}));
    EXPECT_EQ(MultiValuesOf(result.mol), std::vector<int>{3});
    EXPECT_EQ(result.mol.GetTitle(), std::string("active"));
}

} // namespace vallis::chem::desalt::test
