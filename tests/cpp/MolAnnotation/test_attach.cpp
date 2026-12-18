#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>

#include <oebio.h>
#include <oechem.h>

#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace Vallis::MolAnnotation {

using test::atom;
using test::make_rich_set;
using test::read_test_molecule;
using test::residue;

namespace {

/// A scratch directory named after the running test and removed on destruction.
struct ScratchDir {
    std::filesystem::path path;
    ScratchDir() {
        const ::testing::TestInfo* info = ::testing::UnitTest::GetInstance()->current_test_info();
        path = std::filesystem::temp_directory_path() /
               (std::string("vallis_attach_") + info->test_suite_name() + "_" + info->name());
        std::filesystem::remove_all(path);
        std::filesystem::create_directories(path);
    }
    ScratchDir(const ScratchDir&) = delete;
    ScratchDir& operator=(const ScratchDir&) = delete;
    ~ScratchDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

/// A template, so a multi-conformer molecule reaches the OEMCMolBase overloads and keeps its
/// conformers.
template <typename Mol>
void write_oeb(const std::string& path, Mol& mol) {
    OEChem::oemolostream out;
    ASSERT_TRUE(out.open(path));
    ASSERT_EQ(OEChem::OEWriteMolecule(out, mol), OEChem::OEWriteMolReturnCode::Success);
}

template <typename Mol>
void read_oeb(const std::string& path, Mol& mol) {
    OEChem::oemolistream in;
    ASSERT_TRUE(in.open(path));
    ASSERT_TRUE(OEChem::OEReadMolecule(in, mol));
}

/// The protein atoms of a structure, or its HETATM atoms other than waters.
class HetAtoms : public OESystem::OEUnaryPredicate<OEChem::OEAtomBase> {
public:
    explicit HetAtoms(bool het) : het_(het) {}
    bool operator()(const OEChem::OEAtomBase& a) const override {
        const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(&a);
        if (!het_) {
            return !residue.IsHetAtom();
        }
        return residue.IsHetAtom() && std::string(residue.GetName()) != "HOH";
    }
    OESystem::OEUnaryFunction<OEChem::OEAtomBase, bool>* CreateCopy() const override {
        return new HetAtoms(*this);
    }

private:
    bool het_;
};

/// A 6LU7 design unit: the protein, and the HETATM residues other than HOH as the ligand.
void make_6lu7_design_unit(OEBio::OEDesignUnit& du) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    OEChem::OEGraphMol protein;
    OEChem::OEGraphMol ligand;
    ASSERT_TRUE(OEChem::OESubsetMol(protein, mol, HetAtoms(false)));
    ASSERT_TRUE(OEChem::OESubsetMol(ligand, mol, HetAtoms(true)));
    ASSERT_GT(protein.NumAtoms(), 0u);
    ASSERT_GT(ligand.NumAtoms(), 0u);
    du = OEBio::OEDesignUnit(protein, ligand);
    ASSERT_TRUE(du.HasProtein());
    ASSERT_TRUE(du.HasLigand());
}

void expect_same_set(const AnnotationSet& actual, const AnnotationSet& expected) {
    EXPECT_EQ(actual.Size(), expected.Size());
    EXPECT_EQ(to_json(actual), to_json(expected));
}

bool in_residue(const OEChem::OEAtomBase& a, int number) {
    return OEChem::OEAtomGetResidue(&a).GetResidueNumber() == number;
}

AnnotationSet catalytic_cys3_set() {
    AnnotationSet set;
    const ResidueKey cys = residue("A", 3, "CYS");
    set.Add(SiteAnnotation::Catalytic(cys, atom(cys, "SG")));
    return set;
}

} // namespace

TEST(Attach, MoleculeRoundTripThroughOeb) {
    ScratchDir dir;
    const std::string path = (dir.path / "crambin.oeb").string();
    const AnnotationSet set = make_rich_set();
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    set_annotations(mol, set);
    write_oeb(path, mol);

    OEChem::OEGraphMol back;
    read_oeb(path, back);
    expect_same_set(get_annotations(back), set);
}

TEST(Attach, MultiConformerMoleculeRoundTripThroughOeb) {
    ScratchDir dir;
    const std::string path = (dir.path / "crambin_confs.oeb").string();
    OEChem::OEMol mol;
    read_test_molecule(mol, "1crn.pdb");
    std::vector<float> coords(static_cast<std::size_t>(mol.GetMaxAtomIdx()) * 3);
    mol.GetCoords(coords.data());
    ASSERT_NE(mol.NewConf(coords.data()), nullptr);
    ASSERT_EQ(mol.NumConfs(), 2u);
    const AnnotationSet set = make_rich_set();
    set_annotations(mol, set);
    write_oeb(path, mol);

    OEChem::OEMol back;
    read_oeb(path, back);
    EXPECT_EQ(back.NumConfs(), 2u);
    expect_same_set(get_annotations(back), set);
}

TEST(Attach, DesignUnitRoundTripThroughOedu) {
    ScratchDir dir;
    const std::string path = (dir.path / "6lu7.oedu").string();
    OEBio::OEDesignUnit du;
    make_6lu7_design_unit(du);
    const AnnotationSet set = make_rich_set();
    set_annotations(du, set);
    ASSERT_TRUE(OEBio::OEWriteDesignUnit(path, du));

    OEBio::OEDesignUnit back;
    ASSERT_TRUE(OEBio::OEReadDesignUnit(path, back));
    expect_same_set(get_annotations(back), set);
}

TEST(Attach, LargeUtf8SetSurvives) {
    ScratchDir dir;
    const std::string path = (dir.path / "large.oedu").string();
    const std::string big(200000, 'y');
    const std::string label = "β-strand ✓";
    AnnotationSet set;
    RegionAnnotation region = RegionAnnotation::OfResidues(REGION_HELIX, "A", 10, ' ', 20, ' ');
    region.SetLabel(label);
    region.SetProperty("big", Value::FromString(big));
    const std::string id = set.Add(region);
    OEBio::OEDesignUnit du;
    make_6lu7_design_unit(du);
    set_annotations(du, set);
    ASSERT_TRUE(OEBio::OEWriteDesignUnit(path, du));

    OEBio::OEDesignUnit back;
    ASSERT_TRUE(OEBio::OEReadDesignUnit(path, back));
    const AnnotationSet read = get_annotations(back);
    ASSERT_EQ(read.Size(), 1u);
    EXPECT_EQ(read.Get(id).GetLabel(), label);
    EXPECT_EQ(read.Get(id).GetProperty("big").AsString(), big);
}

TEST(Attach, MissingTagGivesAnEmptySetAndClearRemovesIt) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    EXPECT_EQ(get_annotations(mol).Size(), 0u);
    set_annotations(mol, catalytic_cys3_set());
    EXPECT_TRUE(mol.HasData(OESystem::OEGetTag(ANNOTATIONS_TAG)));
    clear_annotations(mol);
    EXPECT_FALSE(mol.HasData(OESystem::OEGetTag(ANNOTATIONS_TAG)));
    EXPECT_EQ(get_annotations(mol).Size(), 0u);

    OEBio::OEDesignUnit du;
    EXPECT_EQ(get_annotations(du).Size(), 0u);
    set_annotations(du, catalytic_cys3_set());
    EXPECT_TRUE(du.HasData(OESystem::OEGetTag(ANNOTATIONS_TAG)));
    clear_annotations(du);
    EXPECT_FALSE(du.HasData(OESystem::OEGetTag(ANNOTATIONS_TAG)));
}

TEST(Attach, SettingReplacesAnEarlierValue) {
    OEChem::OEGraphMol mol;
    mol.SetData(OESystem::OEGetTag(ANNOTATIONS_TAG), 3);
    set_annotations(mol, catalytic_cys3_set());
    EXPECT_EQ(get_annotations(mol).Size(), 1u);
    set_annotations(mol, AnnotationSet());
    EXPECT_EQ(get_annotations(mol).Size(), 0u);
}

TEST(Attach, NonStringTagThrows) {
    OEChem::OEGraphMol mol;
    mol.SetData(OESystem::OEGetTag(ANNOTATIONS_TAG), 3);
    try {
        (void)get_annotations(mol);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "generic data 'vallis.annotations' is not a string");
    }
    OEBio::OEDesignUnit du;
    du.SetData(OESystem::OEGetTag(ANNOTATIONS_TAG), 3);
    EXPECT_THROW((void)get_annotations(du), std::invalid_argument);
}

TEST(AtomMirror, WritesIdsAndKindTags) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    const AnnotationSet set = catalytic_cys3_set();
    MirrorOptions options;
    options.kinds = {"site.catalytic", "region"};
    mirror_to_atoms(mol, set, options);

    const unsigned ids_tag = OESystem::OEGetTag(ANNOTATION_IDS_TAG);
    const unsigned site_tag = OESystem::OEGetTag("vallis.site.catalytic");
    std::size_t marked = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (in_residue(*a, 3)) {
            ++marked;
            EXPECT_EQ(a->GetStringData(ids_tag), "a1");
            EXPECT_TRUE(a->HasData(site_tag));
            EXPECT_TRUE(a->GetBoolData(site_tag));
        } else {
            EXPECT_FALSE(a->HasData(ids_tag));
            EXPECT_FALSE(a->HasData(site_tag));
        }
        EXPECT_FALSE(a->HasData(OESystem::OEGetTag("vallis.region")));
    }
    EXPECT_EQ(marked, 6u); // CYS 3: N, CA, C, O, CB, SG
    EXPECT_EQ(mol.GetStringData(OESystem::OEGetTag(ANNOTATION_MIRROR_TAGS_TAG)),
              "vallis.annotation_ids vallis.site.catalytic");
}

TEST(AtomMirror, IdsAreSortedAndKindEntriesMatchKindOrType) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set = catalytic_cys3_set();
    set.Add(RegionAnnotation::OfResidues(REGION_HELIX, "A", 1, ' ', 4, ' '));
    MirrorOptions options;
    options.kinds = {"site", "region.helix", "region.strand"};
    mirror_to_atoms(mol, set, options);

    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (in_residue(*a, 3)) {
            EXPECT_EQ(a->GetStringData(ANNOTATION_IDS_TAG), "a1 a2");
            EXPECT_TRUE(a->GetBoolData("vallis.site"));
        } else if (in_residue(*a, 1)) {
            EXPECT_EQ(a->GetStringData(ANNOTATION_IDS_TAG), "a2");
            EXPECT_FALSE(a->HasData("vallis.site"));
        }
        if (in_residue(*a, 1) || in_residue(*a, 3)) {
            EXPECT_TRUE(a->GetBoolData("vallis.region.helix"));
        }
        EXPECT_FALSE(a->HasData("vallis.region.strand"));
    }
    EXPECT_EQ(mol.GetStringData(ANNOTATION_MIRROR_TAGS_TAG),
              "vallis.annotation_ids vallis.region.helix vallis.site");
}

TEST(AtomMirror, ClearRemovesOnlyMirrorTags) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        a->SetBoolData("vallis.health.flag", true);
        a->SetStringData("other", "kept");
    }
    mol.SetStringData("vallis.molecule.note", "kept");
    MirrorOptions options;
    options.kinds = {"site.catalytic"};
    mirror_to_atoms(mol, catalytic_cys3_set(), options);
    clear_atom_mirror(mol);

    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        EXPECT_TRUE(a->GetBoolData("vallis.health.flag"));
        EXPECT_EQ(a->GetStringData("other"), "kept");
        EXPECT_FALSE(a->HasData("vallis.site.catalytic"));
        EXPECT_FALSE(a->HasData(ANNOTATION_IDS_TAG));
    }
    EXPECT_FALSE(mol.HasData(ANNOTATION_MIRROR_TAGS_TAG));
    EXPECT_EQ(mol.GetStringData("vallis.molecule.note"), "kept");
}

TEST(AtomMirror, RemirrorReplacesThePreviousMirror) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    AnnotationSet set = catalytic_cys3_set();
    set.Add(RegionAnnotation::OfResidues(REGION_HELIX, "A", 7, ' ', 19, ' '));
    MirrorOptions site;
    site.kinds = {"site"};
    mirror_to_atoms(mol, set, site);
    MirrorOptions region;
    region.kinds = {"region"};
    mirror_to_atoms(mol, set, region);

    std::size_t in_region = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        EXPECT_FALSE(a->HasData("vallis.site"));
        if (a->GetBoolData("vallis.region")) {
            ++in_region;
        }
    }
    EXPECT_GT(in_region, 0u);
    EXPECT_EQ(mol.GetStringData(ANNOTATION_MIRROR_TAGS_TAG), "vallis.annotation_ids vallis.region");
}

TEST(AtomMirror, EntriesThatCollideWithTheIdsTagAreRejected) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1crn.pdb");
    MirrorOptions options;
    options.kinds = {"annotation_ids"};
    EXPECT_THROW(mirror_to_atoms(mol, catalytic_cys3_set(), options), std::invalid_argument);
    options.kinds = {""};
    EXPECT_THROW(mirror_to_atoms(mol, catalytic_cys3_set(), options), std::invalid_argument);
}

} // namespace Vallis::MolAnnotation
