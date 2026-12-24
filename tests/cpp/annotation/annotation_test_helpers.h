/// \file annotation_test_helpers.h
/// \brief Helpers shared by the annotation tests.
#pragma once

#include "vallis/chem/annotation.h"

#include <gtest/gtest.h>

#include <oechem.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::chem::annotation::test {

/// Read a file from tests/data; OEChem picks the format from the extension.
inline void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

/// The PDB reader's default flavour, named so that tests whose residues share an author number
/// do not depend on what a stream defaults to.
inline constexpr unsigned int DEFAULT_PDB_FLAVOR =
    OEChem::OEIFlavor::Generic::Default | OEChem::OEIFlavor::PDB::Default;

/// Read a PDB file from tests/data keeping every alternate location.
inline void read_with_alternate_locations(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_ANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(path));
    stream.SetFlavor(OEChem::OEFormat::PDB, DEFAULT_PDB_FLAVOR | OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
}

inline void read_pdb_text(OEChem::OEMolBase& mol, const std::string& text) {
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    stream.SetFlavor(OEChem::OEFormat::PDB, DEFAULT_PDB_FLAVOR);
    ASSERT_TRUE(stream.openstring(text));
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
}

struct PdbResidue {
    std::string name;
    int number = 0;
    char insertion_code = ' ';
};

inline std::string seqres_line(const std::vector<std::string>& names) {
    std::array<char, 32> start{};
    std::snprintf(start.data(), start.size(), "SEQRES   1 A %4zu ", names.size());
    std::string line = start.data();
    for (const std::string& name : names) {
        line += " " + name;
    }
    return line;
}

/// A SEQADV record of chain A for a residue the database sequence lacks or, with ``db_name`` and
/// ``db_number``, for one that replaces that residue of UniProt P00000.
inline std::string seqadv_line(const std::string& name, int number, const std::string& conflict,
                               char insertion_code = ' ', const std::string& db_name = "",
                               const std::string& db_number = "") {
    std::array<char, 96> line{};
    std::snprintf(line.data(), line.size(), "SEQADV XXXX %3s A %4d%c UNP  %-9s %3s %5s %-21s",
                  name.c_str(), number, insertion_code, "P00000", db_name.c_str(),
                  db_number.c_str(), conflict.c_str());
    return line.data();
}

/// A MODRES record of chain A that gives a modified residue its parent.
inline std::string modres_line(const std::string& name, int number, const std::string& parent) {
    std::array<char, 64> line{};
    std::snprintf(line.data(), line.size(), "MODRES XXXX %3s A %4d  %3s  %s", name.c_str(), number,
                  parent.c_str(), "MODIFIED RESIDUE");
    return line.data();
}

/// A PDB record of chain A: a HEADER, the given header lines, then a few backbone atoms of each
/// residue (N, CA, C and O, or P, C3' and C1' of a deoxynucleotide), a residue ``LIG`` as HETATM.
/// With more than one model, every model holds the same atoms.
inline std::string chain_a_pdb(const std::vector<std::string>& header_lines,
                               const std::vector<PdbResidue>& residues, int models = 1) {
    std::string text =
        "HEADER    TEST FIXTURE                            22-DEC-26   XXXX              \n";
    for (const std::string& line : header_lines) {
        text += line + "\n";
    }
    struct BackboneAtom {
        const char* name;
        double dx;
        double dy;
        const char* element;
    };
    const std::vector<BackboneAtom> peptide = {{" N  ", 0.0, 0.0, "N"},
                                               {" CA ", 1.46, 0.0, "C"},
                                               {" C  ", 2.0, 1.42, "C"},
                                               {" O  ", 1.3, 2.4, "O"}};
    const std::vector<BackboneAtom> nucleotide = {
        {" P  ", 0.0, 0.0, "P"}, {" C3'", 1.46, 0.0, "C"}, {" C1'", 2.0, 1.42, "C"}};
    std::string atoms;
    int serial = 0;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const PdbResidue& residue = residues[i];
        const bool het = residue.name == "LIG";
        const bool dna = residue.name.size() == 2 && residue.name.front() == 'D';
        for (const BackboneAtom& atom : dna ? nucleotide : peptide) {
            std::array<char, 96> line{};
            std::snprintf(line.data(), line.size(),
                          "%-6s%5d %-4s %3s A%4d%c   %8.3f%8.3f%8.3f  1.00  0.00          %2s",
                          het ? "HETATM" : "ATOM", ++serial, atom.name, residue.name.c_str(),
                          residue.number, residue.insertion_code,
                          3.8 * static_cast<double>(i) + atom.dx, atom.dy, 0.0, atom.element);
            atoms += std::string(line.data()) + "\n";
        }
    }
    if (models == 1) {
        return text + atoms + "END\n";
    }
    for (int model = 1; model <= models; ++model) {
        std::array<char, 32> line{};
        std::snprintf(line.data(), line.size(), "MODEL     %4d\n", model);
        text += line.data() + atoms + "ENDMDL\n";
    }
    return text + "END\n";
}

inline ResidueKey residue(const std::string& chain, int number, const std::string& name,
                          char icode = ' ') {
    ResidueKey key;
    key.chain = chain;
    key.number = number;
    key.insertion_code = icode;
    key.name = name;
    return key;
}

inline AtomKey atom(const ResidueKey& r, const std::string& name, char alt = ' ') {
    AtomKey key;
    key.residue = r;
    key.atom_name = name;
    key.alt_loc = alt;
    return key;
}

inline Value ligand_value() {
    OEChem::OEMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    return Value::FromMolecule(mol);
}

inline Provenance rich_provenance() {
    Provenance p;
    p.source = "UniProtKB";
    p.source_version = "2026_01";
    p.record_id = "P00533";
    p.evidence = {"ECO:0000255", "ECO:0000269"};
    p.references = {{"PubMed", "12345", "https://pubmed.example/12345"}, {"DOI", "10.1/x", ""}};
    p.created_by = "tester";
    return p;
}

/// A set holding every class, every target form and every value kind.
inline AnnotationSet make_rich_set() {
    AnnotationSet s;
    ReferenceSequence ref;
    ref.id = "UniProtKB:P00533";
    ref.sequence = "MRPSGTAGAALLALLAALCPASRA";
    ref.description = "Epidermal growth factor receptor";
    ref.organism = "Homo sapiens";
    ref.taxon_id = 9606;
    ref.provenance = rich_provenance();
    s.AddReference(ref);
    ReferenceSequence bare;
    bare.id = "bare";
    bare.sequence = "ACDE";
    s.AddReference(bare);

    const ResidueKey cys = residue("A", 145, "CYS");
    const ResidueKey his = residue("A", 41, "HIS", 'B');
    const AtomKey sg = atom(cys, "SG", 'B');

    RegionAnnotation domain = RegionAnnotation::Domain("UniProtKB:P00533", 2, 9, "β-strand ✓");
    domain.AddTag("kinase");
    domain.AddTag("ünï");
    domain.SetProvenance(rich_provenance());
    domain.SetProperty("big", Value::FromString(std::string(200000, 'x')));
    domain.SetProperty("text", Value::FromString("β-strand ✓ \"quoted\"\n\t\\"));
    domain.SetProperty("flag", Value::FromBool(true));
    domain.SetProperty("count", Value::FromInt(-9007199254740993LL));
    domain.SetProperty("ratio", Value::FromReal(0.1));
    domain.SetProperty("whole", Value::FromReal(3.0));
    domain.SetProperty("nan", Value::FromReal(std::nan("")));
    domain.SetProperty("inf", Value::FromReal(std::numeric_limits<double>::infinity()));
    domain.SetProperty("ninf", Value::FromReal(-std::numeric_limits<double>::infinity()));
    domain.SetProperty("pt", Value::FromPoint({1.5, -2.0, 3.25}));
    domain.SetProperty("mol", ligand_value());
    domain.SetProperty("blob", Value::FromBlob({std::string("a\0b\xff", 4), "image/png", false}));
    domain.SetProperty("list", Value::FromList({Value::FromInt(1), Value::FromString("two"),
                                                Value::FromList({Value::FromReal(3.5)})}));
    s.Add(domain);

    s.Add(RegionAnnotation::OfResidues(REGION_HELIX, "A", 10, ' ', 20, 'A'));
    SegmentAnnotation seg =
        SegmentAnnotation::OfResidues(SEGMENT_EXPRESSION_TAG, "A", 1, ' ', 6, ' ', "comp1");
    s.Add(seg);
    s.Add(SiteAnnotation::Catalytic(cys, sg));
    s.Add(SiteAnnotation::Covalent(cys, sg, atom(his, "NE2")));
    s.Add(SiteAnnotation::Binding({cys, his}, "STI"));
    s.Add(ConnectionAnnotation::Between("disulfide", sg, atom(his, "SG")));
    s.Add(ConnectionAnnotation::BetweenPositions("cross_link", "UniProtKB:P00533", 3, "CA", 5, ""));
    s.Add(InteractionAnnotation::For(
        Target::Interaction("hydrogen_bond", {atom(cys, "N")}, {atom(his, "O", 'A')})));
    s.Add(VariantAnnotation::Substitution("UniProtKB:P00533", 4, "S", "A", ORIGIN_ENGINEERED));
    s.Add(MissingAnnotation::ResiduesBetween("internal", 3, cys, his));
    s.Add(MissingAnnotation::Atoms(cys, {"CB", "SG"}));

    Annotation extra("note");
    extra.SetType("free");
    Target point = Target::Point({1.0, 2.0, 3.0});
    point.conformer = 2;
    extra.AddTarget(point);
    Target nan_point = Target::Point({-std::numeric_limits<double>::infinity(), 0.0, -0.0});
    nan_point.role = ROLE_CONTEXT;
    extra.AddTarget(nan_point);
    extra.AddTarget(Target::Component("ligand"));
    extra.AddTarget(Target::FragmentOfAtoms({sg, atom(cys, "CB")}));
    extra.AddTarget(Target::FragmentOfResidues({cys, his}));
    Target ref_atom = Target::ReferenceRange("bare", 2, 2);
    ref_atom.atom_name = "CA";
    ref_atom.chain = "B";
    ref_atom.component = "c";
    extra.AddTarget(ref_atom);
    Target atom_target = Target::Atom(sg, ROLE_ANCHOR);
    atom_target.conformer = 0;
    extra.AddTarget(atom_target);
    extra.AddTarget(Target::Residue(residue("", 0, "")));
    extra.SetLabel("label with \"quotes\"");
    s.Add(extra);

    Annotation restored("note");
    restored.SetId("manual");
    s.Add(restored);
    return s;
}

} // namespace vallis::chem::annotation::test
