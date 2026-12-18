/// \file annotation_test_helpers.h
/// \brief Helpers shared by the MolAnnotation tests.
#pragma once

#include "vallis/chem/MolAnnotation/MolAnnotation.h"

#include <oechem.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace Vallis::MolAnnotation::test {

/// Read a file from tests/data; OEChem picks the format from the extension.
inline void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(VALLIS_MOLANNOTATION_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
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

} // namespace Vallis::MolAnnotation::test
