#include "vallis/chem/annotation.h"
#include "vallis/chem/annotation/json.h"

#include "annotation_test_helpers.h"
#include "json_common.h"

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include <oechem.h>

#ifndef _WIN32
#include <sys/stat.h>
#include <unistd.h>
#endif

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace vallis::chem::annotation;

namespace {

using Json = nlohmann::json;

using test::atom;
using test::ligand_value;
using test::make_rich_set;
using test::residue;
using test::rich_provenance;

ResidueKey residue_key_for_map_test(int index) {
    // Residue numbers 1..8; the second has an insertion code.
    static const std::array<const char*, 8> NAMES = {"MET", "LYS", "VAL", "LEU",
                                                     "GLY", "HIS", "GLU", "TRP"};
    return residue("A", index + 1, NAMES[index], index == 1 ? 'B' : ' ');
}

Json doc_with_annotation(const Json& annotation) {
    return Json{{"schema", "vallis.annotations"},
                {"schema_version", 1},
                {"references", Json::array()},
                {"sequence_maps", Json::array()},
                {"annotations", Json::array({annotation})}};
}

Json plain_note(const Json& properties = Json::object()) {
    return Json{{"id", "n1"},
                {"kind", "note"},
                {"type", ""},
                {"label", ""},
                {"tags", Json::array()},
                {"properties", properties},
                {"targets", Json::array()}};
}

void expect_text_error(const std::string& text, const std::string& prefix) {
    try {
        from_json(text);
        FAIL() << "expected std::invalid_argument starting with: " << prefix;
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_EQ(message.rfind(prefix, 0), 0u) << "message was: " << message;
    }
}

void expect_error(const Json& doc, const std::string& prefix) {
    expect_text_error(doc.dump(), prefix);
}

} // namespace

TEST(Json, LosslessRoundTripWithDefaultOptions) {
    AnnotationSet s = make_rich_set();
    AnnotationSet back = from_json(to_json(s));
    ASSERT_EQ(back.Size(), s.Size());
    for (const Annotation& a : s.Annotations()) {
        EXPECT_EQ(back.Get(a.GetId()), a) << a.GetId();
    }
    EXPECT_EQ(back.References(), s.References());
    // Order is kept.
    EXPECT_EQ(back.Annotations().front().GetId(), s.Annotations().front().GetId());
    EXPECT_EQ(to_json(back), to_json(s));
}

TEST(Json, RootCarriesSchemaAndVersion) {
    auto j = Json::parse(to_json(AnnotationSet{}));
    EXPECT_EQ(j["schema"], "vallis.annotations");
    EXPECT_EQ(j["schema_version"], 1);
    EXPECT_TRUE(j["references"].is_array());
    EXPECT_TRUE(j["sequence_maps"].is_array());
    EXPECT_TRUE(j["annotations"].is_array());
    EXPECT_STREQ(ANNOTATION_JSON_SCHEMA, "vallis.annotations");
    EXPECT_EQ(ANNOTATION_JSON_SCHEMA_VERSION, 1);
}

TEST(Json, RootKeyOrderIsFixed) {
    const std::string text = to_json(AnnotationSet{});
    EXPECT_EQ(text, R"({"schema":"vallis.annotations","schema_version":1,"references":[],)"
                    R"("sequence_maps":[],"annotations":[]})");
}

TEST(Json, AnnotationKeyOrderAndTargetShapes) {
    AnnotationSet s;
    RegionAnnotation r = RegionAnnotation::Domain("ref", 1, 3, "lbl");
    r.SetProvenance(rich_provenance());
    r.AddTag("t");
    s.Add(r);
    const std::string text = to_json(s);
    EXPECT_EQ(text.find("\"annotations\":[{\"id\":\"a1\",\"kind\":\"region\",\"type\":\"domain\","
                        "\"label\":\"lbl\",\"tags\":[\"t\"],\"provenance\":{\"source\":"
                        "\"UniProtKB\",\"source_version\":\"2026_01\",\"record_id\":\"P00533\","
                        "\"evidence\":[\"ECO:0000255\",\"ECO:0000269\"],\"references\":["
                        "{\"database\":\"PubMed\",\"id\":\"12345\",\"url\":"
                        "\"https://pubmed.example/12345\"},{\"database\":\"DOI\",\"id\":"
                        "\"10.1/x\"}],\"created_by\":\"tester\"},\"properties\":{},\"targets\":"
                        "[{\"form\":\"REFERENCE_RANGE\",\"role\":\"SUBJECT\",\"reference_id\":"
                        "\"ref\",\"begin\":1,\"end\":3}]}]"),
              text.find("\"annotations\""));
    EXPECT_NE(text.find("\"annotations\":[{\"id\":\"a1\""), std::string::npos);
}

TEST(Json, KeyAndTargetFieldNames) {
    AnnotationSet s;
    const ResidueKey cys = residue("A", 145, "CYS", 'B');
    Annotation a("note");
    a.AddTarget(Target::Atom(atom(cys, "SG", 'A')));
    a.AddTarget(Target::ResidueRange("A", 1, ' ', 2, 'C', ROLE_SUBJECT, "c"));
    Target atom_with_conformer = Target::Atom(atom(cys, "CB"));
    atom_with_conformer.conformer = 3;
    a.AddTarget(atom_with_conformer);
    s.Add(a);
    auto j = Json::parse(to_json(s));
    const Json& t0 = j["annotations"][0]["targets"][0];
    EXPECT_EQ(t0["form"], "ATOM");
    EXPECT_EQ(t0["chain"], "A");
    EXPECT_EQ(t0["number"], 145);
    EXPECT_EQ(t0["insertion_code"], "B");
    EXPECT_EQ(t0["name"], "CYS");
    EXPECT_EQ(t0["component"], "");
    EXPECT_EQ(t0["atom_name"], "SG");
    EXPECT_EQ(t0["alt_loc"], "A");
    EXPECT_FALSE(t0.contains("conformer"));
    const Json& t1 = j["annotations"][0]["targets"][1];
    EXPECT_EQ(t1["begin_number"], 1);
    EXPECT_EQ(t1["begin_insertion_code"], " ");
    EXPECT_EQ(t1["end_number"], 2);
    EXPECT_EQ(t1["end_insertion_code"], "C");
    EXPECT_EQ(t1["component"], "c");
    EXPECT_EQ(j["annotations"][0]["targets"][2]["conformer"], 3);
}

TEST(Json, RangeInsertionCodesReadAsLowerCaseWriteBackUpperCase) {
    AnnotationSet s;
    Annotation a("note");
    a.AddTarget(Target::ResidueRange("A", 1, 'A', 2, 'C', ROLE_SUBJECT));
    s.Add(a);
    std::string text = to_json(s);
    for (const std::string code : {"begin_insertion_code\":\"A", "end_insertion_code\":\"C"}) {
        const std::size_t at = text.find(code);
        ASSERT_NE(at, std::string::npos) << code;
        text[at + code.size() - 1] = static_cast<char>(text[at + code.size() - 1] - 'A' + 'a');
    }
    const AnnotationSet back = from_json(text);
    const Json j = Json::parse(to_json(back));
    const Json& range = j["annotations"][0]["targets"][0];
    EXPECT_EQ(range["begin_insertion_code"], "A");
    EXPECT_EQ(range["end_insertion_code"], "C");
}

TEST(Json, HandBuiltLowerCaseInsertionCodesAreWrittenUpperCase) {
    AnnotationSet s;
    Annotation a("note");
    ResidueKey key;
    key.chain = "A";
    key.number = 10;
    key.insertion_code = 'a';
    a.AddTarget(Target::Residue(key, ROLE_SUBJECT));
    Target range = Target::ResidueRange("A", 1, ' ', 2, ' ', ROLE_CONTEXT);
    range.begin_insertion_code = 'b';
    range.end_insertion_code = 'c';
    a.AddTarget(range);
    s.Add(a);
    const Json j = Json::parse(to_json(s));
    const Json& targets = j["annotations"][0]["targets"];
    EXPECT_EQ(targets[0]["insertion_code"], "A");
    EXPECT_EQ(targets[1]["begin_insertion_code"], "B");
    EXPECT_EQ(targets[1]["end_insertion_code"], "C");
}

TEST(Json, HandBuiltLowerCaseSequenceMapInsertionCodeIsWrittenUpperCase) {
    std::vector<ConstructResidue> residues;
    ConstructResidue residue;
    residue.code = 'M';
    residue.observed = true;
    residue.key.chain = "A";
    residue.key.number = 5;
    residue.key.insertion_code = 'a';
    residue.key.name = "MET";
    residues.push_back(residue);
    AnnotationSet s;
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "M";
    s.AddReference(r);
    s.AddSequenceMap(SequenceMap("r", "A", "protein", {{RunType::MATCH, 1, 1, 1}}, residues));
    const Json j = Json::parse(to_json(s));
    EXPECT_EQ(j["sequence_maps"][0]["residues"][0], (Json::array({"A", 5, "A", "MET"})));
}

TEST(Json, RealsAndIntegersKeepTheirType) {
    AnnotationSet s;
    Annotation a("note");
    a.SetProperty("i", Value::FromInt(3));
    a.SetProperty("r", Value::FromReal(3.0));
    s.Add(a);
    const std::string text = to_json(s);
    EXPECT_NE(text.find("\"i\":3,"), std::string::npos) << text;
    EXPECT_NE(text.find("\"r\":3.0"), std::string::npos) << text;
    AnnotationSet back = from_json(text);
    EXPECT_EQ(back.Get("a1").GetProperty("i").Kind(), ValueKind::INTEGER);
    EXPECT_EQ(back.Get("a1").GetProperty("r").Kind(), ValueKind::REAL);
}

TEST(Json, SpecialRealsUseTheTaggedForm) {
    AnnotationSet s;
    Annotation a("note");
    a.SetProperty("n", Value::FromReal(std::nan("")));
    a.SetProperty("p", Value::FromReal(std::numeric_limits<double>::infinity()));
    a.SetProperty("m", Value::FromReal(-std::numeric_limits<double>::infinity()));
    a.SetProperty("pt", Value::FromPoint({1.0, 2.0, 3.0}));
    a.AddTarget(Target::Point({std::nan(""), 1.0, 2.0}));
    s.Add(a);
    auto j = Json::parse(to_json(s));
    EXPECT_EQ(j["annotations"][0]["targets"][0]["xyz"][0],
              (Json{{"$type", "real"}, {"value", "NaN"}}));
    EXPECT_TRUE(std::isnan(from_json(to_json(s)).Get("a1").GetTargets()[0].point.x));
    const Json& props = j["annotations"][0]["properties"];
    EXPECT_EQ(props["n"], (Json{{"$type", "real"}, {"value", "NaN"}}));
    EXPECT_EQ(props["p"], (Json{{"$type", "real"}, {"value", "Infinity"}}));
    EXPECT_EQ(props["m"], (Json{{"$type", "real"}, {"value", "-Infinity"}}));
    EXPECT_EQ(props["pt"], (Json{{"$type", "point"}, {"xyz", {1.0, 2.0, 3.0}}}));
}

TEST(Json, GeneratedIdsAreRestoredAndCounterContinues) {
    AnnotationSet s;
    s.Add(Annotation("note"));
    s.Add(Annotation("note"));
    AnnotationSet back = from_json(to_json(s));
    EXPECT_TRUE(back.Contains("a1"));
    EXPECT_TRUE(back.Contains("a2"));
    EXPECT_EQ(back.Add(Annotation("note")), "a3");
}

TEST(Json, MoleculeFormatsUseTheirMimeTypes) {
    AnnotationSet s;
    Annotation a("note");
    a.SetProperty("m", ligand_value());
    s.Add(a);
    JsonWriteOptions o;
    o.molecule_format = MoleculeFormat::SMILES;
    auto j = Json::parse(to_json(s, o));
    const Json& m = j["annotations"][0]["properties"]["m"];
    EXPECT_EQ(m["$type"], "molecule");
    EXPECT_EQ(m["mime"], "chemical/x-daylight-smiles");
    EXPECT_EQ(m["encoding"], "text");
    EXPECT_TRUE(m["data"].is_string());

    auto def = Json::parse(to_json(s));
    const Json& d = def["annotations"][0]["properties"]["m"];
    EXPECT_EQ(d["mime"], "chemical/x-openeye-oeb");
    EXPECT_EQ(d["encoding"], "base64");

    // The SMILES form reads back as a molecule value.
    AnnotationSet back = from_json(to_json(s, o));
    EXPECT_EQ(back.Get("a1").GetProperty("m").Kind(), ValueKind::MOLECULE);
}

TEST(Json, EveryTextMoleculeFormatRoundTrips) {
    const std::vector<std::pair<MoleculeFormat, std::string>> cases = {
        {MoleculeFormat::SDF, MIME_SDF},
        {MoleculeFormat::MMCIF, MIME_MMCIF},
        {MoleculeFormat::PDB, MIME_PDB}};
    OEChem::OEMol original;
    test::read_test_molecule(original, "STI_ideal.sdf");
    for (const auto& c : cases) {
        SCOPED_TRACE(c.second);
        AnnotationSet s;
        Annotation a("note");
        a.SetProperty("m", Value::FromMolecule(original));
        s.Add(a);
        JsonWriteOptions o;
        o.molecule_format = c.first;
        const std::string text = to_json(s, o);
        const Json doc = Json::parse(text);
        const Json& m = doc["annotations"][0]["properties"]["m"];
        EXPECT_EQ(m["mime"], c.second);
        EXPECT_EQ(m["encoding"], "text");
        AnnotationSet back = from_json(text);
        const Value v = back.Get("a1").GetProperty("m");
        ASSERT_EQ(v.Kind(), ValueKind::MOLECULE);
        OEChem::OEMol read;
        ASSERT_TRUE(v.GetMolecule(read));
        EXPECT_EQ(read.NumAtoms(), original.NumAtoms());
    }
}

TEST(Json, OmittedMoleculeIsMarkedAndSurvivesARewrite) {
    AnnotationSet s = make_rich_set();
    JsonWriteOptions o;
    o.include_molecules = false;
    const std::string once = to_json(s, o);
    EXPECT_NE(once.find("\"omitted\":true"), std::string::npos);
    EXPECT_EQ(to_json(from_json(once)), once);
    AnnotationSet back = from_json(once);
    const Annotation first = back.Get("a1");
    const Value& v = first.GetProperty("mol");
    ASSERT_EQ(v.Kind(), ValueKind::BLOB);
    EXPECT_TRUE(v.AsBlob().omitted);
    EXPECT_TRUE(v.AsBlob().bytes.empty());
    EXPECT_EQ(v.AsBlob().mime_type, "chemical/x-openeye-oeb");
}

TEST(Json, OmittedBlobMarkerRoundTripsWithItsType) {
    AnnotationSet s;
    Annotation a("note");
    a.SetProperty("b", Value::FromBlob({"abc", "image/png", false}));
    s.Add(a);
    JsonWriteOptions o;
    o.include_blobs = false;
    const std::string once = to_json(s, o);
    auto j = Json::parse(once);
    EXPECT_EQ(j["annotations"][0]["properties"]["b"],
              (Json{{"$type", "blob"}, {"omitted", true}, {"mime", "image/png"}}));
    EXPECT_EQ(to_json(from_json(once)), once);
    // include_blobs = false leaves already-omitted blobs alone and keeps molecules.
    AnnotationSet rich = make_rich_set();
    EXPECT_NE(to_json(rich, o).find("chemical/x-openeye-oeb"), std::string::npos);
}

TEST(Json, FiltersSelectAnnotationsButKeepReferences) {
    AnnotationSet s = make_rich_set();
    JsonWriteOptions o;
    o.kinds = {"site"};
    AnnotationSet sites = from_json(to_json(s, o));
    EXPECT_EQ(sites.Size(), 3u);
    for (const Annotation& a : sites.Annotations()) EXPECT_EQ(a.GetKind(), "site");
    EXPECT_EQ(sites.References(), s.References());

    JsonWriteOptions types;
    types.types = {"helix"};
    EXPECT_EQ(from_json(to_json(s, types)).Size(), 1u);

    JsonWriteOptions any;
    any.tags_any = {"kinase", "missing"};
    EXPECT_EQ(from_json(to_json(s, any)).Size(), 1u);

    JsonWriteOptions exclude;
    exclude.tags_exclude = {"kinase"};
    EXPECT_EQ(from_json(to_json(s, exclude)).Size(), s.Size() - 1);

    JsonWriteOptions src;
    src.sources = {"UniProtKB"};
    EXPECT_EQ(from_json(to_json(s, src)).Size(), 1u);

    JsonWriteOptions both;
    both.kinds = {"region"};
    both.tags_exclude = {"kinase"};
    EXPECT_EQ(from_json(to_json(s, both)).Size(), 1u);
}

TEST(Json, ReferencesAndMapsCanBeLeftOut) {
    AnnotationSet s = make_rich_set();
    JsonWriteOptions o;
    o.include_references = false;
    auto j = Json::parse(to_json(s, o));
    EXPECT_TRUE(j["references"].empty());
    EXPECT_TRUE(j["sequence_maps"].is_array());
}

TEST(Json, ProvenanceCanBeLeftOut) {
    AnnotationSet s = make_rich_set();
    JsonWriteOptions o;
    o.include_provenance = false;
    auto j = Json::parse(to_json(s, o));
    for (const Json& a : j["annotations"]) EXPECT_FALSE(a.contains("provenance"));
    EXPECT_TRUE(Json::parse(to_json(s))["annotations"][0].contains("provenance"));
    // An annotation without provenance never writes the key.
    EXPECT_FALSE(Json::parse(to_json(s))["annotations"][1].contains("provenance"));
}

TEST(Json, IndentProducesMultipleLines) {
    JsonWriteOptions o;
    o.indent = 2;
    const std::string text = to_json(make_rich_set(), o);
    EXPECT_NE(text.find("\n  \"schema\""), std::string::npos);
}

TEST(Json, ReferenceOmitsEmptyFields) {
    AnnotationSet s;
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "AC";
    s.AddReference(r);
    EXPECT_NE(to_json(s).find(R"("references":[{"id":"r","sequence":"AC"}])"), std::string::npos);
}

TEST(Json, ReaderErrorsNameTheirPath) {
    const Json root = doc_with_annotation(plain_note());
    {
        Json d = root;
        d["schema"] = "other";
        expect_error(d, "schema: ");
    }
    {
        Json d = root;
        d["schema_version"] = 2;
        expect_error(d, "schema_version: ");
    }
    {
        Json d = root;
        d["schema_version"] = "1";
        expect_error(d, "schema_version: ");
    }
    {
        Json d = root;
        d["schema_version"] = 1.0;
        expect_error(d, "schema_version: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] =
            Json::array({Json{{"form", "ATOMS"}, {"role", "SUBJECT"}}});
        expect_error(d, "annotations[0].targets[0].form: ");
    }
    {
        Json d = root;
        d["annotations"][0]["properties"]["p"] = Json{{"x", 1}};
        expect_error(d, "annotations[0].properties.p: ");
    }
    {
        Json d = root;
        d["annotations"][0]["properties"]["p"] = Json{{"$type", "image"}};
        expect_error(d, "annotations[0].properties.p.$type: ");
    }
    {
        Json d = root;
        d["annotations"][0]["properties"]["m"] = Json{{"$type", "molecule"},
                                                      {"mime", "chemical/x-openeye-oeb"},
                                                      {"encoding", "base64"},
                                                      {"data", "!!"}};
        expect_error(d, "annotations[0].properties.m.data: invalid base64");
    }
    expect_text_error("not json", "$: ");
    expect_text_error("", "$: ");
    expect_text_error("{\"schema\":", "$: ");
}

TEST(Json, ReaderRejectsWrongTypesAndMissingFields) {
    const Json root = doc_with_annotation(plain_note());
    expect_text_error("[]", "$: ");
    expect_text_error("3", "$: ");
    {
        Json d = root;
        d.erase("schema");
        expect_error(d, "schema: ");
    }
    {
        Json d = root;
        d.erase("annotations");
        expect_error(d, "annotations: ");
    }
    {
        Json d = root;
        d["annotations"] = Json::object();
        expect_error(d, "annotations: ");
    }
    {
        Json d = root;
        d.erase("references");
        expect_error(d, "references: missing required field");
    }
    {
        Json d = root;
        d.erase("sequence_maps");
        expect_error(d, "sequence_maps: missing required field");
    }
    {
        Json d = root;
        d["sequence_maps"] = "x";
        expect_error(d, "sequence_maps: ");
    }
    {
        Json d = root;
        d["references"] = "x";
        expect_error(d, "references: ");
    }
    {
        Json d = root;
        d["annotations"] = Json::array({3});
        expect_error(d, "annotations[0]: ");
    }
    {
        Json d = root;
        d["annotations"][0].erase("id");
        expect_error(d, "annotations[0].id: ");
    }
    {
        Json d = root;
        d["annotations"][0]["id"] = "";
        expect_error(d, "annotations[0].id: ");
    }
    {
        Json d = root;
        d["annotations"][0]["kind"] = 4;
        expect_error(d, "annotations[0].kind: ");
    }
    {
        Json d = root;
        d["annotations"][0]["tags"] = Json::array({1});
        expect_error(d, "annotations[0].tags[0]: ");
    }
    {
        Json d = root;
        d["annotations"][0]["tags"] = "x";
        expect_error(d, "annotations[0].tags: ");
    }
    {
        Json d = root;
        d["annotations"][0]["properties"] = Json::array();
        expect_error(d, "annotations[0].properties: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] = Json::object();
        expect_error(d, "annotations[0].targets: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] = Json::array({"x"});
        expect_error(d, "annotations[0].targets[0]: ");
    }
    {
        Json d = root;
        d["annotations"][0]["provenance"] = "x";
        expect_error(d, "annotations[0].provenance: ");
    }
    {
        Json d = root;
        d["annotations"][0]["provenance"] = Json{{"references", Json::array({Json{{"id", 3}}})}};
        expect_error(d, "annotations[0].provenance.references[0].id: ");
    }
    {
        Json d = root;
        d["references"] = Json::array({Json{{"id", "r"}}});
        expect_error(d, "references[0].sequence: ");
    }
    {
        Json d = root;
        d["references"] = Json::array({Json{{"id", "r"}, {"sequence", "ac"}}});
        expect_error(d, "references[0]: ");
    }
    {
        Json d = root;
        d["references"] = Json::array(
            {Json{{"id", "r"}, {"sequence", "AC"}}, Json{{"id", "r"}, {"sequence", "AD"}}});
        expect_error(d, "references[1]: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] = Json::array(
            {Json{{"form", "RESIDUE"}, {"role", "SUBJECT"}, {"chain", "A"}, {"number", "x"}}});
        expect_error(d, "annotations[0].targets[0].number: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] = Json::array(
            {Json{{"form", "RESIDUE"}, {"chain", "A"}, {"number", 1}, {"insertion_code", "AB"}}});
        expect_error(d, "annotations[0].targets[0].insertion_code: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] =
            Json::array({Json{{"form", "RESIDUE"}, {"chain", "A"}, {"number", 5000000000LL}}});
        expect_error(d, "annotations[0].targets[0].number: ");
    }
    {
        // A malformed target (Target::Check): a fragment with no members.
        Json d = root;
        d["annotations"][0]["targets"] =
            Json::array({Json{{"form", "FRAGMENT"}, {"role", "SUBJECT"}}});
        expect_error(d, "annotations[0].targets[0]: ");
    }
    {
        Json d = root;
        d["annotations"][0]["targets"] = Json::array({Json{{"form", "POINT"}, {"xyz", {1, 2}}}});
        expect_error(d, "annotations[0].targets[0].xyz: ");
    }
}

TEST(Json, ReaderRejectsBadValues) {
    auto with_property = [](const Json& value) {
        Json d = doc_with_annotation(plain_note(Json{{"p", value}}));
        return d;
    };
    expect_error(with_property(nullptr), "annotations[0].properties.p: ");
    expect_error(with_property(Json{{"$type", 3}}), "annotations[0].properties.p.$type: ");
    expect_error(with_property(Json{{"$type", "real"}, {"value", "nan"}}),
                 "annotations[0].properties.p.value: ");
    expect_error(with_property(Json{{"$type", "real"}}), "annotations[0].properties.p.value: ");
    expect_error(with_property(Json{{"$type", "point"}, {"xyz", {1, 2}}}),
                 "annotations[0].properties.p.xyz: ");
    expect_error(with_property(Json{{"$type", "point"}, {"xyz", {1, 2, "z"}}}),
                 "annotations[0].properties.p.xyz[2]: ");
    expect_error(with_property(Json{{"$type", "blob"}, {"mime", "image/png"}}),
                 "annotations[0].properties.p.encoding: ");
    expect_error(
        with_property(
            Json{{"$type", "blob"}, {"mime", "image/png"}, {"encoding", "text"}, {"data", "x"}}),
        "annotations[0].properties.p.encoding: ");
    expect_error(
        with_property(Json{
            {"$type", "blob"}, {"mime", "image/png"}, {"encoding", "base64"}, {"data", "Zm9v!"}}),
        "annotations[0].properties.p.data: invalid base64");
    expect_error(with_property(Json{{"$type", "blob"}, {"omitted", true}}),
                 "annotations[0].properties.p.mime: ");
    expect_error(with_property(Json{{"$type", "molecule"},
                                    {"mime", "chemical/x-daylight-smiles"},
                                    {"encoding", "text"},
                                    {"data", "Zz"}}),
                 "annotations[0].properties.p.data: ");
    expect_error(with_property(Json{{"$type", "molecule"},
                                    {"mime", "chemical/x-daylight-smiles"},
                                    {"encoding", "text"},
                                    {"data", ""}}),
                 "annotations[0].properties.p.data: ");
    expect_error(with_property(Json{{"$type", "molecule"},
                                    {"mime", "application/x-unknown"},
                                    {"encoding", "text"},
                                    {"data", "C"}}),
                 "annotations[0].properties.p.");
    expect_error(with_property(Json::array({1, Json{{"x", 1}}})),
                 "annotations[0].properties.p[1]: ");
}

TEST(Json, IntegersOutsideInt64AreRejected) {
    const std::string head =
        R"({"schema":"vallis.annotations","schema_version":1,"references":[],"sequence_maps":[],)"
        R"("annotations":)"
        R"([{"id":"n1","kind":"note","properties":{"p":)";
    const std::string tail = "},\"targets\":[]}]}";
    EXPECT_NO_THROW(from_json(head + "9223372036854775807" + tail));
    EXPECT_NO_THROW(from_json(head + "-9223372036854775808" + tail));
    expect_text_error(head + "9223372036854775808" + tail, "annotations[0].properties.p: ");
    expect_text_error(head + "18446744073709551615" + tail, "annotations[0].properties.p: ");
    expect_text_error(head + "-9223372036854775809" + tail, "annotations[0].properties.p");
    AnnotationSet s = from_json(head + "9223372036854775807" + tail);
    EXPECT_EQ(s.Get("n1").GetProperty("p").AsInt(), std::numeric_limits<std::int64_t>::max());
    // A document without sequence_maps and with no type, label or tags still reads.
    EXPECT_EQ(s.Size(), 1u);
}

TEST(Json, DeeplyNestedListIsRejectedWithItsPath) {
    const int depth = 10000;
    std::string nested(static_cast<std::size_t>(depth), '[');
    nested.append(static_cast<std::size_t>(depth), ']');
    const std::string text =
        R"({"schema":"vallis.annotations","schema_version":1,"references":[],"sequence_maps":[],)"
        R"("annotations":)"
        R"([{"id":"n1","kind":"note","properties":{"p":)" +
        nested + R"(},"targets":[]}]})";
    try {
        from_json(text);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_EQ(message.rfind("annotations[0].properties.p[0][0]", 0), 0u) << message;
        EXPECT_NE(message.find(": list nesting exceeds 64"), std::string::npos) << message;
    }
}

TEST(Json, NestingAtTheLimitIsAccepted) {
    auto nested = [](int levels) {
        std::string text(static_cast<std::size_t>(levels), '[');
        text.append(static_cast<std::size_t>(levels), ']');
        return text;
    };
    const std::string head =
        R"({"schema":"vallis.annotations","schema_version":1,"references":[],"sequence_maps":[],)"
        R"("annotations":)"
        R"([{"id":"n1","kind":"note","properties":{"p":)";
    const std::string tail = R"(},"targets":[]}]})";
    EXPECT_NO_THROW(from_json(head + nested(64) + tail));
    expect_text_error(head + nested(65) + tail, "annotations[0].properties.p");
}

TEST(Json, WriterRejectsNestingTheReaderWouldReject) {
    const auto nested = [](int levels) {
        Value value = Value::FromList({});
        for (int i = 1; i < levels; ++i) {
            value = Value::FromList({value});
        }
        return value;
    };
    AnnotationSet at_limit;
    Annotation note("note");
    note.SetProperty("p", nested(64));
    at_limit.Add(note);
    EXPECT_NO_THROW(from_json(to_json(at_limit)));

    AnnotationSet too_deep;
    Annotation deep("note");
    deep.SetProperty("p", nested(65));
    const std::string id = too_deep.Add(deep);
    try {
        to_json(too_deep);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()),
                  "annotation " + id + " property p: list nesting exceeds 64");
    }
}

TEST(Json, FailureLeavesNoPartialResult) {
    Json d = doc_with_annotation(plain_note());
    Json second = plain_note();
    second["id"] = "n2";
    second["kind"] = 7;
    d["annotations"].push_back(second);
    EXPECT_THROW(from_json(d.dump()), std::invalid_argument);
}

TEST(Json, DuplicateIdIsRejected) {
    Json d = doc_with_annotation(plain_note());
    d["annotations"].push_back(plain_note());
    expect_error(d, "annotations[1]: ");
}

TEST(Json, InvalidKindContentIsRejectedWithItsId) {
    Json region = Json{{"id", "k1"},
                       {"kind", "region"},
                       {"type", "domain"},
                       {"label", ""},
                       {"tags", Json::array()},
                       {"properties", Json::object()},
                       {"targets", Json::array()}};
    try {
        from_json(doc_with_annotation(region).dump());
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string message = e.what();
        EXPECT_EQ(message.rfind("annotations[0]: ", 0), 0u) << message;
        EXPECT_NE(message.find("annotation k1"), std::string::npos) << message;
    }
}

TEST(Json, UnknownKeysAreIgnored) {
    Json d = doc_with_annotation(plain_note());
    d["extra"] = 1;
    d["annotations"][0]["extra"] = Json::array();
    AnnotationSet s = from_json(d.dump());
    EXPECT_EQ(s.Size(), 1u);
}

TEST(Json, ReservedGeneratedFormIdsAreRestoredAndCounterStaysAbove) {
    Json note = plain_note();
    note["id"] = "a7";
    AnnotationSet s = from_json(doc_with_annotation(note).dump());
    EXPECT_EQ(s.Add(Annotation("note")), "a8");
}

TEST(Json, InvalidUtf8TextCannotBeWritten) {
    AnnotationSet s;
    Annotation a("note");
    a.SetLabel(std::string("bad \xff byte"));
    s.Add(a);
    EXPECT_THROW(to_json(s), std::invalid_argument);
}

TEST(Json, WriteAndReadFile) {
    const std::filesystem::path dir = std::filesystem::temp_directory_path();
    const std::string path = (dir / "vallis_annotation_json_test.json").string();
    AnnotationSet s = make_rich_set();
    write_json(path, s);
    AnnotationSet back = read_json(path);
    EXPECT_EQ(to_json(back), to_json(s));
    std::remove(path.c_str());

    EXPECT_THROW(write_json((dir / "no_such_dir_xyz" / "a.json").string(), s), std::runtime_error);
    try {
        read_json((dir / "no_such_file_xyz.json").string());
        FAIL() << "expected std::runtime_error";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("cannot read "), std::string::npos);
    }
}

namespace {

/// A scratch directory removed on destruction, so file tests never leak into the system temp.
struct ScratchDir {
    std::filesystem::path path;
    ScratchDir() {
        path = std::filesystem::temp_directory_path() /
               ("vallis_annotation_json_" + std::to_string(std::rand()));
        std::filesystem::remove_all(path);
        std::filesystem::create_directories(path);
    }
    ~ScratchDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

std::size_t count_entries(const std::filesystem::path& dir) {
    std::size_t n = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir)) {
        (void)e;
        ++n;
    }
    return n;
}

} // namespace

TEST(Json, WriteReplacesAnExistingFileAndLeavesNoTemporary) {
    ScratchDir dir;
    const std::filesystem::path file = dir.path / "a.json";
    {
        std::ofstream out(file);
        out << std::string(100000, 'x');
    }
    AnnotationSet s = make_rich_set();
    write_json(file.string(), s);
    std::ifstream in(file, std::ios::binary);
    const std::string content((std::istreambuf_iterator<char>(in)),
                              std::istreambuf_iterator<char>());
    EXPECT_EQ(content, to_json(s));
    EXPECT_EQ(count_entries(dir.path), 1u);
    for (const auto& e : std::filesystem::directory_iterator(dir.path)) {
        EXPECT_EQ(e.path().filename().string().find(".tmp-"), std::string::npos);
    }
}

TEST(Json, WriteToAMissingDirectoryThrowsAndLeavesNothingBehind) {
    ScratchDir dir;
    AnnotationSet s = make_rich_set();
    EXPECT_THROW(write_json((dir.path / "missing" / "a.json").string(), s), std::runtime_error);
    EXPECT_EQ(count_entries(dir.path), 0u);
}

TEST(Json, FailedRenameThrowsKeepsTheDestinationAndLeavesNoTemporary) {
    ScratchDir dir;
    const std::filesystem::path target = dir.path / "target";
    std::filesystem::create_directories(target);
    {
        std::ofstream out(target / "keep.txt");
        out << "keep";
    }
    AnnotationSet s = make_rich_set();
    try {
        write_json(target.string(), s);
        FAIL() << "expected std::runtime_error";
    } catch (const std::runtime_error& e) {
        EXPECT_EQ(std::string(e.what()), "cannot write " + target.string());
    }
    EXPECT_TRUE(std::filesystem::exists(target / "keep.txt"));
    EXPECT_EQ(count_entries(dir.path), 1u);
    EXPECT_EQ(count_entries(target), 1u);
}

TEST(Json, WriteKeepsTheExistingFilePermissionsAndHonoursTheUmaskForANewFile) {
#ifdef _WIN32
    GTEST_SKIP() << "POSIX permission bits are not meaningful on Windows";
#else
    namespace fs = std::filesystem;
    ScratchDir dir;
    AnnotationSet s = make_rich_set();

    const fs::path existing = dir.path / "existing.json";
    {
        std::ofstream out(existing);
        out << "old";
    }
    fs::permissions(existing, fs::perms::owner_read | fs::perms::owner_write,
                    fs::perm_options::replace);
    write_json(existing.string(), s);
    EXPECT_EQ(fs::status(existing).permissions(), fs::perms::owner_read | fs::perms::owner_write);

    const fs::path fresh = dir.path / "fresh.json";
    write_json(fresh.string(), s);
    EXPECT_NE(fs::status(fresh).permissions() & fs::perms::owner_read, fs::perms::none);
#endif
}

TEST(Json, TheTemporaryFileIsOwnerOnlyEvenWithAnOpenUmask) {
#ifdef _WIN32
    GTEST_SKIP() << "POSIX permission bits are not meaningful on Windows";
#else
    ScratchDir dir;
    const mode_t previous = ::umask(0);
    const auto created = detail::create_private_temporary((dir.path / "x.json").string());
    ::umask(previous);
    ASSERT_GE(created.first, 0);
    struct stat info{};
    ASSERT_EQ(::fstat(created.first, &info), 0);
    ::close(created.first);
    EXPECT_EQ(static_cast<unsigned>(info.st_mode) & 07777U, 0600U);
    EXPECT_NE(created.second.find("x.json.tmp-"), std::string::npos);
    std::filesystem::remove(created.second);
#endif
}

TEST(Json, AFreshFileGetsTheDefaultModeUnderTheUmask) {
#ifdef _WIN32
    GTEST_SKIP() << "POSIX permission bits are not meaningful on Windows";
#else
    ScratchDir dir;
    const mode_t previous = ::umask(022);
    const std::filesystem::path fresh = dir.path / "fresh.json";
    write_json(fresh.string(), make_rich_set());
    ::umask(previous);
    EXPECT_EQ(std::filesystem::status(fresh).permissions(),
              std::filesystem::perms::owner_read | std::filesystem::perms::owner_write |
                  std::filesystem::perms::group_read | std::filesystem::perms::others_read);
#endif
}

namespace {

SequenceMap json_test_map() {
    // Construct "HHMKVLGHEW": two expression-tag positions, an unobserved position and a
    // reference gap; one residue with an insertion code and a name.
    std::vector<ConstructResidue> residues;
    residues.reserve(10);
    for (int i = 0; i < 2; ++i) {
        ConstructResidue tag;
        tag.code = 'H';
        tag.expression_tag = true;
        residues.push_back(tag);
    }
    const std::string codes = "MKVLGHEW";
    for (int i = 0; i < 8; ++i) {
        ConstructResidue residue;
        residue.code = codes[static_cast<std::size_t>(i)];
        residue.observed = i != 3;
        residue.key = residue_key_for_map_test(i);
        residues.push_back(residue);
    }
    return SequenceMap("r", "A", "protein",
                       {{RunType::CONSTRUCT_ONLY, -1, 1, 2},
                        {RunType::MATCH, 1, 3, 4},
                        {RunType::REFERENCE_ONLY, 5, -1, 2},
                        {RunType::MATCH, 7, 7, 4}},
                       residues);
}

} // namespace

TEST(Json, SequenceMapsRoundTripAndRecompute) {
    AnnotationSet s;
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "MKVLATGHEW";
    s.AddReference(r);
    s.AddSequenceMap(json_test_map());
    s.AddSequenceMap(sequence_map_from_pairs("r", "B", {{10, residue("B", 1, "GLY")}}));
    s.Add(RegionAnnotation::Domain("r", 5, 8, "domain"));

    const std::string text = to_json(s);
    const Json j = Json::parse(text);
    ASSERT_EQ(j["sequence_maps"].size(), 2u);
    const Json& m = j["sequence_maps"][0];
    // The sorted-map Json loses key order, so the order is read from an ordered parse.
    std::vector<std::string> keys;
    const nlohmann::ordered_json ordered = nlohmann::ordered_json::parse(text);
    for (const auto& item : ordered["sequence_maps"][0].items()) {
        keys.push_back(item.key());
    }
    EXPECT_EQ(keys, (std::vector<std::string>{"reference_id", "chain", "component", "identity",
                                              "coverage", "runs", "residues", "construct_sequence",
                                              "expression_tags"}));
    EXPECT_EQ(m["construct_sequence"], "HHMKVLGHEW");
    EXPECT_EQ(m["expression_tags"], (Json::array({1, 2})));
    EXPECT_TRUE(m["residues"][0].is_null());
    EXPECT_TRUE(m["residues"][5].is_null());
    EXPECT_EQ(m["residues"][2], (Json::array({"A", 1, " ", "MET"})));
    EXPECT_EQ(m["runs"][0], (Json::array({"CONSTRUCT_ONLY", nullptr, 1, 2})));
    EXPECT_EQ(m["runs"][2], (Json::array({"REFERENCE_ONLY", 5, nullptr, 2})));

    AnnotationSet back = from_json(text);
    ASSERT_EQ(back.SequenceMaps().size(), 2u);
    for (const SequenceMap& original : s.SequenceMaps()) {
        const SequenceMap restored = back.GetSequenceMap(
            original.GetReferenceId(), original.GetChain(), original.GetComponent());
        EXPECT_TRUE(restored.SameContent(original));
        EXPECT_DOUBLE_EQ(restored.GetIdentity(), original.GetIdentity());
        EXPECT_DOUBLE_EQ(restored.GetCoverage(), original.GetCoverage());
    }
    EXPECT_EQ(to_json(back), text);
}

TEST(Json, SequenceMapsAreLeftOutWithTheirOptionOrTheirReferences) {
    AnnotationSet s;
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "MKVLATGHEW";
    s.AddReference(r);
    s.AddSequenceMap(json_test_map());
    JsonWriteOptions no_maps;
    no_maps.include_sequence_maps = false;
    EXPECT_TRUE(Json::parse(to_json(s, no_maps))["sequence_maps"].empty());
    // A map without its reference could not be read back, so it is left out with it.
    JsonWriteOptions no_references;
    no_references.include_references = false;
    EXPECT_TRUE(Json::parse(to_json(s, no_references))["sequence_maps"].empty());
    EXPECT_NO_THROW(from_json(to_json(s, no_references)));
}

TEST(Json, SequenceMapReaderErrorsNameTheirPaths) {
    AnnotationSet s;
    ReferenceSequence r;
    r.id = "r";
    r.sequence = "MKVLATGHEW";
    s.AddReference(r);
    s.AddSequenceMap(json_test_map());
    const Json good = Json::parse(to_json(s));
    const auto message_for = [&good](const std::function<void(Json&)>& edit) {
        Json d = good;
        edit(d);
        try {
            from_json(d.dump());
        } catch (const std::invalid_argument& e) {
            return std::string(e.what());
        }
        return std::string("no error");
    };
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["construct_sequence"] = "HHM";
              }).rfind("sequence_maps[0].construct_sequence: ", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["runs"][1][0] = "SKIP";
              }).rfind("sequence_maps[0].runs[1][0]: ", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["runs"][1][3] = 3;
              }).rfind("sequence_maps[0]: ", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["reference_id"] = "zz";
              }).rfind("sequence_maps[0]: sequence map references unknown reference 'zz'", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["expression_tags"] = {99};
              }).rfind("sequence_maps[0].expression_tags[0]: ", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0]["residues"][2] = {"A", 1};
              }).rfind("sequence_maps[0].residues[2]: ", 0),
              0u);
    EXPECT_EQ(message_for([](Json& d) {
                  d["sequence_maps"][0].erase("residues");
              }).rfind("sequence_maps[0].residues: missing required field", 0),
              0u);
    // A set keys its maps by component and chain joined with '\x1f'.
    EXPECT_EQ(message_for([](Json& d) { d["sequence_maps"][0]["chain"] = "A\x1f"; }),
              "sequence_maps[0]: sequence map chain must not contain the unit separator");
    EXPECT_EQ(message_for([](Json& d) { d["sequence_maps"][0]["component"] = "protein\x1f"; }),
              "sequence_maps[0]: sequence map component must not contain the unit separator");
    // Two maps with one identity but different content.
    EXPECT_EQ(message_for([](Json& d) {
                  Json other = d["sequence_maps"][0];
                  other["runs"] = Json::array({Json::array({"CONSTRUCT_ONLY", nullptr, 1, 10})});
                  other["expression_tags"] = Json::array();
                  d["sequence_maps"].push_back(other);
              }).rfind("sequence_maps[1]: sequence map for r/protein/A already exists", 0),
              0u);
}
