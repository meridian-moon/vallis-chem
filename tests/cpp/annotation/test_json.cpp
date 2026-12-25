#include "vallis/chem/annotation.h"
#include "vallis/chem/annotation/json.h"

#include "annotation_test_helpers.h"

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include <oechem.h>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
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
/// The random name keeps tests that run at the same time in other processes apart.
struct ScratchDir {
    std::filesystem::path path;
    ScratchDir() {
        path = std::filesystem::temp_directory_path() /
               ("vallis_annotation_json_" + std::to_string(std::random_device{}()));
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

#ifndef _WIN32

// Fault injection defined in the library, outside the public API.
namespace vallis::chem::detail::test {
void SetDirectorySyncErrorForTesting(int error) noexcept;
} // namespace vallis::chem::detail::test
namespace vallis::chem::annotation::test {
void SetOwnerChangeErrorForTesting(int error) noexcept;
void SetBeforeFinalCheckForTesting(const std::function<void()>* hook) noexcept;
} // namespace vallis::chem::annotation::test

namespace {

namespace fs = std::filesystem;

constexpr unsigned OWNER_ONLY = 0600;

/// Sets the process umask for one test and restores the old one afterwards, however it ends.
class ScopedUmask {
public:
    explicit ScopedUmask(mode_t mask) : previous_(::umask(mask)) {}
    ScopedUmask(const ScopedUmask&) = delete;
    ScopedUmask& operator=(const ScopedUmask&) = delete;
    ~ScopedUmask() { ::umask(previous_); }

private:
    mode_t previous_;
};

/// Injects an errno into one step of a write for one test, and clears it afterwards.
class ScopedFault {
public:
    using Setter = void (*)(int) noexcept;
    ScopedFault(Setter setter, int error) : setter_(setter) { setter_(error); }
    ScopedFault(const ScopedFault&) = delete;
    ScopedFault& operator=(const ScopedFault&) = delete;
    ~ScopedFault() { setter_(0); }

private:
    Setter setter_;
};

/// Runs a step inside every write of one test, after the temporary file is written and before the
/// destination is checked for the last time.
class ScopedInterruption {
public:
    explicit ScopedInterruption(std::function<void()> step) : step_(std::move(step)) {
        test::SetBeforeFinalCheckForTesting(&step_);
    }
    ScopedInterruption(const ScopedInterruption&) = delete;
    ScopedInterruption& operator=(const ScopedInterruption&) = delete;
    ~ScopedInterruption() { test::SetBeforeFinalCheckForTesting(nullptr); }

private:
    std::function<void()> step_;
};

/// Points an existing symbolic link at another target.
void retarget(const fs::path& link, const fs::path& target) {
    fs::remove(link);
    fs::create_symlink(target, link);
}

unsigned permission_bits(const fs::path& path) {
    return static_cast<unsigned>(fs::status(path).permissions() & fs::perms::all);
}

struct stat stat_of(const fs::path& path) {
    struct stat info{};
    EXPECT_EQ(::stat(path.c_str(), &info), 0) << path;
    return info;
}

std::string file_text(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void write_text(const fs::path& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
    ASSERT_TRUE(out.flush());
}

/// A set whose document is a few hundred bytes.
AnnotationSet small_set() {
    AnnotationSet set;
    set.Add(Annotation("note"));
    return set;
}

/// Expects the documented failure, which names the path as the caller gave it.
void expect_cannot_write(const fs::path& path, const AnnotationSet& set) {
    try {
        write_json(path.string(), set);
        ADD_FAILURE() << "expected std::runtime_error for " << path;
    } catch (const std::runtime_error& e) {
        EXPECT_EQ(std::string(e.what()), "cannot write " + path.string());
    }
}

} // namespace

TEST(Json, WriteKeepsTheExistingFilePermissions) {
    const ScopedUmask umask(022);
    ScratchDir dir;
    const fs::path file = dir.path / "existing.json";
    for (const unsigned mode : {0600U, 0640U, 0664U, 0444U}) {
        SCOPED_TRACE(mode);
        write_text(file, "old");
        fs::permissions(file, static_cast<fs::perms>(mode));
        write_json(file.string(), small_set());
        EXPECT_EQ(permission_bits(file), mode);
        EXPECT_EQ(file_text(file), to_json(small_set()));
        EXPECT_EQ(count_entries(dir.path), 1u);
        fs::remove(file);
    }
}

TEST(Json, FreshFileModeFollowsTheUmask) {
    const ScopedUmask umask(027);
    ScratchDir dir;
    const fs::path fresh = dir.path / "fresh.json";
    write_json(fresh.string(), small_set());
    EXPECT_EQ(permission_bits(fresh), 0640U);
    // The probe file that shows the mode is gone too.
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, WriteNeverChangesTheUmask) {
    // Files another thread creates during the writes must all get the process's umask.
    const ScopedUmask umask(077);
    ScratchDir dir;
    ScratchDir other;
    std::atomic<bool> done{false};
    std::atomic<int> wider{0};
    std::thread creator([&] {
        const std::string name = (other.path / "x").string();
        while (!done.load()) {
            const int fd = ::open(name.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0666);
            struct stat info{};
            if (fd >= 0 && ::fstat(fd, &info) == 0 && (info.st_mode & 0777U) != OWNER_ONLY) {
                ++wider;
            }
            if (fd >= 0) {
                ::close(fd);
            }
            ::unlink(name.c_str());
        }
    });
    constexpr int WRITES = 300;
    for (int i = 0; i < WRITES; ++i) {
        const fs::path fresh = dir.path / ("fresh" + std::to_string(i) + ".json");
        EXPECT_NO_THROW(write_json(fresh.string(), small_set()));
    }
    done.store(true);
    creator.join();
    EXPECT_EQ(wider.load(), 0);
}

TEST(Json, TheTemporaryFileIsOwnerOnlyWhileItIsWritten) {
    // Another thread watches the directory during the write. The umask is open and the file being
    // replaced is readable by everyone, so only the creation mode keeps the temporary private.
    const ScopedUmask umask(0);
    ScratchDir dir;
    const fs::path file = dir.path / "watched.json";
    write_text(file, "old");
    fs::permissions(file, static_cast<fs::perms>(0644));
    AnnotationSet set;
    Annotation note("note");
    note.SetProperty("big", Value::FromString(std::string(std::size_t{16} << 20U, 'x')));
    set.Add(note);
    const auto full_size = static_cast<off_t>(to_json(set).size());

    std::atomic<bool> done{false};
    std::atomic<int> owner_only{0};
    std::atomic<int> exposed{0};
    std::thread watcher([&] {
        while (!done.load()) {
            std::error_code ec;
            for (fs::directory_iterator it(dir.path, ec), end; !ec && it != end; it.increment(ec)) {
                struct stat info{};
                if (it->path() == file || ::lstat(it->path().c_str(), &info) != 0) {
                    continue;
                }
                if ((info.st_mode & 0777U) == OWNER_ONLY) {
                    ++owner_only;
                } else if (info.st_size < full_size) {
                    // The finished file takes its final mode just before the rename.
                    ++exposed;
                }
            }
        }
    });
    // One write is nearly always seen; a busy machine may need more.
    constexpr int ATTEMPTS = 50;
    for (int i = 0; i < ATTEMPTS && owner_only.load() == 0; ++i) {
        EXPECT_NO_THROW(write_json(file.string(), set));
    }
    done.store(true);
    watcher.join();
    EXPECT_GT(owner_only.load(), 0);
    EXPECT_EQ(exposed.load(), 0);
    EXPECT_EQ(permission_bits(file), 0644U);
}

TEST(Json, WriteThroughASymlinkReplacesTheTarget) {
    const ScopedUmask umask(022);
    ScratchDir dir;
    ScratchDir links;
    const fs::path target = dir.path / "target.json";
    write_text(target, "old");
    fs::permissions(target, static_cast<fs::perms>(0640));
    const fs::path link = links.path / "link.json";
    fs::create_symlink(target, link);
    // A temporary file could not be created beside the link, only beside the target.
    fs::permissions(links.path, static_cast<fs::perms>(0555));
    const AnnotationSet set = make_rich_set();
    EXPECT_NO_THROW(write_json(link.string(), set));
    fs::permissions(links.path, static_cast<fs::perms>(0755));

    EXPECT_TRUE(fs::is_symlink(link));
    EXPECT_EQ(fs::read_symlink(link), target);
    EXPECT_FALSE(fs::is_symlink(target));
    EXPECT_EQ(file_text(target), to_json(set));
    EXPECT_EQ(permission_bits(target), 0640U);
    EXPECT_EQ(count_entries(dir.path), 1u);
    EXPECT_EQ(count_entries(links.path), 1u);
}

TEST(Json, WriteFollowsAChainOfRelativeSymlinks) {
    ScratchDir dir;
    fs::create_directories(dir.path / "data" / "deep");
    fs::create_directories(dir.path / "links");
    const fs::path target = dir.path / "data" / "target.json";
    write_text(target, "old");
    // "shortcut/.." is data, the parent of the directory the link names, not links.
    fs::create_directory_symlink("../data/deep", dir.path / "links" / "shortcut");
    fs::create_symlink("shortcut/../target.json", dir.path / "links" / "second.json");
    fs::create_symlink("links/second.json", dir.path / "first.json");
    write_json((dir.path / "first.json").string(), small_set());

    EXPECT_EQ(fs::read_symlink(dir.path / "first.json"), "links/second.json");
    EXPECT_EQ(fs::read_symlink(dir.path / "links" / "second.json"), "shortcut/../target.json");
    EXPECT_FALSE(fs::is_symlink(target));
    EXPECT_EQ(file_text(target), to_json(small_set()));
    EXPECT_EQ(count_entries(dir.path), 3u);
    EXPECT_EQ(count_entries(dir.path / "links"), 2u);
    EXPECT_EQ(count_entries(dir.path / "data"), 2u);
}

TEST(Json, WriteThroughADanglingSymlinkCreatesTheTarget) {
    const ScopedUmask umask(027);
    ScratchDir dir;
    fs::create_directories(dir.path / "data");
    const fs::path link = dir.path / "link.json";
    fs::create_symlink("data/new.json", link);
    write_json(link.string(), small_set());
    EXPECT_TRUE(fs::is_symlink(link));
    EXPECT_EQ(file_text(dir.path / "data" / "new.json"), to_json(small_set()));
    EXPECT_EQ(permission_bits(dir.path / "data" / "new.json"), 0640U);
    EXPECT_EQ(count_entries(dir.path), 2u);
    EXPECT_EQ(count_entries(dir.path / "data"), 1u);
}

TEST(Json, SymlinksThatNameNoWritableFileThrowAndStay) {
    ScratchDir dir;
    fs::create_directories(dir.path / "folder");
    fs::create_symlink("missing/new.json", dir.path / "nowhere");
    fs::create_symlink("loop_b", dir.path / "loop_a");
    fs::create_symlink("loop_a", dir.path / "loop_b");
    fs::create_symlink("folder", dir.path / "to_folder");
    for (const char* name : {"nowhere", "loop_a", "to_folder"}) {
        SCOPED_TRACE(name);
        expect_cannot_write(dir.path / name, small_set());
        EXPECT_TRUE(fs::is_symlink(dir.path / name));
        EXPECT_EQ(count_entries(dir.path), 5u);
        EXPECT_EQ(count_entries(dir.path / "folder"), 0u);
    }
}

TEST(Json, WriteOverASpecialFileThrowsAndKeepsIt) {
    // Renaming over a FIFO or a device would replace it with a regular file.
    ScratchDir dir;
    const fs::path fifo = dir.path / "fifo";
    ASSERT_EQ(::mkfifo(fifo.c_str(), OWNER_ONLY), 0);
    fs::create_symlink("fifo", dir.path / "link");
    expect_cannot_write(fifo, small_set());
    expect_cannot_write(dir.path / "link", small_set());
    EXPECT_TRUE(fs::is_fifo(fifo));
    EXPECT_EQ(count_entries(dir.path), 2u);
}

TEST(Json, WriteIntoAnUnwritableDirectoryKeepsTheOldFile) {
    if (::geteuid() == 0) {
        GTEST_SKIP() << "root writes to directories regardless of their permission bits";
    }
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    fs::permissions(dir.path, static_cast<fs::perms>(0555));
    expect_cannot_write(file, small_set());
    expect_cannot_write(dir.path / "new.json", small_set());
    fs::permissions(dir.path, static_cast<fs::perms>(0755));
    EXPECT_EQ(file_text(file), "old");
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, AFailedWriteKeepsTheOldFileAndLeavesNoTemporary) {
    // A file size limit makes write(2) stop part way through the document, as a full disk would.
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    struct rlimit previous{};
    ASSERT_EQ(::getrlimit(RLIMIT_FSIZE, &previous), 0);
    struct rlimit limited = previous;
    limited.rlim_cur = 4096;
    auto* const handler = std::signal(SIGXFSZ, SIG_IGN);
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &limited), 0);
    std::string message;
    try {
        write_json(file.string(), make_rich_set());
    } catch (const std::runtime_error& e) {
        message = e.what();
    }
    ASSERT_EQ(::setrlimit(RLIMIT_FSIZE, &previous), 0);
    std::signal(SIGXFSZ, handler);
    EXPECT_EQ(message, "cannot write " + file.string());
    EXPECT_EQ(file_text(file), "old");
    EXPECT_EQ(count_entries(dir.path), 1u);
}

#ifdef __APPLE__
TEST(Json, AFailedRenameKeepsTheOldFileAndLeavesNoTemporary) {
    // An immutable file refuses to be replaced, after the temporary has been written in full.
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    ASSERT_EQ(::chflags(file.c_str(), UF_IMMUTABLE), 0);
    expect_cannot_write(file, small_set());
    ASSERT_EQ(::chflags(file.c_str(), 0), 0);
    EXPECT_EQ(file_text(file), "old");
    EXPECT_EQ(count_entries(dir.path), 1u);
}
#endif

TEST(Json, WriteKeepsTheGroupOfTheFileItReplaces) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    const gid_t default_group = stat_of(file).st_gid;
    const int count = ::getgroups(0, nullptr);
    ASSERT_GE(count, 0);
    std::vector<gid_t> groups(static_cast<std::size_t>(count));
    ASSERT_EQ(::getgroups(count, groups.data()), count);
    gid_t other = default_group;
    for (const gid_t group : groups) {
        if (group != default_group && ::chown(file.c_str(), static_cast<uid_t>(-1), group) == 0) {
            other = group;
            break;
        }
    }
    if (other == default_group) {
        GTEST_SKIP() << "the user belongs to no second group";
    }
    fs::permissions(file, static_cast<fs::perms>(0660));
    write_json(file.string(), small_set());
    EXPECT_EQ(stat_of(file).st_gid, other);
    EXPECT_EQ(permission_bits(file), 0660U);
    EXPECT_EQ(file_text(file), to_json(small_set()));

    // When the process may not change the owner (EPERM), or its user namespace does not know the
    // old one (EINVAL), the write succeeds without it; any other failure is reported and leaves
    // the old file.
    for (const int error : {EPERM, EINVAL}) {
        SCOPED_TRACE(error);
        write_text(file, "old");
        ASSERT_EQ(::chown(file.c_str(), static_cast<uid_t>(-1), other), 0);
        const ScopedFault fault(&test::SetOwnerChangeErrorForTesting, error);
        EXPECT_NO_THROW(write_json(file.string(), make_rich_set()));
        EXPECT_EQ(stat_of(file).st_gid, default_group);
        EXPECT_EQ(permission_bits(file), 0660U);
        EXPECT_EQ(file_text(file), to_json(make_rich_set()));
    }
    ASSERT_EQ(::chown(file.c_str(), static_cast<uid_t>(-1), other), 0);
    {
        const ScopedFault fault(&test::SetOwnerChangeErrorForTesting, EIO);
        expect_cannot_write(file, small_set());
        EXPECT_EQ(stat_of(file).st_gid, other);
        EXPECT_EQ(file_text(file), to_json(make_rich_set()));
    }
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, ALinkRetargetedDuringTheWriteFailsAndLeavesEveryFile) {
    // The new target was never checked, and the first one's permissions are not its own.
    ScratchDir dir;
    const fs::path first = dir.path / "first.json";
    const fs::path second = dir.path / "second.json";
    const fs::path fifo = dir.path / "fifo";
    const fs::path link = dir.path / "link.json";
    write_text(first, "first");
    write_text(second, "second");
    fs::permissions(first, static_cast<fs::perms>(0644));
    fs::permissions(second, static_cast<fs::perms>(0600));
    ASSERT_EQ(::mkfifo(fifo.c_str(), OWNER_ONLY), 0);
    for (const char* target : {"second.json", "fifo", "absent.json"}) {
        SCOPED_TRACE(target);
        fs::remove(link);
        fs::create_symlink("first.json", link);
        const ScopedInterruption swap([&] { retarget(link, target); });
        expect_cannot_write(link, small_set());
        EXPECT_EQ(fs::read_symlink(link), target);
        EXPECT_EQ(file_text(first), "first");
        EXPECT_EQ(file_text(second), "second");
        EXPECT_EQ(permission_bits(second), OWNER_ONLY);
        EXPECT_TRUE(fs::is_fifo(fifo));
        EXPECT_EQ(count_entries(dir.path), 4u);
    }
}

TEST(Json, ADirectoryLinkRetargetedDuringTheWriteFailsAndLeavesBothDirectories) {
    ScratchDir dir;
    const fs::path link = dir.path / "current";
    for (const char* name : {"v1", "v2"}) {
        fs::create_directories(dir.path / name);
        write_text(dir.path / name / "a.json", name);
    }
    // The second file exists in neither directory, so only the directory tells the two apart.
    for (const char* file : {"a.json", "new.json"}) {
        SCOPED_TRACE(file);
        fs::remove(link);
        fs::create_directory_symlink("v1", link);
        const ScopedInterruption swap([&] { retarget(link, "v2"); });
        expect_cannot_write(link / file, small_set());
        for (const char* name : {"v1", "v2"}) {
            EXPECT_EQ(file_text(dir.path / name / "a.json"), name);
            EXPECT_EQ(count_entries(dir.path / name), 1u) << name;
        }
    }
}

TEST(Json, ADirectorySwappedForAnotherDuringTheWriteFailsAndLeavesBoth) {
    ScratchDir dir;
    const fs::path current = dir.path / "current";
    const fs::path aside = dir.path / "aside";
    const fs::path file = current / "a.json";
    fs::create_directories(current);
    write_text(file, "old");
    const ScopedInterruption swap([&] {
        fs::rename(current, aside);
        fs::create_directories(current);
        // The temporary file moves along, so the rename would succeed if it were tried.
        for (const fs::directory_entry& entry : fs::directory_iterator(aside)) {
            if (entry.path().filename() != "a.json") {
                fs::rename(entry.path(), current / entry.path().filename());
            }
        }
        write_text(file, "theirs");
    });
    expect_cannot_write(file, small_set());
    EXPECT_EQ(file_text(file), "theirs");
    EXPECT_EQ(file_text(aside / "a.json"), "old");
    EXPECT_EQ(count_entries(current), 1u);
    EXPECT_EQ(count_entries(aside), 1u);
}

TEST(Json, AFileThatStopsBeingRegularDuringTheWriteIsKept) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    const fs::path other = dir.path / "other.json";
    write_text(other, "other");
    const std::array<std::pair<fs::file_type, std::function<void()>>, 3> replacements = {{
        {fs::file_type::fifo, [&] { ASSERT_EQ(::mkfifo(file.c_str(), OWNER_ONLY), 0); }},
        {fs::file_type::directory, [&] { fs::create_directory(file); }},
        {fs::file_type::symlink, [&] { fs::create_symlink("other.json", file); }},
    }};
    for (const auto& [type, create] : replacements) {
        SCOPED_TRACE(static_cast<int>(type));
        write_text(file, "old");
        const ScopedInterruption replace([&, &make = create] {
            fs::remove(file);
            make();
        });
        expect_cannot_write(file, small_set());
        EXPECT_EQ(fs::symlink_status(file).type(), type);
        EXPECT_EQ(file_text(other), "other");
        EXPECT_EQ(count_entries(dir.path), 2u);
        fs::remove(file);
    }
}

TEST(Json, AFileThatAppearsDuringTheWriteIsReplaced) {
    const ScopedUmask umask(027);
    ScratchDir dir;
    const fs::path file = dir.path / "new.json";
    const fs::path link = dir.path / "link.json";
    fs::create_symlink("new.json", link);
    for (const fs::path& path : {file, link}) {
        SCOPED_TRACE(path);
        const ScopedInterruption create([&] {
            write_text(file, "theirs");
            fs::permissions(file, static_cast<fs::perms>(OWNER_ONLY));
        });
        EXPECT_NO_THROW(write_json(path.string(), small_set()));
        EXPECT_EQ(file_text(file), to_json(small_set()));
        // No file was there at the start, so the new one has the mode of any new file.
        EXPECT_EQ(permission_bits(file), 0640U);
        EXPECT_TRUE(fs::is_symlink(link));
        EXPECT_EQ(count_entries(dir.path), 2u);
        fs::remove(file);
    }
}

TEST(Json, AFileReplacedDuringTheWriteIsReplacedAgain) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    fs::permissions(file, static_cast<fs::perms>(0640));
    const ScopedInterruption replace([&] {
        write_text(dir.path / "theirs", "theirs");
        fs::permissions(dir.path / "theirs", static_cast<fs::perms>(OWNER_ONLY));
        fs::rename(dir.path / "theirs", file);
    });
    EXPECT_NO_THROW(write_json(file.string(), small_set()));
    EXPECT_EQ(file_text(file), to_json(small_set()));
    // The mode is that of the file found at the start.
    EXPECT_EQ(permission_bits(file), 0640U);
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, AFileDeletedDuringTheWriteIsWrittenAnew) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    fs::permissions(file, static_cast<fs::perms>(0640));
    const ScopedInterruption remove([&] { fs::remove(file); });
    EXPECT_NO_THROW(write_json(file.string(), small_set()));
    EXPECT_EQ(file_text(file), to_json(small_set()));
    EXPECT_EQ(permission_bits(file), 0640U);
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, ConcurrentWritesToOnePathAllSucceed) {
    ScratchDir dir;
    const fs::path file = dir.path / "shared.json";
    constexpr int WRITERS = 8;
    constexpr int WRITES = 40;
    // Documents of different lengths, so a mixture of two could not pass for either.
    std::vector<AnnotationSet> sets(WRITERS);
    std::vector<std::string> documents;
    for (int i = 0; i < WRITERS; ++i) {
        Annotation note("note");
        note.SetProperty("text", Value::FromString(std::string(std::size_t{1000} * i, 'x')));
        sets[i].Add(note);
        documents.push_back(to_json(sets[i]));
    }
    std::atomic<int> failures{0};
    std::vector<std::thread> writers;
    writers.reserve(WRITERS);
    for (const AnnotationSet& set : sets) {
        writers.emplace_back([&failures, &file, &set] {
            for (int i = 0; i < WRITES; ++i) {
                try {
                    write_json(file.string(), set);
                } catch (const std::exception&) {
                    ++failures;
                }
            }
        });
    }
    for (std::thread& writer : writers) {
        writer.join();
    }
    EXPECT_EQ(failures.load(), 0);
    EXPECT_NE(std::find(documents.begin(), documents.end(), file_text(file)), documents.end());
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, AFileRewrittenInPlaceDuringTheWriteIsReplaced) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    const ScopedInterruption rewrite([&] { write_text(file, "rewritten in place"); });
    write_json(file.string(), small_set());
    EXPECT_EQ(file_text(file), to_json(small_set()));
    EXPECT_EQ(count_entries(dir.path), 1u);
}

TEST(Json, DirectorySyncFailureIsReportedWithTheNewFileInPlace) {
    ScratchDir dir;
    const fs::path file = dir.path / "a.json";
    write_text(file, "old");
    {
        const ScopedFault fault(&vallis::chem::detail::test::SetDirectorySyncErrorForTesting, EIO);
        try {
            write_json(file.string(), small_set());
            ADD_FAILURE() << "write_json did not report the failed directory sync";
        } catch (const std::runtime_error& e) {
            const std::string message = e.what();
            EXPECT_NE(message.find(file.string()), std::string::npos) << message;
            EXPECT_NE(message.find("directory could not be synced"), std::string::npos) << message;
        }
    }
    EXPECT_EQ(file_text(file), to_json(small_set()));
    EXPECT_EQ(count_entries(dir.path), 1u);

    // A file system that cannot sync a directory is not an error.
    const ScopedFault fault(&vallis::chem::detail::test::SetDirectorySyncErrorForTesting, EINVAL);
    EXPECT_NO_THROW(write_json(file.string(), make_rich_set()));
    EXPECT_EQ(file_text(file), to_json(make_rich_set()));
}

#endif // _WIN32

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
