#include "vallis/chem/MolAnnotation/attach.h"

#include "vallis/chem/MolAnnotation/annotation.h"
#include "vallis/chem/MolAnnotation/json.h"
#include "vallis/chem/MolAnnotation/resolve.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <cctype>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace Vallis::MolAnnotation {

namespace {

/// The string under ``tag``, or nullptr when the tag is absent or holds another type.
///
/// The type is checked before reading, because OEBase::GetData warns on a type mismatch.
const std::string* string_data(const OESystem::OEBase& obj, unsigned tag, bool& present) {
    OESystem::OEIter<OESystem::OEBaseData> data = obj.GetDataIter(tag);
    present = static_cast<bool>(data);
    if (!data || data->GetDataType() != OESystem::OEGetDataType<std::string>()) {
        return nullptr;
    }
    return &obj.GetData<std::string>(tag);
}

/// Replace whatever ``tag`` holds with ``value``.
///
/// OEBase::SetData refuses to overwrite data of another type, so the old data goes first.
template <typename T>
void replace_data(OESystem::OEBase& obj, unsigned tag, const T& value) {
    obj.DeleteData(tag);
    if (!obj.SetData(tag, value)) {
        throw std::runtime_error(std::string("cannot set generic data '") +
                                 OESystem::OEGetTag(tag) + "'");
    }
}

void set_on(OESystem::OEBase& obj, const AnnotationSet& set) {
    // Serialize first, so a set that cannot be written leaves the object unchanged.
    const std::string text = to_json(set);
    replace_data(obj, OESystem::OEGetTag(ANNOTATIONS_TAG), text);
}

AnnotationSet get_from(const OESystem::OEBase& obj) {
    bool present = false;
    const std::string* text = string_data(obj, OESystem::OEGetTag(ANNOTATIONS_TAG), present);
    if (!present) {
        return {};
    }
    if (text == nullptr) {
        throw std::invalid_argument(std::string("generic data '") + ANNOTATIONS_TAG +
                                    "' is not a string");
    }
    return from_json(*text);
}

std::string joined(const std::vector<std::string>& words) {
    std::string text;
    for (const std::string& word : words) {
        if (!text.empty()) {
            text += ' ';
        }
        text += word;
    }
    return text;
}

/// Every mirror entry becomes one atom tag name; the record of those names is space-separated,
/// so an entry with whitespace would split into names clear_atom_mirror must not touch.
void check_mirror_entries(const std::vector<std::string>& entries) {
    for (const std::string& entry : entries) {
        const bool has_space = std::any_of(entry.begin(), entry.end(), [](char c) {
            return std::isspace(static_cast<unsigned char>(c)) != 0;
        });
        if (entry.empty() || has_space || std::string("vallis.") + entry == ANNOTATION_IDS_TAG) {
            throw std::invalid_argument("mirror kind entry '" + entry +
                                        "' is empty, holds whitespace or names " +
                                        ANNOTATION_IDS_TAG);
        }
    }
}

/// The ``vallis.<entry>`` tag names an annotation matches, sorted.
std::vector<std::string> kind_tags_for(const Annotation& annotation,
                                       const std::vector<std::string>& entries) {
    const std::string& kind = annotation.GetKind();
    const std::string kind_and_type = kind + "." + annotation.GetType();
    std::set<std::string> tags;
    for (const std::string& entry : entries) {
        if (entry == kind || entry == kind_and_type) {
            tags.insert("vallis." + entry);
        }
    }
    return {tags.begin(), tags.end()};
}

} // namespace

void set_annotations(OEChem::OEMolBase& mol, const AnnotationSet& set) { set_on(mol, set); }

AnnotationSet get_annotations(const OEChem::OEMolBase& mol) { return get_from(mol); }

void clear_annotations(OEChem::OEMolBase& mol) { mol.DeleteData(ANNOTATIONS_TAG); }

void set_annotations(OEBio::OEDesignUnit& du, const AnnotationSet& set) { set_on(du, set); }

AnnotationSet get_annotations(const OEBio::OEDesignUnit& du) { return get_from(du); }

void clear_annotations(OEBio::OEDesignUnit& du) { du.DeleteData(ANNOTATIONS_TAG); }

void mirror_to_atoms(OEChem::OEMolBase& mol, const AnnotationSet& set,
                     const MirrorOptions& options) {
    check_mirror_entries(options.kinds);
    clear_atom_mirror(mol);
    const Resolution resolution = resolve(set, mol);

    const unsigned ids_tag = OESystem::OEGetTag(ANNOTATION_IDS_TAG);
    std::unordered_map<std::string, std::vector<std::string>> kind_tags_of;
    std::set<std::string> written;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::vector<std::string> ids = resolution.AnnotationsOn(atom->GetIdx());
        if (ids.empty()) {
            continue;
        }
        std::set<std::string> atom_tags;
        for (const std::string& id : ids) {
            auto found = kind_tags_of.find(id);
            if (found == kind_tags_of.end()) {
                found = kind_tags_of.emplace(id, kind_tags_for(set.Get(id), options.kinds)).first;
            }
            atom_tags.insert(found->second.begin(), found->second.end());
        }
        replace_data(*atom, ids_tag, joined(ids));
        written.insert(ANNOTATION_IDS_TAG);
        for (const std::string& name : atom_tags) {
            replace_data(*atom, OESystem::OEGetTag(name), true);
            written.insert(name);
        }
    }
    if (!written.empty()) {
        replace_data(mol, OESystem::OEGetTag(ANNOTATION_MIRROR_TAGS_TAG),
                     joined({written.begin(), written.end()}));
    }
}

void clear_atom_mirror(OEChem::OEMolBase& mol) {
    const unsigned record_tag = OESystem::OEGetTag(ANNOTATION_MIRROR_TAGS_TAG);
    std::set<unsigned> tags = {OESystem::OEGetTag(ANNOTATION_IDS_TAG)};
    bool present = false;
    if (const std::string* record = string_data(mol, record_tag, present)) {
        std::istringstream names(*record);
        std::string name;
        while (names >> name) {
            tags.insert(OESystem::OEGetTag(name));
        }
    }
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        for (const unsigned tag : tags) {
            atom->DeleteData(tag);
        }
    }
    mol.DeleteData(record_tag);
}

} // namespace Vallis::MolAnnotation
