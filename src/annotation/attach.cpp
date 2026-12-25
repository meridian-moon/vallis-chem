#include "vallis/chem/annotation/attach.h"

#include "vallis/chem/annotation/annotation.h"
#include "vallis/chem/annotation/json.h"
#include "vallis/chem/annotation/resolve.h"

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

namespace vallis::chem::annotation {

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

/// True when ``tag`` holds data and every value under it has ``type``.
bool holds_only(const OESystem::OEBase& obj, unsigned tag, const void* type) {
    bool any = false;
    for (OESystem::OEIter<OESystem::OEBaseData> data = obj.GetDataIter(tag); data; ++data) {
        if (data->GetDataType() != type) {
            return false;
        }
        any = true;
    }
    return any;
}

/// Replace whatever ``tag`` holds with ``value``.
///
/// OEBase::SetData refuses to overwrite data of another type, so such data goes first. Data of
/// the same type is overwritten in place, so a failing SetData cannot lose it.
template <typename T>
void replace_data(OESystem::OEBase& obj, unsigned tag, const T& value) {
    if (obj.HasData(tag) && !holds_only(obj, tag, OESystem::OEGetDataType<T>())) {
        obj.DeleteData(tag);
    }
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

bool has_whitespace(const std::string& text) {
    return std::any_of(text.begin(), text.end(),
                       [](char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; });
}

/// True for ``<kind>`` or ``<kind>.<type>`` with a non-empty kind and type and no whitespace.
///
/// The same rule decides which entries mirror_to_atoms accepts and which recorded tags
/// clear_atom_mirror acts on, so the clear can remove everything the mirror wrote and nothing
/// a hand-edited record names outside that form.
bool is_mirror_entry(const std::string& entry) {
    if (entry.empty() || has_whitespace(entry)) {
        return false;
    }
    const std::string::size_type dot = entry.find('.');
    return dot == std::string::npos || (dot > 0 && dot + 1 < entry.size());
}

/// Every mirror entry becomes one atom tag name; the record of those names is space-separated,
/// so an entry with whitespace would split into names clear_atom_mirror must not touch.
void check_mirror_entries(const std::vector<std::string>& entries) {
    for (const std::string& entry : entries) {
        if (!is_mirror_entry(entry) || std::string("vallis.") + entry == ANNOTATION_IDS_TAG) {
            throw std::invalid_argument("mirror kind entry '" + entry +
                                        "' is not <kind> or <kind>.<type> without whitespace, "
                                        "or names " +
                                        ANNOTATION_IDS_TAG);
        }
    }
}

/// ANNOTATION_IDS_TAG joins ids with spaces, so an id holding whitespace would read back as
/// several ids.
void check_mirror_ids(const AnnotationSet& set) {
    for (const Annotation& annotation : detail::AnnotationSetAccess::Annotations(set)) {
        if (has_whitespace(annotation.GetId())) {
            throw std::invalid_argument("annotation id '" + annotation.GetId() +
                                        "' contains whitespace and cannot be mirrored");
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
    check_mirror_ids(set);
    clear_atom_mirror(mol);
    const Resolution resolution = resolve(set, mol);

    // Plan every write before making any, so the record can name each tag that may be present
    // before the first atom changes; a failure part way then leaves a record clear can use. No
    // test covers that order, since making a write fail would need a hook here only for it.
    struct AtomWrite {
        OEChem::OEAtomBase* atom;
        std::string ids;
        std::set<std::string> tags;
    };
    std::vector<AtomWrite> writes;
    std::unordered_map<std::string, std::vector<std::string>> kind_tags_of;
    std::set<std::string> written;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::vector<std::string> ids = resolution.AnnotationsOn(atom->GetIdx());
        if (ids.empty()) {
            continue;
        }
        AtomWrite write{&*atom, joined(ids), {}};
        for (const std::string& id : ids) {
            auto found = kind_tags_of.find(id);
            if (found == kind_tags_of.end()) {
                found = kind_tags_of.emplace(id, kind_tags_for(set.Get(id), options.kinds)).first;
            }
            write.tags.insert(found->second.begin(), found->second.end());
        }
        written.insert(ANNOTATION_IDS_TAG);
        written.insert(write.tags.begin(), write.tags.end());
        writes.push_back(std::move(write));
    }
    if (writes.empty()) {
        return;
    }

    replace_data(mol, OESystem::OEGetTag(ANNOTATION_MIRROR_TAGS_TAG),
                 joined({written.begin(), written.end()}));
    const unsigned ids_tag = OESystem::OEGetTag(ANNOTATION_IDS_TAG);
    for (const AtomWrite& write : writes) {
        replace_data(*write.atom, ids_tag, write.ids);
        for (const std::string& name : write.tags) {
            replace_data(*write.atom, OESystem::OEGetTag(name), true);
        }
    }
}

void clear_atom_mirror(OEChem::OEMolBase& mol) {
    const unsigned record_tag = OESystem::OEGetTag(ANNOTATION_MIRROR_TAGS_TAG);
    const unsigned ids_tag = OESystem::OEGetTag(ANNOTATION_IDS_TAG);
    const std::string prefix = "vallis.";
    // The record is read from files, so it only selects among names the mirror could have
    // written; anything else it names is left alone.
    std::set<unsigned> kind_tags;
    bool present = false;
    if (const std::string* record = string_data(mol, record_tag, present)) {
        std::istringstream names(*record);
        std::string name;
        while (names >> name) {
            if (name != ANNOTATION_IDS_TAG && name.starts_with(prefix) &&
                is_mirror_entry(name.substr(prefix.size()))) {
                kind_tags.insert(OESystem::OEGetTag(name));
            }
        }
    }
    const void* string_type = OESystem::OEGetDataType<std::string>();
    const void* bool_type = OESystem::OEGetDataType<bool>();
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        // The mirror writes kind tags only on atoms it also gives the ids string, so an atom
        // without it keeps a same-named flag that came from elsewhere.
        if (!holds_only(*atom, ids_tag, string_type)) {
            continue;
        }
        atom->DeleteData(ids_tag);
        for (const unsigned tag : kind_tags) {
            if (holds_only(*atom, tag, bool_type)) {
                atom->DeleteData(tag);
            }
        }
    }
    mol.DeleteData(record_tag);
}

} // namespace vallis::chem::annotation
