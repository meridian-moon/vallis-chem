#include "vallis/chem/io/maestro_design_unit_reader.h"

#include <istream>
#include <memory>
#include <string>

#include "converter.h"
#include "ct_reader.h"
#include "mol.h"
#include "residue_classifier.h"
#include "streams.h"
#include "vallis/chem/io/exceptions.h"

namespace vallis::chem::io {

namespace {

using AtomPredicate = OESystem::OEUnaryPredicate<OEChem::OEAtomBase>;
using AtomPredicatePtr = std::unique_ptr<AtomPredicate>;

// --- Default predicates ---

class IsLigandAtom : public AtomPredicate {
public:
    bool operator()(const OEChem::OEAtomBase& atom) const override {
        return atom.GetBoolData("is_ligand_atom");
    }
    [[nodiscard]] AtomPredicate* CreateCopy() const override { return new IsLigandAtom(*this); }
};

class IsSolventAtom : public AtomPredicate {
public:
    bool operator()(const OEChem::OEAtomBase& atom) const override {
        const OEChem::OEResidue res = OEChem::OEAtomGetResidue(&atom);
        return maestro::detail::is_solvent_residue(res.GetName());
    }
    [[nodiscard]] AtomPredicate* CreateCopy() const override { return new IsSolventAtom(*this); }
};

class IsCofactorAtom : public AtomPredicate {
public:
    bool operator()(const OEChem::OEAtomBase& atom) const override {
        const OEChem::OEResidue res = OEChem::OEAtomGetResidue(&atom);
        const std::string name = res.GetName();
        // Cofactor only if NOT already classified as solvent (solvent has priority)
        return maestro::detail::is_cofactor_residue(name) &&
               !maestro::detail::is_solvent_residue(name);
    }
    [[nodiscard]] AtomPredicate* CreateCopy() const override { return new IsCofactorAtom(*this); }
};

AtomPredicatePtr copy_predicate(const AtomPredicate& pred) {
    // CreateCopy is declared on OEUnaryFunction and returns that type.
    return AtomPredicatePtr(static_cast<AtomPredicate*>( // NOLINT(*-static-cast-downcast)
        pred.CreateCopy()));
}

// An unopened oeifstream would otherwise read as an empty file.
std::shared_ptr<std::istream> open_input(OEPlatform::oeifstream& ifs) {
    if (ifs.fd() < 0) {
        throw FileError("io: cannot read Maestro input: the stream is not open");
    }
    return maestro::detail::make_input_stream(ifs);
}

} // namespace

struct MaestroDesignUnitReader::Impl {
    maestro::ReaderConfig config;
    maestro::detail::CtReader reader;
    maestro::detail::Converter converter;
    maestro::detail::Mol maestro_buf;

    AtomPredicatePtr ligand_pred = std::make_unique<IsLigandAtom>();
    AtomPredicatePtr solvent_pred = std::make_unique<IsSolventAtom>();
    AtomPredicatePtr cofactor_pred = std::make_unique<IsCofactorAtom>();

    Impl(const std::string& filename, const maestro::ReaderConfig& cfg)
        : config(cfg), reader(filename), converter(cfg.GetTags(), cfg.GetPerception()) {}

    Impl(OEPlatform::oeifstream& ifs, const maestro::ReaderConfig& cfg)
        : config(cfg), reader(open_input(ifs)), converter(cfg.GetTags(), cfg.GetPerception()) {}

    bool Read(OEBio::OEDesignUnit& du) {
        if (!reader.Read(maestro_buf)) return false;

        OEChem::OEGraphMol full_mol;
        converter.ConvertToOE(full_mol, maestro_buf);

        // Build the protein predicate: NOT(ligand OR solvent OR cofactor)
        const OESystem::OEOr<OEChem::OEAtomBase> non_protein(*ligand_pred, *solvent_pred);
        const OESystem::OEOr<OEChem::OEAtomBase> any_component(non_protein, *cofactor_pred);
        const OESystem::OENot<OEChem::OEAtomBase> protein_pred(any_component);

        // Split into components
        OEChem::OEGraphMol protein;
        OEChem::OEGraphMol ligand;
        OEChem::OEGraphMol solvent;
        OEChem::OEGraphMol cofactors;
        OEChem::OESubsetMol(protein, full_mol, protein_pred);
        OEChem::OESubsetMol(ligand, full_mol, *ligand_pred);
        OEChem::OESubsetMol(solvent, full_mol, *solvent_pred);
        OEChem::OESubsetMol(cofactors, full_mol, *cofactor_pred);

        // Preserve title on the protein component
        protein.SetTitle(full_mol.GetTitle());

        du = OEBio::OEDesignUnit(protein, ligand, solvent, cofactors,
                                 OEBio::OEDesignUnitComponents::Protein);
        return true;
    }
};

MaestroDesignUnitReader::MaestroDesignUnitReader(const std::string& filename,
                                                 maestro::ReaderConfig config)
    : pimpl_(std::make_unique<Impl>(filename, config)) {}

MaestroDesignUnitReader::MaestroDesignUnitReader(OEPlatform::oeifstream& ifs,
                                                 maestro::ReaderConfig config)
    : pimpl_(std::make_unique<Impl>(ifs, config)) {}

MaestroDesignUnitReader::~MaestroDesignUnitReader() = default;
MaestroDesignUnitReader::MaestroDesignUnitReader(MaestroDesignUnitReader&&) noexcept = default;
MaestroDesignUnitReader& MaestroDesignUnitReader::operator=(MaestroDesignUnitReader&&) noexcept =
    default;

bool MaestroDesignUnitReader::Read(OEBio::OEDesignUnit& du) { return pimpl_->Read(du); }

void MaestroDesignUnitReader::SetLigandPredicate(const AtomPredicate& pred) {
    pimpl_->ligand_pred = copy_predicate(pred);
}

void MaestroDesignUnitReader::SetSolventPredicate(const AtomPredicate& pred) {
    pimpl_->solvent_pred = copy_predicate(pred);
}

void MaestroDesignUnitReader::SetCofactorPredicate(const AtomPredicate& pred) {
    pimpl_->cofactor_pred = copy_predicate(pred);
}

maestro::Perception MaestroDesignUnitReader::GetPerception() const {
    return pimpl_->converter.GetPerception();
}

maestro::Tag MaestroDesignUnitReader::GetTagFormat() const {
    return pimpl_->converter.GetTagFormat();
}

maestro::ReaderConfig MaestroDesignUnitReader::GetConfig() const { return pimpl_->config; }

MaestroDesignUnitReader read_maestro_design_unit(const std::string& filename,
                                                 maestro::ReaderConfig config) {
    return MaestroDesignUnitReader(filename, config);
}

MaestroDesignUnitReader read_maestro_design_unit(OEPlatform::oeifstream& ifs,
                                                 maestro::ReaderConfig config) {
    return MaestroDesignUnitReader(ifs, config);
}

bool read_maestro_design_unit(const std::string& filename, OEBio::OEDesignUnit& du,
                              maestro::ReaderConfig config) {
    MaestroDesignUnitReader reader(filename, config);
    return reader.Read(du);
}

bool read_maestro_design_unit(OEPlatform::oeifstream& ifs, OEBio::OEDesignUnit& du,
                              maestro::ReaderConfig config) {
    MaestroDesignUnitReader reader(ifs, config);
    return reader.Read(du);
}

} // namespace vallis::chem::io
