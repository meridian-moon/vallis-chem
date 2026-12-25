#pragma once

/// \file converter.h
/// \brief Conversion between Mol and OpenEye molecules (not installed).

#include <oechem.h>

#include <string>
#include <vector>

#include "mol.h"
#include "vallis/chem/io/maestro/config.h"
#include "vallis/chem/io/maestro/tag_converter.h"

namespace vallis::chem::io::maestro::detail {

/// Converts between Mol IR and OpenEye OEMolBase.
///
/// The two directions have distinct method names rather than overloads of a
/// single Convert. The write overload (Mol, OEMolBase) would otherwise be
/// indistinguishable from a read call written with the arguments transposed, and
/// SWIG's pointer-based overload resolution would silently bind such a call to
/// the wrong direction. Argument order follows OpenEye convention: (dst, src).
class Converter {
public:
    Converter();
    /// :param tags: Tag format for data read from or written to Maestro keys.
    /// :param perception: Perception run on molecules read from Maestro.
    /// :param default_owner: Owner the write direction gives a data tag that has none.
    explicit Converter(Tag tags, Perception perception = PERCEPTION_ALL,
                       std::string default_owner = "user");

    /// Read direction: Mol -> OEMolBase.
    ///
    /// :raises io::FormatError: If a bond names an atom index outside the atom block.
    void ConvertToOE(OEChem::OEMolBase& dst, const Mol& src) const;

    /// Write direction: OEMolBase -> Mol (active conformer).
    void ConvertToMaestro(Mol& dst, const OEChem::OEMolBase& src) const;

    /// Write direction: OEMolBase -> vector of Mol (one per conformer).
    ///
    /// If src is a multi-conformer molecule (OEMCMolBase), produces one Mol
    /// per conformer. Otherwise produces a single Mol from the active conformer.
    void ConvertToMaestro(std::vector<Mol>& dst, const OEChem::OEMolBase& src) const;

    void SetTagFormat(Tag tags);
    Tag GetTagFormat() const;
    void SetPerception(Perception perception);
    Perception GetPerception() const;

private:
    void ApplyDataTags(const Mol& maestro_mol, OEChem::OEMolBase& mol) const;
    void RunPerception(OEChem::OEMolBase& mol, int dimension) const;

    TagConverter tag_converter_;
    Perception perception_;
};

} // namespace vallis::chem::io::maestro::detail
