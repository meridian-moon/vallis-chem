#pragma once

/// \file maestro_design_unit_reader.h
/// \brief Reads OpenEye design units from Maestro files (.mae, .mae.gz, .maegz).

#include <memory>
#include <string>

#include <oebio.h>
#include <oechem.h>

#include "vallis/chem/io/maestro/config.h"

namespace vallis::chem::io {

/// Reads each CT block of a Maestro file as an OpenEye design unit.
///
/// Each CT block is read as a full molecule, then split into protein, ligand,
/// solvent, and cofactor components using atom predicates. Default classification:
///
/// - **Ligand**: atoms with ``is_ligand_atom`` BoolData (from ``i_psp_ligand_atom``)
/// - **Solvent**: residue name in PDB solvent code set (excludes metals/ions)
/// - **Cofactor**: residue name in PDB cofactor code set (excludes solvent-priority codes)
/// - **Protein**: everything else
///
/// Custom predicates can override any component classification. The reader reads
/// on the calling thread; the config's thread count and conformer test are unused.
///
/// Example::
///
///     MaestroDesignUnitReader reader("prepared.mae");
///     OEBio::OEDesignUnit du;
///     while (reader.Read(du)) {
///         // process du
///     }
class MaestroDesignUnitReader {
public:
    /// Constructs a reader from a filename.
    ///
    /// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz, in any letter case).
    /// :param config: Reader configuration for tag format and perception.
    /// :raises io::FileError: If the file cannot be opened.
    explicit MaestroDesignUnitReader(const std::string& filename,
                                     maestro::ReaderConfig config = {});

    /// Constructs a reader from an OpenEye input stream, which must outlive the reader.
    ///
    /// :param ifs: An open OpenEye input file stream.
    /// :param config: Reader configuration for tag format and perception.
    /// :raises io::FileError: If the stream is not open.
    explicit MaestroDesignUnitReader(OEPlatform::oeifstream& ifs,
                                     maestro::ReaderConfig config = {});

    /// Reads the next CT block as a design unit.
    ///
    /// :param du: OEDesignUnit to populate.
    /// :returns: True if a design unit was read, false at end of file.
    /// :raises io::FormatError: If the CT block is malformed or cannot be converted.
    bool Read(OEBio::OEDesignUnit& du);

    /// Overrides the default ligand atom predicate.
    ///
    /// :param pred: Unary atom predicate that returns true for ligand atoms; copied.
    void SetLigandPredicate(const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>& pred);

    /// Overrides the default solvent atom predicate.
    ///
    /// :param pred: Unary atom predicate that returns true for solvent atoms; copied.
    void SetSolventPredicate(const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>& pred);

    /// Overrides the default cofactor atom predicate.
    ///
    /// :param pred: Unary atom predicate that returns true for cofactor atoms; copied.
    void SetCofactorPredicate(const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>& pred);

    /// :returns: The perception bitmask in use.
    [[nodiscard]] maestro::Perception GetPerception() const;

    /// :returns: The tag format bitmask in use.
    [[nodiscard]] maestro::Tag GetTagFormat() const;

    /// :returns: The configuration the reader was given.
    [[nodiscard]] maestro::ReaderConfig GetConfig() const;

    ~MaestroDesignUnitReader();
    MaestroDesignUnitReader(const MaestroDesignUnitReader&) = delete;
    MaestroDesignUnitReader& operator=(const MaestroDesignUnitReader&) = delete;
    MaestroDesignUnitReader(MaestroDesignUnitReader&&) noexcept;
    MaestroDesignUnitReader& operator=(MaestroDesignUnitReader&&) noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> pimpl_;
};

/// Creates a design unit reader from a filename.
///
/// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz).
/// :param config: Reader configuration for tag format and perception.
/// :returns: A reader positioned at the first CT block.
/// :raises io::FileError: If the file cannot be opened.
MaestroDesignUnitReader read_maestro_design_unit(const std::string& filename,
                                                 maestro::ReaderConfig config = {});

/// Creates a design unit reader from an OpenEye input stream, which must outlive it.
///
/// :param ifs: An open OpenEye input file stream.
/// :param config: Reader configuration for tag format and perception.
/// :returns: A reader positioned at the first CT block.
/// :raises io::FileError: If the stream is not open.
MaestroDesignUnitReader read_maestro_design_unit(OEPlatform::oeifstream& ifs,
                                                 maestro::ReaderConfig config = {});

/// Reads the first CT block of a file as a design unit.
///
/// :param filename: Path to a Maestro file (.mae, .mae.gz or .maegz).
/// :param du: OEDesignUnit to populate.
/// :param config: Reader configuration for tag format and perception.
/// :returns: True if a design unit was read, false if the file holds no CT block.
/// :raises io::FileError: If the file cannot be opened.
/// :raises io::FormatError: If the CT block is malformed or cannot be converted.
bool read_maestro_design_unit(const std::string& filename, OEBio::OEDesignUnit& du,
                              maestro::ReaderConfig config = {});

/// Reads the first CT block from an OpenEye input stream's position as a design unit.
///
/// :param ifs: An open OpenEye input file stream.
/// :param du: OEDesignUnit to populate.
/// :param config: Reader configuration for tag format and perception.
/// :returns: True if a design unit was read, false if the stream holds no CT block.
/// :raises io::FileError: If the stream is not open.
/// :raises io::FormatError: If the CT block is malformed or cannot be converted.
bool read_maestro_design_unit(OEPlatform::oeifstream& ifs, OEBio::OEDesignUnit& du,
                              maestro::ReaderConfig config = {});

} // namespace vallis::chem::io
