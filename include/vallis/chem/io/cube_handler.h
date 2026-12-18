#pragma once

/// \file cube_handler.h
/// \brief Built-in Gaussian CUBE format handler.

#include <any>
#include <memory>
#include <string>
#include <vector>

#include <oechem.h>
#include <oegrid.h>

#include "vallis/chem/io/format_handler.h"

namespace vallis::chem::io::builtin {

/// \brief Source that reads Gaussian CUBE files (molecule + N scalar grids).
class CubeSource : public Source {
public:
    explicit CubeSource(const std::string& path);

    bool Next(OEChem::OEGraphMol& mol) override;
    bool Next(OEChem::OEMolBase& mol, const std::vector<OESystem::OEScalarGrid*>& grids,
              int* num_grids = nullptr) override;
    bool Next(OEChem::OEMolBase& mol, std::vector<OESystem::OEScalarGrid>& grids) override;

private:
    /// Reads one CUBE record from the file into mol + owned grids.
    /// Returns false if the stream is exhausted (already consumed the single record).
    bool ReadRecord(OEChem::OEMolBase& mol, std::vector<OESystem::OEScalarGrid>& grids);

    std::string path_;
    bool consumed_ = false; // CUBE holds exactly one record
};

/// \brief Sink that writes Gaussian CUBE files (molecule + N scalar grids).
class CubeSink : public Sink {
public:
    explicit CubeSink(const std::string& path);

    /// Writing a CUBE requires at least one grid; this raises FormatError.
    bool Write(const OEChem::OEMolBase& mol) override;

    bool Write(const OEChem::OEMolBase& mol,
               const std::vector<const OESystem::OEScalarGrid*>& grids) override;

    void Close() override;

private:
    std::string path_;
    bool written_ = false; // CUBE holds exactly one record; reject a second write
};

/// \brief FormatHandler for Gaussian CUBE files.
class CubeHandler : public FormatHandler {
public:
    FormatInfo Info() const override;
    std::unique_ptr<Source> MakeReader(const std::string& path,
                                       const std::any& config) const override;
    std::unique_ptr<Sink> MakeWriter(const std::string& path,
                                     const std::any& config) const override;
};

} // namespace vallis::chem::io::builtin
