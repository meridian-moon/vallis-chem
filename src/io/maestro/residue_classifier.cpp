#include "residue_classifier.h"

#include <string>
#include <unordered_set>

namespace vallis::chem::io::maestro::detail {

namespace {

bool needs_trim(const std::string& s) {
    return !s.empty() && (s.front() <= ' ' || s.back() <= ' ');
}

std::string strip_whitespace(const std::string& s) {
    auto start = s.find_first_not_of(" \t\n\r");
    if (start == std::string::npos) return "";
    auto end = s.find_last_not_of(" \t\n\r");
    return s.substr(start, end - start + 1);
}

} // namespace

const std::unordered_set<std::string>& solvent_codes() {
    // From data/pdb_solvent_codes.txt
    // Includes: WATER, ORGANIC SOLVENTS, CRYOPROTECTANTS & POLYOLS,
    //           BUFFER MOLECULES, DETERGENTS & ADDITIVES
    // Excludes: COMMON ANIONS, COMMON CATIONS (metals/ions stay in protein)
    static const std::unordered_set<std::string> codes = {
        // WATER
        "HOH",
        "DOD",
        // ORGANIC SOLVENTS
        "MOH",
        "EOH",
        "IPA",
        "1BO",
        "TBU",
        "SBT",
        "ACE",
        "ACN",
        "CCN",
        "DMS",
        "DMF",
        "THF",
        "DOX",
        "DIO",
        "BEN",
        "TOL",
        "CXE",
        "12P",
        "TCE",
        "MRD",
        // CRYOPROTECTANTS & POLYOLS
        "GOL",
        "EDO",
        "MPD",
        "PGE",
        "PEG",
        "PG4",
        "PGO",
        "P6G",
        "1PE",
        "2PE",
        "P33",
        "PG0",
        "15P",
        "XPE",
        "PDO",
        "PIG",
        "BU1",
        "BU2",
        "BU3",
        // BUFFER MOLECULES
        "TRS",
        "MES",
        "EPE",
        "TAR",
        "IMD",
        "CAC",
        "POP",
        "MPO",
        "ADA",
        "BIC",
        "NHE",
        "BTB",
        "B3P",
        // DETERGENTS & ADDITIVES
        "BME",
        "DTT",
        "SDS",
        "LDA",
        "BOG",
        "OLC",
        "PLM",
        "MYR",
        "LMT",
        "C8E",
        "UNX",
        "UNL",
    };
    return codes;
}

const std::unordered_set<std::string>& cofactor_codes() {
    // From data/pdb_cofactor_codes.txt
    static const std::unordered_set<std::string> codes = {
        // NUCLEOTIDE COFACTORS
        "NAD",
        "NAI",
        "NAP",
        "NDP",
        "FAD",
        "FMN",
        "ATP",
        "ADP",
        "AMP",
        "GTP",
        "GDP",
        "GMP",
        "CTP",
        "CDP",
        "CMP",
        "UTP",
        "UDP",
        "UMP",
        "TTP",
        "ANP",
        "ACP",
        "AGS",
        "GNP",
        "GSP",
        "ADN",
        // COENZYMES & VITAMIN-DERIVED COFACTORS
        "COA",
        "ACO",
        "SAM",
        "SAH",
        "PLP",
        "PMP",
        "TPP",
        "THM",
        "BTN",
        "H4B",
        "THG",
        "FOL",
        "MTX",
        "ASC",
        "RBF",
        "NCN",
        "NCA",
        "UQ",
        "MQ7",
        "PHQ",
        "RET",
        "REA",
        // HEME & PORPHYRINS
        "HEM",
        "HEC",
        "HEA",
        "HEB",
        "BCL",
        "CLA",
        "CLB",
        "BPH",
        "PHO",
        "SRM",
        // IRON-SULFUR CLUSTER LIGANDS
        "SF4",
        "FES",
        "F3S",
        // SUGAR NUCLEOTIDES & SUGAR COFACTORS
        // (UDP already listed above)
        "A2G",
        "NAG",
        "BMA",
        "MAN",
        "GAL",
        "GLC",
        "FUC",
        "SIA",
        "BGC",
        // LIPID COFACTORS
        "LPX",
        "CDL",
        "PLC",
        "PE",
        "PS",
        // OTHER COMMON COFACTORS & SUBSTRATES
        "GSH",
        "GDS",
        "HEZ",
        "CRO",
        "AKG",
        "OAA",
        "PYR",
        "MAL",
        "FUM",
        "CIT",
        "IPE",
        "FPP",
        "GPP",
    };
    return codes;
}

bool is_solvent_residue(const std::string& resname) {
    if (needs_trim(resname)) return solvent_codes().count(strip_whitespace(resname)) > 0;
    return solvent_codes().count(resname) > 0;
}

bool is_cofactor_residue(const std::string& resname) {
    if (needs_trim(resname)) return cofactor_codes().count(strip_whitespace(resname)) > 0;
    return cofactor_codes().count(resname) > 0;
}

} // namespace vallis::chem::io::maestro::detail
