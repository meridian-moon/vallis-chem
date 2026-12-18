/// \file bench_pipeline.cpp
/// \brief Benchmark io pipeline vs hand-written OEChem loop.

#include <benchmark/benchmark.h>

#include "vallis/chem/io.h"

#include <oechem.h>

#include <cstdlib>
#include <filesystem>
#include <string>

namespace vallis::chem::io { void oeio_force_link_oechem_handler(); }
static struct _BenchForceLink {
    _BenchForceLink() { vallis::chem::io::oeio_force_link_oechem_handler(); }
} _bench_force_link;

static std::string get_bench_file() {
    const char* path = std::getenv("VALLIS_IO_BENCH_FILE");
    return path ? path : "";
}

static void BM_OeioPipeline(benchmark::State& state) {
    std::string in_path = get_bench_file();
    if (in_path.empty()) {
        state.SkipWithError("VALLIS_IO_BENCH_FILE not set");
        return;
    }
    auto tmp = std::filesystem::temp_directory_path() / "oeio_bench_pipeline.sdf";
    std::string out_path = tmp.string();

    for (auto _ : state) {
        vallis::chem::io::transform(
            vallis::chem::io::filter(vallis::chem::io::read(in_path), [](const OEChem::OEMolBase& mol) {
                return mol.NumAtoms() > 3;
            }),
            [](OEChem::OEMolBase& mol) {
                mol.SetTitle("processed");
            }
        ) | vallis::chem::io::write(out_path);
    }
    std::filesystem::remove(tmp);
}
BENCHMARK(BM_OeioPipeline)->Unit(benchmark::kMillisecond);

static void BM_RawOEChemPipeline(benchmark::State& state) {
    std::string in_path = get_bench_file();
    if (in_path.empty()) {
        state.SkipWithError("VALLIS_IO_BENCH_FILE not set");
        return;
    }
    auto tmp = std::filesystem::temp_directory_path() / "oeio_bench_raw_pipeline.sdf";
    std::string out_path = tmp.string();

    for (auto _ : state) {
        OEChem::oemolistream ifs;
        ifs.open(in_path);
        OEChem::oemolostream ofs;
        ofs.open(out_path);
        OEChem::OEGraphMol mol;
        while (OEChem::OEReadMolecule(ifs, mol)) {
            if (mol.NumAtoms() > 3) {
                mol.SetTitle("processed");
                OEChem::OEWriteMolecule(ofs, mol);
            }
        }
        ofs.close();
    }
    std::filesystem::remove(tmp);
}
BENCHMARK(BM_RawOEChemPipeline)->Unit(benchmark::kMillisecond);
