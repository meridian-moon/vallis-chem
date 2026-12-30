#include "vallis/chem/detail/record_producer.h"

#include "vallis/chem/io/mol_range.h"
#include "vallis/chem/io/read_status.h"

#include <oechem.h>

#include <memory>
#include <utility>

namespace vallis::chem::detail {

RecordProducer::~RecordProducer() = default;

ReaderProducer::ReaderProducer(io::Reader& reader) : reader_(&reader) {}

bool ReaderProducer::Next(ProducedRecord& out) {
    // The multi-conformer molecule an OEMol wraps, as Reader iteration yields: the
    // reader's dispatch then reads a multi-conformer record the way the rest of io does.
    // OEMol itself is a handle, not an OEMolBase, so it cannot be held as one.
    std::unique_ptr<OEChem::OEMolBase> mol(OEChem::OENewMCMolBase());
    io::ReadResult result = reader_->TryReadInto(*mol);
    switch (result.status) {
        case io::ReadStatus::END_OF_STREAM:
            return false;
        case io::ReadStatus::OK:
            out.record_index = reader_->RecordIndex();
            out.title = mol->GetTitle();
            out.mol = std::move(mol);
            out.error.clear();
            out.ends_input = false;
            return true;
        case io::ReadStatus::RECORD_ERROR:
            out.record_index = reader_->RecordIndex();
            out.title.clear();
            out.mol.reset();
            out.error = std::move(result.message);
            // The flag describes this record: whether the source got past it to the next
            // record boundary, not merely whether the format can ever do so.
            out.ends_input = !result.resynchronized;
            return true;
    }
    return false;
}

} // namespace vallis::chem::detail
