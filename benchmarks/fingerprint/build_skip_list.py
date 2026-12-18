"""Build the RDKit descriptor skip list for the descriptor distance benchmarks.

Run it with oefp's own interpreter::

    <oefp-venv>/bin/python benchmarks/fingerprint/build_skip_list.py \
        --sdf <path> --out benchmarks/fingerprint/descriptor_skip.tsv

Every one of the first ``--records`` molecules is computed on its own with the
RDKit descriptor source, in a worker process that is killed when one molecule
exceeds ``--timeout`` seconds. The molecules that time out are written, with
their ChEMBL IDs, to the output file; ``oefp_baseline.py --skip-records`` reads
that file. Several workers run at once, which only shifts timings near the
limit; the list is recorded, so it is not recomputed for later comparisons.
"""

import argparse
import multiprocessing as mp
import queue
import threading
import time
from multiprocessing.connection import Connection


def worker(sdf: str, records: int, conn: Connection) -> None:
    """Serve single-molecule RDKit descriptor requests until killed.

    :param sdf: SDF file to read.
    :param records: Number of leading records to load.
    :param conn: Pipe; receives record indices, replies with the elapsed seconds.
    """
    import oefp  # type: ignore[import-not-found, unused-ignore]
    from openeye import oechem

    mols: list[oechem.OEGraphMol] = []
    ifs = oechem.oemolistream(sdf)
    mol = oechem.OEGraphMol()
    while len(mols) < records and oechem.OEReadMolecule(ifs, mol):
        mols.append(oechem.OEGraphMol(mol))
    calc = oefp.DescriptorCalculator([oefp.RDKitDescriptorSource()])
    conn.send([m.GetTitle() for m in mols])
    while True:
        index = conn.recv()
        start = time.perf_counter()
        status = "ok"
        try:
            calc.calculate_batch([mols[index]])
        except Exception as exc:  # noqa: BLE001 - any failure counts as a skip
            status = f"error: {str(exc)[:60]}".replace("\t", " ")
        conn.send((time.perf_counter() - start, status))


def spawn(sdf: str, records: int) -> tuple[mp.Process, Connection, list[str]]:
    """Start a worker and wait for its record titles."""
    parent, child = mp.Pipe()
    proc = mp.Process(target=worker, args=(sdf, records, child), daemon=True)
    proc.start()
    return proc, parent, parent.recv()


def main() -> None:
    """Time every molecule and write the skipped ones."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdf", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--records", type=int, default=10000)
    parser.add_argument("--timeout", type=float, default=30.0, help="seconds per molecule")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    todo: queue.Queue[int] = queue.Queue()
    for i in range(args.records):
        todo.put(i)
    skipped: dict[int, tuple[str, float, str]] = {}
    lock = threading.Lock()
    done = [0]
    t0 = time.perf_counter()

    def run() -> None:
        proc, conn, titles = spawn(args.sdf, args.records)
        while True:
            try:
                index = todo.get_nowait()
            except queue.Empty:
                break
            conn.send(index)
            if conn.poll(args.timeout):
                seconds, status = conn.recv()
            else:
                seconds, status = args.timeout, "timeout"
                proc.kill()
                proc.join()
                proc, conn, titles = spawn(args.sdf, args.records)
            with lock:
                done[0] += 1
                if status != "ok":
                    skipped[index] = (titles[index], seconds, status)
                if done[0] % 500 == 0:
                    print(f"{done[0]} done, {len(skipped)} skipped, "
                          f"{time.perf_counter() - t0:.0f} s", flush=True)
        proc.kill()

    threads = [threading.Thread(target=run) for _ in range(args.workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    elapsed = time.perf_counter() - t0

    with open(args.out, "w") as f:
        f.write(f"# RDKit descriptor skip list: first {args.records} records of {args.sdf}\n")
        f.write(f"# per-molecule timeout {args.timeout:g} s, {args.workers} workers, "
                f"build took {elapsed:.0f} s\n")
        f.write("# index (0-based record)\tchembl_id\n")
        for index in sorted(skipped):
            f.write(f"{index}\t{skipped[index][0]}\n")
    print(f"skipped {len(skipped)} of {args.records}; build took {elapsed:.0f} s")


if __name__ == "__main__":
    main()
