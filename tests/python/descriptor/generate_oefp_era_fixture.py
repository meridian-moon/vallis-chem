"""Generate ``tests/data/descriptor/oefp-0.3-descriptors.arrow`` with oefp 0.3.0.

The file is an Arrow IPC file of the kind oefp wrote before vallis-chem
absorbed it: a schema-backed descriptor batch converted with oefp's own
``DescriptorBatch.to_arrow`` and carrying oefp's metadata keys
(``oefp.python_descriptor_schema``, ``oefp.row_ids_json``), not vallis-chem's
``vallis.*`` keys. vallis-chem must read it as a plain table but refuse it as a
descriptor batch.

It runs against oefp at commit ``df00397`` (version 0.3.0), not against
vallis-chem. The committed fixture was produced like this::

    git -C <oefp> archive df00397 | tar -x -C <scratch>/oefp-df00397
    cd <scratch>/oefp-df00397
    uv venv --python 3.12 .venv
    uv pip install --python .venv/bin/python \\
        --extra-index-url https://pypi.anaconda.org/openeye/simple \\
        --index-strategy unsafe-best-match \\
        openeye-toolkits==2026.1.0 numpy "pyarrow>=25,<26" \\
        "scikit-build-core>=0.8" "swig>=4.4.1"
    # CMakeUserPresets.json: preset "local" inheriting "debug" with
    # OPENEYE_ROOT, Python3_EXECUTABLE=.venv/bin/python and SWIG_EXECUTABLE.
    cmake --preset local && cmake --build --preset local -j 8
    uv pip install --python .venv/bin/python --no-deps \\
        --config-settings editable_mode=compat -e python/
    .venv/bin/python -I <vallis-chem>/tests/python/descriptor/generate_oefp_era_fixture.py \\
        <vallis-chem>/tests/data/descriptor/oefp-0.3-descriptors.arrow
"""

from __future__ import annotations

import argparse
from pathlib import Path

# Two sources, so the merged schema spans more than one provider.
PROPERTY_NAMES = ("MolecularWeight", "HeavyAtomCount", "XLogP")
MORDRED_NAMES = ("ABC", "nAcid", "nBase")

MOLECULES = (
    ("CCO", "ethanol"),
    ("c1ccccc1O", "phenol"),
    ("CC(=O)O", "acetic acid"),
    ("CN", "methylamine"),
)


def main() -> None:
    """Write the oefp-era descriptor fixture to the path given on the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path, help="Destination .arrow file.")
    args = parser.parse_args()

    import oefp
    import pyarrow as pa
    from openeye import oechem

    if oefp.__version__ != "0.3.0":
        raise SystemExit(f"expected oefp 0.3.0, found {oefp.__version__}")

    molecules = []
    for smiles, title in MOLECULES:
        mol = oechem.OEGraphMol()
        if not oechem.OESmilesToMol(mol, smiles):
            raise SystemExit(f"cannot parse {smiles!r}")
        mol.SetTitle(title)
        molecules.append(mol)

    calculator = oefp.DescriptorCalculator(
        [
            (oefp.OpenEyePropertyDescriptorSource(), PROPERTY_NAMES),
            (oefp.MordredDescriptorSource(), MORDRED_NAMES),
        ]
    )
    table = calculator.calculate_batch(molecules).to_arrow()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with pa.OSFile(str(args.output), "wb") as sink, pa.ipc.new_file(sink, table.schema) as writer:
        writer.write_table(table)
    print(f"wrote {table.num_rows} rows x {table.num_columns} columns to {args.output}")


if __name__ == "__main__":
    main()
