"""Measure what up-enumeration costs in records, pairs and build time.

Run it once against a build made from the last commit before up-enumeration
emits anything and once against the current tree, then diff the two JSON
files. The script has no notion of "before" itself, so it runs unchanged
against either build.

Uses the SureChEMBL corpus at one of the staged benchmark's own sizes so the
result is comparable with committed benchmark records. The proprietary corpus
is never used for a committed measurement. Pass ``--corpus`` to both runs so
they read the same file, and pass it as an **absolute** path: the corpus cache
is per-tree, so a relative path run inside a worktree resolves to that
worktree's own cache and generates a second corpus.

Run::

    python -m benchmarks.mmpa.measure_upenumeration_inflation --size 3000 \\
        --corpus /abs/path/to/vallis-chem/benchmarks/mmpa/.corpus/n3000.smi \\
        --json "$TMPDIR/after.json"
"""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
from collections import Counter
from pathlib import Path

from openeye import oechem

from benchmarks.mmpa.corpus import ensure_corpus
from benchmarks.mmpa.rdkit_compare import _import_worktree_package
from benchmarks.mmpa.stage_benchmark import oemmpa_stages, read_smiles


def _build_fingerprint(mmpa) -> dict[str, str]:
    """Identify which checkout's build this run actually loaded.

    :param mmpa: The imported ``vallis.chem.mmpa`` package.
    :returns: Package path, extension path, and the extension's sha256.
    """
    package = Path(mmpa.__file__).resolve()
    extension_file = importlib.import_module("vallis.chem._mmpa_ext").__file__
    assert extension_file is not None  # an extension module is always loaded from a file
    extension = Path(extension_file).resolve()
    return {
        "package": str(package),
        "extension": str(extension),
        "extension_sha256": hashlib.sha256(extension.read_bytes()).hexdigest(),
    }


def _label_names(wrapper) -> dict[int, str]:
    """Map EnumerationLabel integer values to their canonical names.

    SWIG flattens ``enum class`` into class attributes on ``Fragmentation``:
    ``EnumerationLabel_NONE``, ``EnumerationLabel_CONSTANT_UP`` and
    ``EnumerationLabel_VARIABLE_UP``. They are returned from getters as plain
    ``int``, so a label cannot be decoded with ``str()``; it has to be matched
    by value.

    :param wrapper: The ``vallis.chem._mmpa`` SWIG wrapper module.
    :returns: Integer value to short label name.
    :raises SystemExit: If the discovered names are not exactly the three the
        enum declares. A wrong prefix would collapse every record into one
        bucket and still print a plausible-looking inflation ratio.
    """
    names = {}
    for attr, value in vars(wrapper.Fragmentation).items():
        if attr.startswith("EnumerationLabel_") and isinstance(value, int):
            names[value] = attr.removeprefix("EnumerationLabel_")
    expected = {"NONE", "CONSTANT_UP", "VARIABLE_UP"}
    if set(names.values()) != expected:
        raise SystemExit(
            f"expected EnumerationLabel constants {sorted(expected)}, "
            f"found {sorted(names.values())}")
    return names


def _label_counts(wrapper, corpus: Path) -> dict[str, int]:
    """Count fragmentation records by enumeration label.

    :param wrapper: The ``vallis.chem._mmpa`` SWIG wrapper module, whose
        ``Fragmenter`` is not part of the public ``vallis.chem.mmpa`` API.
    :param corpus: SMILES file to fragment.
    :returns: Label name to record count. On a build predating up-enumeration
        every record lands under ``"unlabelled"``, which is exactly the
        baseline count the comparison needs.
    """
    fragmenter = wrapper.Fragmenter()
    labels: Counter[str] = Counter()
    # Resolved on first use, not up front: on a build predating up-enumeration
    # the enum does not exist and looking for it would abort a legitimate
    # baseline run.
    names: dict[int, str] | None = None
    # read_smiles yields (smiles, id) tuples (benchmarks/rdkit_compare.py)
    for index, (smiles, _title) in enumerate(read_smiles(corpus), start=1):
        mol = oechem.OEGraphMol()
        if not oechem.OESmilesToMol(mol, smiles):
            # The corpus has a few structures OEChem cannot parse; the staged
            # benchmark skips them too. Anything else propagates: a
            # FragmentationError here is a real finding, not noise to swallow.
            labels["unparseable"] += 1
            continue
        for fragmentation in fragmenter.fragment(index, mol):
            getter = getattr(fragmentation, "get_enumeration_label", None)
            if getter is None:
                labels["unlabelled"] += 1
                continue
            if names is None:
                names = _label_names(wrapper)
            value = getter()
            if value not in names:
                raise SystemExit(f"GetEnumerationLabel returned {value!r}, not in {names}")
            labels[names[value]] += 1
    return dict(labels)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--size", type=int, default=3000,
        help="corpus size; use one of the staged benchmark's DEFAULT_SIZES")
    parser.add_argument(
        "--corpus", type=Path, default=None,
        help="explicit corpus file; both halves of a before/after comparison must "
             "pass the same absolute path, because the corpus cache is per-tree")
    parser.add_argument("--json", type=Path, required=True, help="where to write the result")
    args = parser.parse_args()

    if args.corpus and not args.corpus.is_absolute():
        parser.error("--corpus must be an absolute path")
    corpus = args.corpus.resolve() if args.corpus else ensure_corpus(args.size)
    # One import for the whole run. oemmpa_stages() calls the same helper
    # internally and gets the module from sys.modules, so both halves of the
    # result describe one build.
    mmpa = _import_worktree_package()
    result = {
        "size": args.size,
        "corpus": str(corpus),
        "build": _build_fingerprint(mmpa),
        "labels": _label_counts(importlib.import_module("vallis.chem._mmpa"), corpus),
        "stages": oemmpa_stages(corpus, threads=1),
    }
    args.json.write_text(json.dumps(result, indent=2, sort_keys=True), encoding="utf-8")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
