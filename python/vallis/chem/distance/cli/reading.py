"""Read the molecules of an input file for a distance command."""

from __future__ import annotations

import gzip
import os
import zlib
from collections.abc import Callable, Mapping, Sequence
from typing import Any

import rich_click as click
from openeye import oechem

from vallis.chem import io

__all__ = ["excluded_molecules", "labels_of", "read_molecules", "unread_records"]


def _to_stderr(message: str) -> None:
    click.echo(message, err=True)


def read_molecules(path: str, report: Callable[[str], None] = _to_stderr) -> list[Any]:
    """Read every molecule of a file with :func:`vallis.chem.io.read`.

    Molecules are read as ``OEMol``, so a molecule of a multi-conformer file
    (OEB) keeps every conformer for ``rocs``, ``rmsd`` and ``mcs``; each record
    of an SDF file is a molecule of its own.

    A record OEChem cannot read is skipped and reading goes on. OEChem warns
    about most of them on standard error, but drops some SDF records without a
    word, so for SDF every skipped record is also passed to ``report``, as
    :func:`unread_records` describes it. For another text format, OEChem's
    warnings are all there is.

    An OEB or OEZ file, gzipped or not, is refused when it holds more records
    than molecules were read, or cannot be decompressed: reading can end at a
    damaged record as at the end of the file, so an unknown number of molecules
    would be missing. A pipe is not checked, because it cannot be read twice.
    Nor is damage noticed that hides the lost records from the count too, such
    as a file cut exactly between two records.

    Each molecule's title becomes its label: a title that is not valid UTF-8 is
    escaped, so that every output format can hold it, and an untitled molecule
    is titled ``mol_<index>``, which keeps its place in the file as its label
    when a comparison excludes a molecule before it.

    :param path: A molecule file of a format :mod:`vallis.chem.io` reads.
    :param report: Called with one line for each skipped record of an SDF
        file; prints it to standard error by default.
    :returns: The molecules, in file order.
    :raises ValueError: If the file holds no readable molecule, or is an OEB or
        OEZ file with a damaged record.
    :raises vallis.chem.io.Error: If the file cannot be opened or its format
        is not known.
    """
    molecules = list(io.read(path))
    _refuse_lost_molecules(path, len(molecules))
    for message in unread_records(path, [mol.GetTitle() for mol in molecules]):
        report(message)
    if not molecules:
        raise ValueError(f"{path} holds no molecule")
    for mol, label in zip(molecules, labels_of(molecules), strict=True):
        if mol.GetTitle() != label:
            mol.SetTitle(label)
    return molecules


def _encodable(title: str) -> str:
    """Escape what UTF-8 cannot hold, as health's reports do.

    OEChem hands a title's undecodable bytes to Python as lone surrogates.
    """
    return title.encode("utf-8", "backslashreplace").decode("utf-8")


def labels_of(mols: Sequence[Any]) -> list[str]:
    """Label each molecule by its title, or ``mol_<index>`` when it has none.

    The index counts from 0 within ``mols``, as oepdist's did. Repeated titles
    are kept, so every molecule has its own row. A title that is not valid
    UTF-8 is escaped.

    :param mols: Molecules.
    :returns: One label per molecule.
    """
    return [_encodable(mol.GetTitle()) or f"mol_{index}" for index, mol in enumerate(mols)]


def excluded_molecules(
    params: Mapping[str, Any], inputs: Sequence[tuple[str, Sequence[Any]]]
) -> list[str]:
    """Describe the molecules a comparison left out of a matrix, one line for each.

    :param params: The matrix's parameters, where ``pdist`` records
        ``excluded_items`` and ``cdist`` ``excluded_items_a`` and
        ``excluded_items_b``.
    :param inputs: The path and the molecules of each input, one or two.
    :returns: The lines, each with the file, the molecule's index, its label
        and the recorded reason; empty when nothing was excluded.
    """
    keys = ("excluded_items",) if len(inputs) == 1 else ("excluded_items_a", "excluded_items_b")
    lines = []
    for key, (path, mols) in zip(keys, inputs, strict=True):
        excluded = params.get(key)
        if not excluded:
            continue
        labels = labels_of(mols)
        for index, reason in excluded:
            lines.append(
                f"{path}: molecule {index}, counting from 0 ({labels[index]}), is excluded "
                f"from the matrix: {reason}"
            )
    return lines


def _open_records(path: str, file_format: int) -> Any:
    """Open a file's records without parsing them.

    :param path: A regular file, gzipped if its name ends in ``.gz``.
    :param file_format: The OEChem format of its contents.
    :returns: The ``OEMolDatabase``.
    :raises ValueError: If the file cannot be decompressed or its records not
        be told apart.
    """
    problem = f"{path}: its records could not be counted, so some may be missing"
    # Opened as a stream: given a name, OEMolDatabase believes an index file
    # beside the molecule file, even one left from older contents.
    if path.lower().endswith(".gz"):
        try:
            with gzip.open(path) as handle:
                stream = oechem.oeisstream(handle.read())
        except (OSError, EOFError, zlib.error) as error:
            raise ValueError(f"{problem}: {error}") from None
    else:
        stream = oechem.oeifstream(path)
    database = oechem.OEMolDatabase()
    if not database.Open(stream, file_format):
        raise ValueError(problem)
    return database


def _refuse_lost_molecules(path: str, num_read: int) -> None:
    """Refuse a binary molecule file from which molecules were lost.

    :param path: The file, already read to its end. One of another format, or
        one that is not a regular file, is not checked.
    :param num_read: How many molecules were read from it.
    :raises ValueError: If the file holds more records than that, or they
        cannot be counted.
    """
    file_format = oechem.OEGetFileType(oechem.OEGetFileExtension(path))
    if file_format not in (oechem.OEFormat_OEB, oechem.OEFormat_OEZ) or not os.path.isfile(path):
        return
    database = _open_records(path, file_format)
    count = database.NumMols()
    if num_read >= count or num_read + _num_empty_molecules(database, file_format) >= count:
        return
    raise ValueError(
        f"{path} is damaged: {num_read} molecules were read of its {count} records, because "
        "reading stopped at a damaged record or left it out"
    )


def _num_empty_molecules(database: Any, file_format: int) -> int:
    """Count the records of molecules without atoms, which reading leaves out of a sound file.

    OEChem parses such a record no better than a damaged one, so only the exact
    bytes that OEChem writes for a molecule with that title and nothing else count.
    """
    empty = 0
    for record in range(database.NumMols()):
        if database.GetMolecule(oechem.OEGraphMol(), record):
            continue
        title = database.GetTitle(record)
        # A title that is not valid UTF-8 cannot be set again.
        if _encodable(title) != title:
            continue
        written = (_record_of(mol_type, title, file_format)
                   for mol_type in (oechem.OEGraphMol, oechem.OEMol))
        empty += database.GetMoleculeString(record) in written
    return empty


def _record_of(mol_type: Callable[[], Any], title: str, file_format: int) -> bytes:
    """Return the bytes of a molecule that has a title and no atoms."""
    mol = mol_type()
    mol.SetTitle(title)
    stream = oechem.oemolostream()
    stream.SetFormat(file_format)
    stream.openstring()
    oechem.OEWriteConstMolecule(stream, mol)
    return bytes(stream.GetString())


def unread_records(path: str, titles: Sequence[str]) -> list[str]:
    """Describe the records of an SDF file that reading skipped, one line for each.

    The records are counted with ``OEMolDatabase``, which splits the file at
    its ``$$$$`` lines without parsing it. Reading gives one molecule for each
    record, conformers of one molecule included, because
    :func:`vallis.chem.io.read` joins no records unless given a conformer test.
    So the two counts of a sound file are equal, and only a file with fewer
    molecules than records is parsed again to find which are missing.

    A record that cannot be parsed on its own is missing. When more are missing
    than that (OEChem can lose a sound record after an empty one), the rest are
    found by matching ``titles``, in order, to the records that do parse. Where
    repeated titles leave more than one match, only their number is given.

    :param path: The file, already read to its end.
    :param titles: The titles of the molecules read from it, in order and as
        OEChem gave them.
    :returns: The lines, empty when every record was read, and for a file that
        is not SDF or not a regular file, where nothing is checked.
    """
    extension = oechem.OEGetFileExtension(path)
    # A pipe cannot be read a second time.
    if oechem.OEGetFileType(extension) != oechem.OEFormat_SDF or not os.path.isfile(path):
        return []
    try:
        database = _open_records(path, oechem.OEFormat_SDF)
    except ValueError as error:
        return [str(error)]

    def is_blank(record: int) -> bool:
        text = database.GetMoleculeString(record)
        return not text.replace(b"$$$$", b"").strip()

    count = database.NumMols()
    # Blank lines after the last "$$$$" count as a record. Checked first, so
    # that they alone do not make a sound file be parsed twice.
    sound = count - 1 if count and is_blank(count - 1) else count
    if sound <= len(titles):
        return []

    records = [record for record in range(count) if not is_blank(record)]
    missing = len(records) - len(titles)
    if missing <= 0:
        return []
    parsed = _titles_that_parse(database, records)
    lost = [record for record in records if record not in parsed]
    if len(lost) < missing:
        lost += _unmatched(parsed, titles)
    if len(lost) > missing:
        # The two readers disagree, so neither names the missing records.
        lost = []

    lines = []
    for record in sorted(lost):
        title = _encodable(database.GetTitle(record)) or "untitled"
        lines.append(
            f"{path}: record {record}, counting from 0 ({title}), was not read and is left out"
        )
    unknown = missing - len(lost)
    if unknown:
        more = " more" if lost else ""
        what = "was not read and is" if unknown == 1 else "were not read and are"
        lines.append(
            f"{path}: {unknown}{more} of its {len(records)} records {what} left out; which "
            "could not be established"
        )
    return lines


def _titles_that_parse(database: Any, records: Sequence[int]) -> dict[int, str]:
    """Parse each record on its own and return the titles of those that can be."""
    parsed = {}
    mol = oechem.OEGraphMol()
    # OEChem has warned about these records already, when they were read.
    level = oechem.OEThrow.GetLevel()
    oechem.OEThrow.SetLevel(oechem.OEErrorLevel_Fatal)
    try:
        for record in records:
            if database.GetMolecule(mol, record):
                parsed[record] = mol.GetTitle()
    finally:
        oechem.OEThrow.SetLevel(level)
    return parsed


def _unmatched(parsed: Mapping[int, str], titles: Sequence[str]) -> list[int]:
    """Return the records of ``parsed`` that ``titles`` cannot have come from.

    ``titles`` is matched in order to the earliest records it fits and to the
    latest; only when both are the same records is the match the only one.

    :returns: The records without a match, or none when the match is not unique.
    """
    records = list(parsed)

    def match(order: Sequence[int], wanted: Sequence[str]) -> set[int] | None:
        matched = set()
        remaining = iter(order)
        for title in wanted:
            record = next((record for record in remaining if parsed[record] == title), None)
            if record is None:
                return None
            matched.add(record)
        return matched

    earliest = match(records, titles)
    if earliest is None or earliest != match(records[::-1], titles[::-1]):
        return []
    return [record for record in records if record not in earliest]
