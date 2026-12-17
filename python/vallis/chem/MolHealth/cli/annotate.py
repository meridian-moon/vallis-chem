"""Write annotated copies of assessed molecules for ``check --annotate``.

The molecules go to a temporary file beside the output, which replaces the
output only when the run finishes, so a failed run leaves an existing file
as it was.
"""

from __future__ import annotations

import errno
import os
import secrets
import stat
from typing import Any

from openeye import oechem

from vallis.chem import MolHealth

__all__ = ["ANNOTATION_EXTENSIONS", "AnnotationWriter", "is_annotation_path"]

# Formats that keep the residue B-factor annotate_molecule writes. SDF, MOL2
# and SMILES keep neither it nor per-atom data, so they are refused.
ANNOTATION_EXTENSIONS = (".pdb", ".ent", ".cif", ".oeb")


def is_annotation_path(path: str) -> bool:
    """Return whether a path ends in an accepted extension, optionally followed by ``.gz``."""
    name = path.lower().removesuffix(".gz")
    return name.endswith(ANNOTATION_EXTENSIONS)


def _annotation_suffix(path: str) -> str:
    """Return the path's format extension and any ``.gz``, in the case it was typed.

    The temporary file ends in this suffix because OEChem picks the format
    and the compression from the file name.
    """
    gz = path[-3:] if path.lower().endswith(".gz") else ""
    stem = path[: len(path) - len(gz)]
    for extension in ANNOTATION_EXTENSIONS:
        if stem.lower().endswith(extension):
            return stem[-len(extension) :] + gz
    return gz


# Enough attempts that a collision on every random name means something is wrong.
_TEMP_ATTEMPTS = 100


def _create_temp(directory: str, prefix: str, suffix: str) -> tuple[str, int]:
    """Create an empty, owner-only file under an unused random name.

    The file is created with mode 0o666, so the kernel applies the umask as it
    would for the output opened directly, and that mode is returned for
    :meth:`AnnotationWriter.commit` to apply. Reading the umask instead means
    setting it, which races with any other thread creating a file. The file
    is then made private before anything is written to it, since it holds the
    new contents for the whole run, even when it replaces a private file.

    :returns: The file's path and the mode the umask gave it.
    :raises OSError: If no file can be created.
    """
    for _ in range(_TEMP_ATTEMPTS):
        name = os.path.join(directory, prefix + secrets.token_hex(4) + suffix)
        try:
            # O_EXCL also refuses a symbolic link planted at the name.
            descriptor = os.open(name, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        except FileExistsError:
            continue
        try:
            mode = stat.S_IMODE(os.fstat(descriptor).st_mode)
            # Windows before Python 3.13 has no fchmod, and keeps no POSIX modes.
            if hasattr(os, "fchmod"):
                try:
                    # This also restores the owner's access that a restrictive
                    # umask removes; the stream reopens the file by name.
                    os.fchmod(descriptor, stat.S_IRUSR | stat.S_IWUSR)
                except OSError:
                    # A file system refusing chmod keeps no modes to protect;
                    # the stream open reports a file that stays unwritable.
                    pass
        finally:
            # Windows cannot open a file a second time while the descriptor holds it.
            os.close(descriptor)
        return name, mode
    raise FileExistsError(errno.EEXIST, "no unused temporary file name", directory)


class AnnotationWriter:
    """Write each molecule, annotated with its result, to one structure file.

    The file appears at its path only on :meth:`commit`; :meth:`discard`
    drops what was written. Renaming the temporary file into place also
    replaces a symbolic link at the path rather than writing through it.
    """

    def __init__(self, path: str, by_residue: bool) -> None:
        """Create the temporary file and open it for writing.

        :param path: The output path; its extension sets the format.
        :param by_residue: Give every atom its residue's worst severity too.
        :raises OSError: If the file cannot be opened for writing.
        """
        self.path = path
        self._finished = False
        # A directory at the path would only be found when the file is moved
        # there, after the report has been rewritten.
        if os.path.isdir(path):
            raise OSError(f"{path}: cannot be opened for writing")
        basename = os.path.basename(path)
        try:
            self._temp, self._mode = _create_temp(
                os.path.dirname(path) or ".",
                "." + basename + ".",
                _annotation_suffix(basename),
            )
        except OSError as error:
            raise OSError(f"{path}: cannot be opened for writing") from error
        self._stream = oechem.oemolostream()
        if not self._stream.open(self._temp):
            self._remove_temp()
            raise OSError(f"{path}: cannot be opened for writing")
        self._options = MolHealth.AnnotationOptions()
        self._options.by_residue = by_residue

    def write(self, mol: oechem.OEMolBase, result: Any) -> None:
        """Write an annotated copy of a molecule; the molecule itself is not changed.

        :raises OSError: If OEChem does not write the molecule.
        """
        copy = oechem.OEGraphMol(mol)
        MolHealth.annotate_molecule(copy, result, self._options)
        status = oechem.OEWriteMolecule(self._stream, copy)
        if status != oechem.OEWriteMolReturnCode_Success:
            raise OSError(f"{self.path}: could not write molecule {mol.GetTitle()!r}")

    def commit(self) -> None:
        """Close the file and move it to the output path, replacing any file there.

        A regular file replaced this way keeps its permission bits.

        :raises OSError: If the file cannot be moved; it is removed.
        """
        self._finished = True
        self._stream.close()
        try:
            os.chmod(self._temp, self._final_mode())
        except OSError:
            # A file system that refuses chmod on a file its caller just
            # created does not keep POSIX modes to protect.
            pass
        try:
            # os.replace, unlike os.rename, replaces an existing target on Windows too.
            os.replace(self._temp, self.path)
        except OSError as error:
            self._remove_temp()
            raise OSError(f"{self.path}: {error.strerror or error}") from error

    def discard(self) -> None:
        """Close and remove the file, leaving the output path as it was.

        Does nothing after :meth:`commit` or an earlier :meth:`discard`.
        """
        if self._finished:
            return
        self._finished = True
        self._stream.close()
        self._remove_temp()

    def _final_mode(self) -> int:
        """Return the mode the output should get.

        An existing regular file keeps its permission bits, as writing over
        it in place would. A new file, or a symbolic link being replaced, gets
        the mode the umask gives; lstat keeps a link's target from lending
        its mode.
        """
        try:
            status = os.lstat(self.path)
        except OSError:
            return self._mode
        if stat.S_ISREG(status.st_mode):
            return stat.S_IMODE(status.st_mode)
        return self._mode

    def _remove_temp(self) -> None:
        try:
            os.remove(self._temp)
        except OSError:
            pass
