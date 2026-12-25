"""vallis.chem.select - PyMOL-style atom selection for OpenEye molecules.

Importing this module first imports the parent package, :mod:`vallis.chem`,
which prepares the OpenEye runtime before the ``_select_ext`` extension loads.
The selection parser (PEGTL) is compiled into ``libvallis_chem``; the Python
surface is the extension's classes and functions plus the thin layer here.

``select``, ``count``, ``parse``, ``selector_set`` and ``atom_bond_set`` run
entirely in C++. The four predicate classes, :class:`Select`,
:class:`ResidueSelector`, :class:`HasResidueName` and :class:`HasAtomName`,
are Python adapters so that OpenEye functions such as ``mol.GetAtoms(pred)``
and ``oechem.OECount(mol, pred)`` accept them: OpenEye takes only instances of
its own ``oechem.OEUnaryAtomPred``, which a class from vallis-chem's SWIG
runtime cannot be. On first instantiation each adapter class creates, once, a
subclass of itself and ``oechem.OEUnaryAtomPred``, so importing this module
imports no ``openeye`` module. See the decision record
``docs/hyperpowers/decisions/2026-12-17-python-selection-predicates-are-adapter-subclasses.md``.

Example::

    from vallis.chem.select import Select, count, select

    ala = select(mol, "resn ALA")  # atom indices
    n_ca = count(mol, "name CA")
    for atom in mol.GetAtoms(Select(mol, "protein and chain A")):
        print(atom.GetName())
"""

from __future__ import annotations

import functools
from collections.abc import Iterator
from typing import TYPE_CHECKING, Any, ClassVar, Self

from vallis.chem import _select
from vallis.chem._select import (
    Selection,
    Selector,
    get_selector_string,
    mol_to_selector_set,
)

if TYPE_CHECKING:
    from openeye import oechem

# The order groups the names by role and is pinned by the package's tests.
__all__ = [  # noqa: RUF022
    "Selection",
    "Select",
    "ResidueSelector",
    "HasResidueName",
    "HasAtomName",
    "Selector",
    "PredicateType",
    "select",
    "count",
    "parse",
    "selector_set",
    "parse_selector_set",
    "mol_to_selector_set",
    "str_selector_set",
    "get_selector_string",
    "atom_bond_set",
]


# Marks an omitted ``Select`` selection, so that an explicit ``None`` can be
# rejected like everywhere else in this module.
_ALL = object()


def _reject_none(selection: object) -> None:
    if selection is None:
        raise TypeError("selection must not be None")


class PredicateType:
    """Predicate node types of a parsed :class:`Selection`, as in C++.

    Pass a member to :meth:`Selection.contains_predicate`.
    """

    AND = _select.PredicateType_AND
    OR = _select.PredicateType_OR
    NOT = _select.PredicateType_NOT
    XOR = _select.PredicateType_XOR
    NAME = _select.PredicateType_NAME
    RESN = _select.PredicateType_RESN
    RESI = _select.PredicateType_RESI
    CHAIN = _select.PredicateType_CHAIN
    ELEM = _select.PredicateType_ELEM
    INDEX = _select.PredicateType_INDEX
    ID = _select.PredicateType_ID
    ALT = _select.PredicateType_ALT
    B_FACTOR = _select.PredicateType_B_FACTOR
    FRAGMENT = _select.PredicateType_FRAGMENT
    SECONDARY_STRUCTURE = _select.PredicateType_SECONDARY_STRUCTURE
    PROTEIN = _select.PredicateType_PROTEIN
    LIGAND = _select.PredicateType_LIGAND
    WATER = _select.PredicateType_WATER
    SOLVENT = _select.PredicateType_SOLVENT
    ORGANIC = _select.PredicateType_ORGANIC
    BACKBONE = _select.PredicateType_BACKBONE
    METAL = _select.PredicateType_METAL
    CAPPING = _select.PredicateType_CAPPING
    HEAVY = _select.PredicateType_HEAVY
    HYDROGEN = _select.PredicateType_HYDROGEN
    POLAR_HYDROGEN = _select.PredicateType_POLAR_HYDROGEN
    NONPOLAR_HYDROGEN = _select.PredicateType_NONPOLAR_HYDROGEN
    BY_RES = _select.PredicateType_BY_RES
    BY_CHAIN = _select.PredicateType_BY_CHAIN
    AROUND = _select.PredicateType_AROUND
    EXPAND = _select.PredicateType_EXPAND
    BEYOND = _select.PredicateType_BEYOND
    HELIX = _select.PredicateType_HELIX
    SHEET = _select.PredicateType_SHEET
    TURN = _select.PredicateType_TURN
    LOOP = _select.PredicateType_LOOP
    ALL_MATCH = _select.PredicateType_ALL_MATCH
    NO_MATCH = _select.PredicateType_NO_MATCH


def select(mol: oechem.OEMolBase, selection: str) -> list[int]:
    """Return the indices of the atoms matching a selection.

    :param mol: The molecule to evaluate.
    :param selection: PyMOL-style selection string.
    :returns: Matching atom indices, in atom order.
    :raises ValueError: When the selection cannot be parsed.
    :raises TypeError: When ``mol`` is not an OpenEye molecule or
        ``selection`` is ``None``.
    """
    _reject_none(selection)
    return list(_select._select_indices(mol, selection))


def count(mol: oechem.OEMolBase, selection: str) -> int:
    """Return the number of atoms matching a selection.

    :param mol: The molecule to evaluate.
    :param selection: PyMOL-style selection string.
    :returns: Number of matching atoms.
    :raises ValueError: When the selection cannot be parsed.
    :raises TypeError: When ``mol`` is not an OpenEye molecule or
        ``selection`` is ``None``.
    """
    _reject_none(selection)
    return int(_select._select_count(mol, selection))


def parse(selection: str) -> Selection:
    """Parse a selection string without binding it to a molecule.

    An empty string parses to the selection of every atom.

    :param selection: PyMOL-style selection string.
    :returns: The parsed selection.
    :raises ValueError: When the selection cannot be parsed.
    :raises TypeError: When ``selection`` is ``None``.
    """
    _reject_none(selection)
    return Selection.parse(selection)


def parse_selector_set(selector_str: str) -> Any:
    """Parse a selector string into a set of :class:`Selector` objects.

    Spaces before a selector are dropped, so a blank name cannot be written
    here: ``" :300::"`` matches any name. Use a set of :class:`Selector` objects
    to select residues without a name.

    :param selector_str: One or more selectors, separated by commas,
        semicolons, ampersands, tabs or newlines.
    :returns: The parsed selectors.
    :raises ValueError: When a selector is malformed.
    :raises TypeError: When ``selector_str`` is ``None``.
    """
    _reject_none(selector_str)
    return _select.parse_selector_set(selector_str)


def str_selector_set(mol: oechem.OEMolBase, selection_str: str) -> Any:
    """Return the unique selector strings of the atoms matching a selection.

    :param mol: The molecule to evaluate.
    :param selection_str: PyMOL-style selection string.
    :returns: Unique ``NAME:NUMBER:ICODE:CHAIN`` selector strings.
    :raises ValueError: When the selection cannot be parsed.
    :raises TypeError: When ``selection_str`` is ``None``.
    """
    _reject_none(selection_str)
    return _select.str_selector_set(mol, selection_str)


@functools.cache
def _atom_predicate_base() -> Any:
    """Return ``oechem.OEUnaryAtomPred``, importing OpenEye on first use only."""
    from openeye import oechem

    return oechem.OEUnaryAtomPred


class _AtomPredicateAdapter:
    """Shared machinery of the OpenEye atom predicate adapters.

    Each public subclass is a plain class. Instantiating it returns an
    instance of a subclass of it and ``oechem.OEUnaryAtomPred``, created on
    first use and cached on the public class. Every adapter holds its SWIG
    object in ``_swig`` and forwards ``__call__`` to it.
    """

    _swig: Any
    # Declared without a value, so the name enters a class's own __dict__ only
    # when __new__ caches the generated subclass there.
    _openeye_type: ClassVar[Any]

    def __new__(cls, *args: Any, **kwargs: Any) -> Self:
        openeye_type: Any = cls.__dict__.get("_openeye_type")
        if openeye_type is None:
            openeye_type = type(
                cls.__name__,
                (cls, _atom_predicate_base()),
                {"__module__": cls.__module__, "__qualname__": cls.__qualname__},
            )
            # The generated class marks itself, so instantiating it (as
            # CreateCopy does) allocates directly instead of subclassing again.
            openeye_type._openeye_type = openeye_type
            cls._openeye_type = openeye_type
        if openeye_type is cls:
            return super().__new__(cls)
        return openeye_type.__new__(openeye_type)

    def _init_predicate(self, swig: Any) -> None:
        # OpenEye's director must be initialised explicitly, because the
        # adapters' own __init__ overrides OEUnaryAtomPred.__init__.
        _atom_predicate_base().__init__(self)
        self._swig = swig

    def _copy(self) -> Self:
        """Return a new adapter around a copy of this adapter's SWIG object."""
        copy = type(self).__new__(type(self))
        copy._init_predicate(type(self._swig)(self._swig))
        return copy

    def __call__(self, atom: oechem.OEAtomBase) -> bool:
        """Test whether an atom matches.

        :param atom: The atom to test.
        :returns: True when the atom matches.
        """
        return bool(self._swig(atom))

    def CreateCopy(self) -> Any:
        """Return a copy owned by C++, for OpenEye's predicate protocol.

        OpenEye calls this when it stores a predicate, for example in the
        iterator ``mol.GetAtoms(pred)`` returns; the copy outlives the original.

        :returns: The disowned copy.
        """
        return self._copy().__disown__()  # type: ignore[attr-defined]


class Select(_AtomPredicateAdapter):
    """Molecule-bound selection predicate for OpenEye's atom predicate interface.

    The predicate keeps ``mol`` alive, because the C++ ``Select`` refers to
    the molecule it was built on.

    :param mol: The molecule the selection is evaluated on.
    :param sele: A selection string, a :class:`Selection`, or any other
        object, which is converted with ``str()``. When omitted, every atom
        is selected. An explicit ``None`` is rejected.
    :raises ValueError: When the selection cannot be parsed.
    :raises TypeError: When ``mol`` is not an OpenEye molecule, or ``sele``
        is ``None``.

    Example::

        pred = Select(mol, "protein and chain A")
        for atom in mol.GetAtoms(pred):
            print(atom.GetName())
        num = oechem.OECount(mol, pred)
    """

    _mol: oechem.OEMolBase

    def __init__(self, mol: oechem.OEMolBase, sele: object = _ALL) -> None:
        if sele is _ALL:
            sele = "all"
        _reject_none(sele)
        if not isinstance(sele, (str, Selection)):
            sele = str(sele)
        self._init_predicate(_select.Select(mol, sele))
        self._mol = mol

    def _copy(self) -> Self:
        copy = super()._copy()
        copy._mol = self._mol
        return copy

    def __iter__(self) -> Iterator[oechem.OEAtomBase]:
        """Iterate over the molecule's atoms that match the selection.

        :returns: Iterator of matching atoms.
        """
        return iter(self._mol.GetAtoms(self))

    def get_selection(self) -> Selection:
        """Return a copy of the parsed selection.

        :returns: The selection this predicate evaluates.
        """
        return self._swig.get_selection()

    def get_mol(self) -> oechem.OEMolBase:
        """Return the molecule this predicate was built on.

        :returns: The molecule passed to the constructor.
        """
        return self._mol

    def __repr__(self) -> str:
        return f"Select('{self.get_selection().to_canonical()}')"


class ResidueSelector(_AtomPredicateAdapter):
    """Predicate matching atoms whose residue is one of a set of selectors.

    :param selectors: Selector strings in ``NAME:NUMBER:ICODE:CHAIN`` format,
        separated by commas, semicolons, tabs or newlines, or a set of
        :class:`Selector` objects. An empty field matches anything, so
        ``:300::`` is residue 300 of every chain.
    :raises ValueError: When a selector string is malformed.

    Example::

        pred = ResidueSelector("ALA:123: :A,GLY:124: :A")
        for atom in mol.GetAtoms(pred):
            print(atom.GetName())
    """

    def __init__(self, selectors: Any) -> None:
        self._init_predicate(_select.ResidueSelector(selectors))


class HasResidueName(_AtomPredicateAdapter):
    """Predicate matching atoms by residue name.

    :param residue_name: The residue name to match.
    :param case_sensitive: Compare case-sensitively.
    :param whitespace: Keep surrounding whitespace when comparing.

    Example::

        pred = HasResidueName("ala")  # matches "ALA", " ALA", "Ala"
    """

    def __init__(
        self, residue_name: str, case_sensitive: bool = False, whitespace: bool = False
    ) -> None:
        self._init_predicate(_select.HasResidueName(residue_name, case_sensitive, whitespace))


class HasAtomName(_AtomPredicateAdapter):
    """Predicate matching atoms by atom name.

    :param atom_name: The atom name to match.
    :param case_sensitive: Compare case-sensitively.
    :param whitespace: Keep surrounding whitespace when comparing.

    Example::

        pred = HasAtomName("ca")  # matches "CA", " CA", "Ca"
    """

    def __init__(
        self, atom_name: str, case_sensitive: bool = False, whitespace: bool = False
    ) -> None:
        self._init_predicate(_select.HasAtomName(atom_name, case_sensitive, whitespace))


def selector_set(*args: Any) -> Any:
    """Return a set of residue :class:`Selector` objects, in selector order.

    :param args: A selector string; a molecule and a selection string or
        :class:`Selection`; or a :class:`Select`, whose molecule and
        selection are used.
    :returns: A tuple of :class:`Selector` objects, in selector order.
    :raises ValueError: When a selector or selection cannot be parsed.
    :raises TypeError: When a selection or selector string is ``None``.
    """
    if args:
        _reject_none(args[-1])
    if len(args) == 1:
        # The C++ overloads all take a molecule or a Select; a lone string is
        # a selector list, as oeselect's selector_set accepted.
        if isinstance(args[0], str):
            return parse_selector_set(args[0])
        if isinstance(args[0], Select):
            return _select.selector_set(args[0]._swig)
    return _select.selector_set(*args)


def atom_bond_set(*args: Any) -> oechem.OEAtomBondSet:
    """Return the selected atoms and the bonds between them.

    A bond is included only when both of its atoms are selected.

    :param args: A :class:`Select`; or a molecule and a :class:`Selection`;
        or a molecule and a selection string (any other second argument is
        converted with ``str()``).
    :returns: An ``openeye.oechem.OEAtomBondSet``. The molecule must outlive it.
    :raises TypeError: When given any other arguments, or a ``None``
        selection.
    :raises ValueError: When the selection cannot be parsed.

    Example::

        abset = atom_bond_set(mol, "ligand")
        print(abset.NumAtoms(), abset.NumBonds())
    """
    if len(args) == 1:
        if isinstance(args[0], Select):
            return _select._atom_bond_set_from_select(args[0]._swig)
        raise TypeError(
            f"atom_bond_set() takes a Select or (mol, selection), not {type(args[0]).__name__}"
        )
    if len(args) == 2:
        mol, selection = args
        _reject_none(selection)
        if isinstance(selection, Selection):
            return _select._atom_bond_set_from_selection(mol, selection)
        return _select._atom_bond_set_from_string(mol, str(selection))
    raise TypeError(f"atom_bond_set() takes 1 or 2 arguments ({len(args)} given)")
