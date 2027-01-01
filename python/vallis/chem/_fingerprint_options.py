"""Option builders shared by the fingerprint and descriptor packages.

The builders validate the Python arguments with oefp's messages and fill the
C++ option structs. Both packages import this module, so neither has to import
another package's private names.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from numbers import Integral
from typing import Any

from vallis.chem._fingerprint import (
    AtomPairOptions,
    MorganOptions,
    OpenEyeOptions,
    OpenEyeType_CIRCULAR,
    OpenEyeType_MACCS,
    OpenEyeType_PATH,
    OpenEyeType_TREE,
    TopologicalTorsionOptions,
)

INT32_MAX = 2**31 - 1
UINT32_MAX = 2**32 - 1

OPENEYE_TYPES = {
    "circular": OpenEyeType_CIRCULAR,
    "tree": OpenEyeType_TREE,
    "path": OpenEyeType_PATH,
    "maccs": OpenEyeType_MACCS,
}


def uint32_option(
    context: str, name: str, value: Any, *, positive: bool, maximum: int = UINT32_MAX
) -> int:
    if not isinstance(value, Integral):
        raise TypeError(f"{context} {name} must be an integer.")
    normalized = int(value)
    if positive:
        if normalized <= 0:
            raise ValueError(f"{context} {name} must be greater than zero.")
    elif normalized < 0:
        raise ValueError(f"{context} {name} must be non-negative.")
    if normalized > maximum:
        raise ValueError(f"{context} {name} must be no greater than {maximum}.")
    return normalized


def uint32_sequence(context: str, name: str, values: Iterable[Any]) -> list[int]:
    normalized_values: list[int] = []
    for value in values:
        if not isinstance(value, Integral):
            raise TypeError(f"{context} {name} entries must be integers.")
        normalized = int(value)
        if normalized < 0:
            raise ValueError(f"{context} {name} entries must be non-negative.")
        if normalized > UINT32_MAX:
            raise ValueError(f"{context} {name} entries must be no greater than {UINT32_MAX}.")
        normalized_values.append(normalized)
    return normalized_values


def normalized_count_bounds(context: str, count_bounds: Sequence[int] | None) -> tuple[int, ...]:
    if count_bounds is None:
        return (1, 2, 4, 8)
    return tuple(uint32_sequence(context, "count_bounds", count_bounds))


def check_count_simulation(
    context: str, count_simulation: bool, count_bounds: tuple[int, ...], num_bits: int
) -> None:
    if count_simulation and not count_bounds:
        raise ValueError(
            f"{context} count_bounds cannot be empty when count simulation is enabled."
        )
    if count_simulation and len(count_bounds) >= num_bits:
        raise ValueError(f"{context} count_bounds length must be smaller than num_bits.")


def normalized_morgan_values(
    radius: int,
    num_bits: int,
    use_chirality: bool,
    use_features: bool,
    use_bond_types: bool,
    only_nonzero_invariants: bool,
    include_ring_membership: bool,
    include_redundant_environments: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, bool, bool, bool, bool, bool, bool, bool, tuple[int, ...]]:
    radius_int = uint32_option("Morgan", "radius", radius, positive=False)
    num_bits_int = uint32_option("Morgan", "num_bits", num_bits, positive=True)
    bounds = normalized_count_bounds("Morgan", count_bounds)
    check_count_simulation("Morgan", count_simulation, bounds, num_bits_int)
    return (
        radius_int,
        num_bits_int,
        bool(use_chirality),
        bool(use_features),
        bool(use_bond_types),
        bool(only_nonzero_invariants),
        bool(include_ring_membership),
        bool(include_redundant_environments),
        bool(count_simulation),
        bounds,
    )


def morgan_options(
    radius: int = 2,
    num_bits: int = 2048,
    use_chirality: bool = False,
    use_features: bool = False,
    use_bond_types: bool = True,
    only_nonzero_invariants: bool = False,
    include_ring_membership: bool = True,
    include_redundant_environments: bool = False,
    count_simulation: bool = False,
    count_bounds: Sequence[int] | None = None,
) -> MorganOptions:
    values = normalized_morgan_values(
        radius,
        num_bits,
        use_chirality,
        use_features,
        use_bond_types,
        only_nonzero_invariants,
        include_ring_membership,
        include_redundant_environments,
        count_simulation,
        count_bounds,
    )
    options = MorganOptions()
    options.radius = values[0]
    options.num_bits = values[1]
    options.use_chirality = values[2]
    options.use_features = values[3]
    options.use_bond_types = values[4]
    options.only_nonzero_invariants = values[5]
    options.include_ring_membership = values[6]
    options.include_redundant_environments = values[7]
    options.count_simulation = values[8]
    options.count_bounds = list(values[9])
    return options


def normalized_atom_pair_values(
    min_distance: int,
    max_distance: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, int, bool, bool, tuple[int, ...]]:
    min_distance_int = uint32_option("Atom Pair", "min_distance", min_distance, positive=False)
    max_distance_int = uint32_option("Atom Pair", "max_distance", max_distance, positive=False)
    num_bits_int = uint32_option("Atom Pair", "num_bits", num_bits, positive=True)
    bounds = normalized_count_bounds("Atom Pair", count_bounds)
    if min_distance_int > max_distance_int:
        raise ValueError("Atom Pair min_distance cannot exceed max_distance.")
    if max_distance_int >= 31:
        raise ValueError("Atom Pair max_distance must be smaller than 31.")
    check_count_simulation("Atom Pair", count_simulation, bounds, num_bits_int)
    return (
        min_distance_int,
        max_distance_int,
        num_bits_int,
        bool(use_chirality),
        bool(count_simulation),
        bounds,
    )


def atom_pair_options(
    min_distance: int,
    max_distance: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> AtomPairOptions:
    values = normalized_atom_pair_values(
        min_distance, max_distance, num_bits, use_chirality, count_simulation, count_bounds
    )
    options = AtomPairOptions()
    options.min_distance = values[0]
    options.max_distance = values[1]
    options.num_bits = values[2]
    options.use_chirality = values[3]
    options.count_simulation = values[4]
    options.count_bounds = list(values[5])
    return options


def normalized_topological_torsion_values(
    torsion_atom_count: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> tuple[int, int, bool, bool, tuple[int, ...]]:
    torsion_atom_count_int = uint32_option(
        "Topological Torsions", "torsion_atom_count", torsion_atom_count, positive=True
    )
    num_bits_int = uint32_option("Topological Torsions", "num_bits", num_bits, positive=True)
    bounds = normalized_count_bounds("Topological Torsions", count_bounds)
    if torsion_atom_count_int >= 8:
        raise ValueError("Topological Torsions torsion_atom_count must be smaller than 8.")
    check_count_simulation("Topological Torsions", count_simulation, bounds, num_bits_int)
    return (
        torsion_atom_count_int,
        num_bits_int,
        bool(use_chirality),
        bool(count_simulation),
        bounds,
    )


def topological_torsion_options(
    torsion_atom_count: int,
    num_bits: int,
    use_chirality: bool,
    count_simulation: bool,
    count_bounds: Sequence[int] | None,
) -> TopologicalTorsionOptions:
    values = normalized_topological_torsion_values(
        torsion_atom_count, num_bits, use_chirality, count_simulation, count_bounds
    )
    options = TopologicalTorsionOptions()
    options.torsion_atom_count = values[0]
    options.num_bits = values[1]
    options.use_chirality = values[2]
    options.count_simulation = values[3]
    options.count_bounds = list(values[4])
    return options


def openeye_options(
    fp_type: str,
    num_bits: int | None,
    min_distance: int | None,
    max_distance: int | None,
    atom_type: str | None,
    bond_type: str | None,
) -> OpenEyeOptions:
    """Fill an ``OpenEyeOptions``; an option that is None stays OpenEye's default.

    The C++ generator checks the rest. -1 stands for the default there, so a
    negative number is refused here instead of being read as that.
    """
    if not isinstance(fp_type, str):
        raise TypeError("OpenEye type must be a string.")
    if fp_type.lower() not in OPENEYE_TYPES:
        names = ", ".join(repr(name) for name in OPENEYE_TYPES)
        raise ValueError(
            f"Unknown OpenEye fingerprint type {fp_type!r}. Supported types are {names}."
        )
    options = OpenEyeOptions()
    options.type = OPENEYE_TYPES[fp_type.lower()]
    for name, number, positive in (
        ("num_bits", num_bits, True),
        ("min_distance", min_distance, False),
        ("max_distance", max_distance, False),
    ):
        if number is not None:
            checked = uint32_option("OpenEye", name, number, positive=positive, maximum=INT32_MAX)
            setattr(options, name, checked)
    for name, expression in (("atom_type", atom_type), ("bond_type", bond_type)):
        if expression is not None:
            if not isinstance(expression, str):
                raise TypeError(f"OpenEye {name} must be a string.")
            if not expression and options.type == OpenEyeType_MACCS:
                # The C++ generator reads an empty expression as one that is not set.
                raise ValueError(
                    f"{name} does not apply to type='maccs': maccs is a fixed 166-key "
                    f"fingerprint and takes no parameters. Drop {name}, or select another type."
                )
            setattr(options, name, expression)
    return options
