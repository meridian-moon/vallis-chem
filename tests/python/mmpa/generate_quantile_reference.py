"""Regenerate ``tests/data/mmpa/quantile_reference.tsv``.

The reference pins the C++ Student t and normal distribution functions in
``include/vallis/chem/mmpa/statistics.h`` to SciPy, which oemmpa 6.0.0's Kramer
overlay called for them. It is read by ``Quantiles.MatchSciPy`` in
``tests/cpp/mmpa/test_quantiles.cpp``, which holds every value to 1e-10
relative.

For each probability ``p`` and, for Student t, each number of degrees of
freedom, the file has four kinds of row:

- ``t_ppf``: ``scipy.stats.t.ppf(p, df)``;
- ``t_cdf``: ``scipy.stats.t.cdf(x, df)`` at ``x = t.ppf(p, df)``, so the
  distribution function is checked from the far lower tail to the far upper;
- ``norm_ppf``: ``scipy.stats.norm.ppf(p)``;
- ``norm_cdf``: ``scipy.stats.norm.cdf(x)`` at ``x = norm.ppf(p)``.

After those rows comes a block of Student t rows in the far lower tail, where
the quantile or the argument is beyond about 1.34e154 and ``t * t`` overflows
a double: ``t_ppf`` for degrees of freedom 1, 2 and 3 at p of 1e-200 and
1e-300 (and 1e-310 for one degree of freedom, whose quantile is beyond the
largest double, so ``-inf``), ``t_cdf`` at each finite one of those quantiles,
and ``t_cdf`` at -1e200 and -1e300. Only the lower tail is used: 1 - p rounds
to 1.0 there. SciPy 1.18.1 cannot be the reference for this block: its
``t.cdf`` with one degree of freedom returns 0 below about -1.34e154 (the true
value is about 1/(pi*|t|)), ``t.ppf(1e-200, 3)`` is half the true quantile and
``t.ppf(1e-300, 3)`` is ``inf``. These rows are computed with mpmath at 60
significant digits instead, then rounded to the nearest double.

Arguments and values are written with ``repr``, so each parses back to the same
double; a normal row's degrees of freedom are ``None``.

The script is not collected by pytest. Run it with a Python that has SciPy and
mpmath, such as the worktree's ``.venv``::

    .venv/bin/python tests/python/mmpa/generate_quantile_reference.py [--output PATH]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT = REPO_ROOT / "tests" / "data" / "mmpa" / "quantile_reference.tsv"

PROBABILITIES = (
    1e-10,
    1e-6,
    0.001,
    0.01,
    0.025,
    0.05,
    0.1,
    0.5,
    0.9,
    0.95,
    0.975,
    0.99,
    0.999,
    1 - 1e-6,
)
DEGREES_OF_FREEDOM = (1, 2, 3, 5, 10, 30, 100, 1000)

TAIL_DEGREES_OF_FREEDOM = (1, 2, 3)
TAIL_PROBABILITIES = (1e-200, 1e-300)
# A probability whose quantile with one degree of freedom, about
# -1 / (pi * p), is beyond the largest double.
BEYOND_LARGEST_PROBABILITY = 1e-310
TAIL_ARGUMENTS = (-1e200, -1e300)


def _t_lower_tail(t, df):
    """Return P(T < t) for ``t < 0`` as an mpmath number.

    :param t: The argument, an mpmath number below zero.
    :param df: Degrees of freedom.
    :returns: ``I_x(df/2, 1/2) / 2`` with ``x = df / (df + t^2)``.
    """
    import mpmath  # type: ignore[import-untyped]

    x = df / (df + t * t)
    return mpmath.betainc(mpmath.mpf(df) / 2, mpmath.mpf(1) / 2, 0, x, regularized=True) / 2


def _t_lower_quantile(p, df):
    """Return the ``t < 0`` with P(T < t) == p as an mpmath number.

    The root is found in ``y = log(-t)``, from the tail's asymptotic form
    ``P(T < t) ~ C * |t|**-df``, so the search stays well scaled at any
    exponent.

    :param p: A probability below one half.
    :param df: Degrees of freedom.
    :returns: The quantile.
    """
    import mpmath

    log_p = mpmath.log(p)
    half = mpmath.mpf(df) / 2
    log_c = (
        mpmath.loggamma(half + mpmath.mpf(1) / 2)
        - mpmath.loggamma(half)
        - mpmath.log(mpmath.pi) / 2
        + (half - 1) * mpmath.log(df)
    )
    y = mpmath.findroot(
        lambda y: mpmath.log(_t_lower_tail(-mpmath.exp(y), df)) - log_p, (log_c - log_p) / df
    )
    return -mpmath.exp(y)


def tail_rows() -> list[list[str]]:
    """Return the far-lower-tail Student t rows, computed with mpmath.

    :returns: Rows of ``function``, ``degrees_of_freedom``, ``argument`` and
        ``value``, each already formatted.
    """
    import mpmath

    mpmath.mp.dps = 60
    rows = []
    cases = [(df, p) for df in TAIL_DEGREES_OF_FREEDOM for p in TAIL_PROBABILITIES]
    cases.append((1, BEYOND_LARGEST_PROBABILITY))
    for df, p in cases:
        quantile = float(_t_lower_quantile(mpmath.mpf(p), df))
        rows.append(["t_ppf", repr(df), repr(p), repr(quantile)])
        if quantile != float("-inf"):
            value = float(_t_lower_tail(mpmath.mpf(quantile), df))
            rows.append(["t_cdf", repr(df), repr(quantile), repr(value)])
    for df in TAIL_DEGREES_OF_FREEDOM:
        for t in TAIL_ARGUMENTS:
            value = float(_t_lower_tail(mpmath.mpf(t), df))
            rows.append(["t_cdf", repr(df), repr(t), repr(value)])
    return rows


def reference_rows() -> list[list[str]]:
    """Return the reference rows, without the header.

    :returns: Rows of ``function``, ``degrees_of_freedom``, ``argument`` and
        ``value``, each already formatted.
    """
    from scipy import stats  # type: ignore[import-untyped]

    rows = []
    for p in PROBABILITIES:
        for df in DEGREES_OF_FREEDOM:
            quantile = float(stats.t.ppf(p, df))
            rows.append(["t_ppf", repr(df), repr(p), repr(quantile)])
            rows.append(["t_cdf", repr(df), repr(quantile), repr(float(stats.t.cdf(quantile, df)))])
        quantile = float(stats.norm.ppf(p))
        rows.append(["norm_ppf", "None", repr(p), repr(quantile)])
        rows.append(["norm_cdf", "None", repr(quantile), repr(float(stats.norm.cdf(quantile)))])
    return rows


def main() -> None:
    """Parse the command line and regenerate the reference."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    arguments = parser.parse_args()
    rows = reference_rows() + tail_rows()
    with arguments.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["function", "degrees_of_freedom", "argument", "value"])
        writer.writerows(rows)
    print(f"wrote {len(rows)} values to {arguments.output}")


if __name__ == "__main__":
    main()
