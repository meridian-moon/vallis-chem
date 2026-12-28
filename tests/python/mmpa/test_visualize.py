"""Tests for molecule-aware dataframe exports.

oemmpa built its frames from row dicts; here they are read from an Arrow
stream, so each test hands ``dataframe_from_arrow`` a pyarrow table of the
rows oemmpa's test passed.
"""

import sys

import pytest

oepandas = pytest.importorskip("oepandas", reason="OEPandas not installed")
pyarrow = pytest.importorskip("pyarrow")


def _table(rows, columns=("smiles",)):
    """A pyarrow table of ``rows``, or of empty text ``columns`` when there are none."""
    if rows:
        return pyarrow.Table.from_pylist(rows)
    return pyarrow.table({column: pyarrow.array([], pyarrow.large_string()) for column in columns})


def test_pandas_dataframe_conversion_replaces_smiles_text_with_molecules():
    from vallis.chem.mmpa._dataframe import dataframe_from_arrow

    frame = dataframe_from_arrow(
        _table([{"smiles": "CCO", "label": "ethanol"}]),
        molecules=True,
        smiles_columns=("smiles",),
    )

    assert list(frame.columns) == ["smiles", "label"]
    assert isinstance(frame["smiles"].dtype, oepandas.MoleculeDtype)
    assert frame.loc[0, "smiles"].IsValid()
    assert not isinstance(frame.loc[0, "smiles"], str)


def test_pandas_dataframe_conversion_handles_r_group_smiles_and_smirks():
    from openeye import oechem  # type: ignore[import-untyped]

    from vallis.chem.mmpa._dataframe import dataframe_from_arrow

    frame = dataframe_from_arrow(
        _table([
            {
                "constant": "c1ccc([*:1])cc1",
                "source_variable": "C[*:1]",
                "target_variable": "O[*:1]",
                "transform": "[*:1]C>>[*:1]O",
            }
        ]),
        molecules=True,
        smiles_columns=("constant", "source_variable", "target_variable"),
        smirks_columns=("transform",),
    )

    assert isinstance(frame["constant"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["source_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["target_variable"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame["transform"].dtype, oepandas.MoleculeDtype)
    assert isinstance(frame.loc[0, "source_variable"], oechem.OEMolBase)
    assert isinstance(frame.loc[0, "transform"], oechem.OEMolBase)


def test_polars_dataframe_conversion_keeps_smirks_as_query_molecule():
    oepolars = pytest.importorskip("oepolars")
    from openeye import oechem  # type: ignore[import-untyped]

    from vallis.chem.mmpa._dataframe import dataframe_from_arrow

    frame = dataframe_from_arrow(
        _table([{"source_variable": "C[*:1]", "transform": "[*:1]C>>[*:1]O"}]),
        library="polars",
        molecules=True,
        smiles_columns=("source_variable",),
        smirks_columns=("transform",),
    )

    assert isinstance(frame.schema["source_variable"], oepolars.MoleculeType)
    assert isinstance(frame.schema["transform"], oepolars.MoleculeType)
    assert isinstance(frame["source_variable"][0], oechem.OEMolBase)
    assert isinstance(frame["transform"][0], oechem.OEQMol)


def test_pandas_dataframe_conversion_allows_empty_result_sets():
    from vallis.chem.mmpa._dataframe import dataframe_from_arrow

    frame = dataframe_from_arrow(
        _table([]),
        molecules=True,
        smiles_columns=("smiles",),
    )

    assert frame.empty


def test_molecule_conversion_imports_oepandas_only_when_requested(monkeypatch):
    from vallis.chem.mmpa._dataframe import dataframe_from_arrow

    frame = dataframe_from_arrow(_table([{"smiles": "CCO"}]))

    assert frame.loc[0, "smiles"] == "CCO"

    monkeypatch.setitem(sys.modules, "oepandas", None)
    with pytest.raises(ImportError, match="oepandas"):
        dataframe_from_arrow(
            _table([{"smiles": "CCO"}]),
            molecules=True,
            smiles_columns=("smiles",),
        )
