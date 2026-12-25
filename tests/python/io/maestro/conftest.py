"""Shared fixtures for the Maestro Python tests."""

from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parents[3] / "data" / "maestro"


@pytest.fixture
def data_dir():
    """Directory holding the Maestro test files."""
    return DATA_DIR
