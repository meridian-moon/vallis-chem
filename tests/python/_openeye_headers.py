"""Where the Clang header inventories find OpenEye's C++ headers."""

import os
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


def openeye_include_dir() -> Path | None:
    """Find OpenEye's C++ headers from ``OPENEYE_ROOT`` or the debug build cache.

    :returns: The include directory, or ``None`` when neither source has one.
    """
    candidates = []
    if os.environ.get("OPENEYE_ROOT"):
        candidates.append(Path(os.environ["OPENEYE_ROOT"]))
    cache_file = REPO_ROOT / "build" / "debug" / "CMakeCache.txt"
    if cache_file.is_file():
        match = re.search(r"^OPENEYE_ROOT:PATH=(.+)$", cache_file.read_text(), re.MULTILINE)
        if match:
            candidates.append(Path(match.group(1)))
    for root in candidates:
        if (root / "include").is_dir():
            return root / "include"
    return None
