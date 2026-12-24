"""The distribution must carry third-party notices for compiled-in headers."""

import os
from importlib import metadata
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]


@pytest.mark.skipif(os.environ.get("VALLIS_CHEM_CHECK_INSTALLED") != "1",
                    reason="set VALLIS_CHEM_CHECK_INSTALLED=1 to check an installed wheel")
def test_installed_distribution_carries_notices():
    names = {str(f) for f in metadata.distribution("vallis-chem").files or []}
    for suffix in ("licenses/THIRD_PARTY_NOTICES.txt",
                   "licenses/LICENSES/gemmi-MPL-2.0.txt",
                   "licenses/LICENSES/PEGTL-MIT.txt",
                   "licenses/LICENSES/maeparser-MIT.txt",
                   "licenses/LICENSES/Boost-BSL-1.0.txt"):
        assert any(n.endswith(suffix) for n in names), suffix


def test_notice_and_licenses_exist_and_are_packaged():
    notices = (ROOT / "THIRD_PARTY_NOTICES.txt").read_text()
    assert "gemmi" in notices and "v0.7.5" in notices and "MPL-2.0" in notices
    assert "https://github.com/project-gemmi/gemmi" in notices
    assert ("zlib 1.3.1" in notices and "Windows" in notices
            and "Jean-loup Gailly and Mark Adler" in notices)
    # The zlib licence permits redistribution only with its three conditions
    # intact, so listing zlib alone is not enough.
    for condition in (
        "https://github.com/madler/zlib (tag v1.3.1)",
        "The origin of this software must not be misrepresented",
        "Altered source versions must be plainly marked as such",
        "This notice may not be removed or altered from any source distribution.",
    ):
        assert condition in notices, condition
    assert (ROOT / "LICENSES" / "gemmi-MPL-2.0.txt").exists()
    assert (ROOT / "LICENSES" / "PEGTL-MIT.txt").exists()
    import tomllib
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    files = cfg["project"]["license-files"]
    assert "THIRD_PARTY_NOTICES.txt" in files
    assert any(f.startswith("LICENSES/") for f in files)


def test_notices_name_maeparser_and_boost():
    notices = (ROOT / "THIRD_PARTY_NOTICES.txt").read_text()
    assert "maeparser v1.3.2" in notices and "https://github.com/schrodinger/maeparser" in notices
    assert "Boost (header-only templates" in notices and "BSL-1.0" in notices
    assert (ROOT / "LICENSES/maeparser-MIT.txt").is_file()
    assert (ROOT / "LICENSES/Boost-BSL-1.0.txt").is_file()
