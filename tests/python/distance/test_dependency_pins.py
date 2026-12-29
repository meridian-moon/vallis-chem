"""Release-gate checks for the version strings and the two manifests.

``vrzn`` keeps the version locations in sync during a bump; these assertions
catch a hand-edit that bypassed it. ``TestManifestAgreement`` covers the rest
of the requirement metadata, which the two pyproject files must spell
identically.
"""

import re
import tomllib
from pathlib import Path

import vallis.chem

REPO_ROOT = Path(__file__).resolve().parents[3]

# Publication metadata the root manifest alone is permitted, because the root
# project builds the distributed wheel through scikit-build-core and so owns it;
# python/pyproject.toml is the pure-Python manifest and declares only what a
# consumer resolves against. These names are excused on the root and nowhere
# else: the consumer manifest carrying one is itself a defect and fails the
# comparison. A field that starts appearing on the root alone belongs here with
# its own reason, deliberately admitted, rather than slipping past unnoticed.
ROOT_ONLY_PROJECT_FIELDS = frozenset(
    {"authors", "classifiers", "description", "keywords", "license",
     "license-files", "readme"}
)

# The development toolchain, permitted on the root manifest alone because
# development installs, tests and builds run from the repository root. Excused
# there and nowhere else: the consumer manifest declaring it is a defect and
# fails the comparison. A new root-only extra belongs here with its own reason,
# deliberately admitted, rather than slipping past unnoticed.
ROOT_ONLY_EXTRAS = frozenset({"dev"})


def _pyproject(relative_path: str) -> dict:
    """Return a parsed pyproject file.

    :param relative_path: Path to the pyproject file, relative to the
        repository root.
    :returns: The parsed TOML document, re-read on each call.
    """
    with (REPO_ROOT / relative_path).open("rb") as handle:
        return tomllib.load(handle)


def _pyproject_version(relative_path: str) -> str:
    """Return a pyproject's declared ``project.version``."""
    return _pyproject(relative_path)["project"]["version"]


def _pyproject_dependencies(relative_path: str) -> list[str]:
    """Return a pyproject's declared ``project.dependencies``, in order."""
    return _pyproject(relative_path)["project"]["dependencies"]


def _pyproject_extras(relative_path: str) -> dict[str, list[str]]:
    """Return a pyproject's optional-dependency groups, empty when it has none."""
    return _pyproject(relative_path)["project"].get("optional-dependencies", {})


def _pyproject_project_table(
    relative_path: str, *, drop_root_only: bool
) -> dict[str, object]:
    """Return a pyproject's ``project`` table, ready to compare with the other's.

    The reduction is a subtraction rather than an enumeration: everything the
    two manifests are expected to spell identically is kept. ``optional-
    dependencies`` is normalized to always be present, so a manifest that
    declares no extras still compares against one that does.

    :param relative_path: Path to the pyproject file, relative to the
        repository root.
    :param drop_root_only: Whether to subtract ``ROOT_ONLY_PROJECT_FIELDS`` and
        ``ROOT_ONLY_EXTRAS``. True for the root manifest, the only one those
        names are excused on; False for the consumer manifest, so that it
        acquiring one of them surfaces as a difference rather than being
        ignored on both sides.
    :returns: A fresh dictionary holding the table.
    """
    project = dict(_pyproject(relative_path)["project"])
    extras = dict(project.setdefault("optional-dependencies", {}))
    if drop_root_only:
        for field in ROOT_ONLY_PROJECT_FIELDS:
            project.pop(field, None)
        extras = {
            name: requirements
            for name, requirements in extras.items()
            if name not in ROOT_ONLY_EXTRAS
        }
    project["optional-dependencies"] = extras
    return project


class TestVersionPins:
    """Each version location checked here agrees with ``vallis.chem.__version__``.

    ``vallis.chem.__version__`` is the reference the rest are compared against,
    so a hand-edit there fails these tests from the other side rather than
    being asserted on its own; ``tests/python/test_runtime.py`` checks its
    tuple form.
    """

    def test_root_pyproject_version(self):
        """The distribution metadata declares the package version."""
        assert _pyproject_version("pyproject.toml") == vallis.chem.__version__

    def test_python_pyproject_version(self):
        """The wheel metadata declares the package version.

        ``python/pyproject.toml`` is what a consumer resolves against, so a
        hand-edit here ships a wrong version without touching any other site.
        """
        assert _pyproject_version("python/pyproject.toml") == vallis.chem.__version__

    def test_cmake_project_version(self):
        """The CMake project version matches the package version."""
        text = (REPO_ROOT / "CMakeLists.txt").read_text()
        match = re.search(r"project\(vallis_chem VERSION (\d+\.\d+\.\d+)", text)
        assert match is not None, "no project(vallis_chem VERSION ...) in CMakeLists.txt"
        assert match.group(1) == vallis.chem.__version__

    def test_changelog_documents_this_version(self):
        """The release notes name the version being released."""
        text = (REPO_ROOT / "CHANGELOG.md").read_text()
        assert re.search(rf"^## {re.escape(vallis.chem.__version__)}\b", text, re.MULTILINE)


class TestManifestAgreement:
    """The two manifests declare the same ``project`` table, bar the known gaps.

    Both files describe the same distribution, and ``python/pyproject.toml`` is
    what a consumer resolves against, so a requirement added to one and not the
    other ships metadata that installs a different environment than the one CI
    tests. What is compared is the whole ``project`` table, so a field nobody
    thought to enumerate cannot drift quietly. The rule is asymmetric: the
    names in ``ROOT_ONLY_PROJECT_FIELDS`` and ``ROOT_ONLY_EXTRAS`` are
    subtracted from the root table only, never from the consumer's, so the
    consumer manifest acquiring one of them fails rather than being excused
    along with the root.
    """

    def test_dependencies_agree(self):
        """Both manifests declare the same runtime dependencies."""
        assert _pyproject_dependencies("python/pyproject.toml") == (
            _pyproject_dependencies("pyproject.toml")
        )

    def test_dev_extra_agrees(self):
        """The ``dev`` extra is the root manifest's alone.

        oecluster declared it in both manifests and compared them. vallis-chem
        keeps its development toolchain on the root manifest, which is where
        development installs run from, so the consumer manifest must not
        declare it at all.
        """
        assert "dev" in _pyproject_extras("pyproject.toml")
        assert "dev" not in _pyproject_extras("python/pyproject.toml")

    def test_project_tables_agree(self):
        """The two ``project`` tables are identical under the asymmetric rule.

        The root-only names are subtracted from the root table only, so the
        comparison bites in both directions: the consumer manifest missing
        something the root declares, and the consumer manifest acquiring a
        field or an extra that only the root is permitted.
        """
        assert _pyproject_project_table(
            "python/pyproject.toml", drop_root_only=False
        ) == _pyproject_project_table("pyproject.toml", drop_root_only=True)
