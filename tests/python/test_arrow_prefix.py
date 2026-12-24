"""cmake/VallisArrow.cmake's choice between reusing and rebuilding an Arrow prefix.

Nothing is downloaded: most of these tests only configure, with empty files in place
of Arrow's libraries, and the one that builds has a stand-in for Arrow's sources.
"""

import shutil
import subprocess
from pathlib import Path

import pytest

ARROW_MODULE = Path(__file__).resolve().parents[2] / "cmake" / "VallisArrow.cmake"
OPTIONS_FILE = "vallis-arrow-options.txt"

# Goes before the include of VallisArrow.cmake and builds the project in fake-arrow
# instead of the release. ExternalProject has a global include guard, so the
# module's own include does not undo the override.
FAKE_ARROW_OVERRIDE = """
include(ExternalProject)
function(ExternalProject_Add name)
    cmake_parse_arguments(PARSE_ARGV 1 _arg "" "URL;URL_HASH;DOWNLOAD_EXTRACT_TIMESTAMP" "")
    _ExternalProject_Add(${name} SOURCE_DIR "${CMAKE_SOURCE_DIR}/fake-arrow"
                         DOWNLOAD_COMMAND "" ${_arg_UNPARSED_ARGUMENTS})
endfunction()
"""

# Fails in its build or install step while a file fail-build or fail-install exists.
FAKE_ARROW_PROJECT = """
cmake_minimum_required(VERSION 3.26)
project(fake_arrow LANGUAGES NONE)
file(WRITE "${CMAKE_BINARY_DIR}/fail.cmake" [[
if(EXISTS "${MARKER}")
    message(FATAL_ERROR "stopped by ${MARKER}")
endif()
]])
add_custom_target(library ALL
    COMMAND "${CMAKE_COMMAND}" "-DMARKER=${CMAKE_SOURCE_DIR}/fail-build"
            -P "${CMAKE_BINARY_DIR}/fail.cmake")
install(CODE "set(MARKER [[${CMAKE_SOURCE_DIR}/fail-install]])")
install(SCRIPT "${CMAKE_BINARY_DIR}/fail.cmake")
"""

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(shutil.which("cmake") is None, reason="cmake not on PATH"),
]


class Consumer:
    """A scratch project that includes VallisArrow.cmake."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.prefix = root / "prefix"
        (root / "CMakeLists.txt").write_text(
            "cmake_minimum_required(VERSION 3.26)\n"
            "project(consumer LANGUAGES CXX)\n"
            f'include("{ARROW_MODULE.as_posix()}")\n'
            'file(WRITE "${CMAKE_BINARY_DIR}/version.txt" "${VALLIS_ARROW_VERSION}")\n'
            "foreach(_lib IN ITEMS arrow parquet bundled)\n"
            '    file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/$<CONFIG>/${_lib}.txt"\n'
            '         CONTENT "$<TARGET_PROPERTY:VallisArrow::${_lib},IMPORTED_LOCATION>")\n'
            "endforeach()\n"
        )

    def configure(self, build: str = "b") -> str:
        """Configure into ``build`` and return the line that states the choice."""
        result = subprocess.run(
            [
                "cmake",
                "-S",
                str(self.root),
                "-B",
                str(self.root / build),
                f"-DVALLIS_ARROW_PREFIX={self.prefix.as_posix()}",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        # Not matched by the prefix: older CMakes print /private/tmp as /tmp on macOS.
        [line] = [line for line in result.stdout.splitlines() if line.startswith("-- Arrow ")]
        return line

    def use_fake_arrow_sources(self) -> Path:
        """Build a stand-in for Arrow from now on and return its source directory."""
        lists = self.root / "CMakeLists.txt"
        lists.write_text(lists.read_text().replace("include(", FAKE_ARROW_OVERRIDE + "include(", 1))
        sources = self.root / "fake-arrow"
        (sources / "cpp").mkdir(parents=True)
        (sources / "cpp" / "CMakeLists.txt").write_text(FAKE_ARROW_PROJECT)
        return sources / "cpp"

    def build(self, build: str = "b") -> subprocess.CompletedProcess[str]:
        """Build Arrow in ``build``, which has been configured."""
        return subprocess.run(
            ["cmake", "--build", str(self.root / build), "--target", "vallis_arrow_ep"],
            capture_output=True,
            text=True,
            check=False,
        )

    def wanted_options(self, build: str = "b") -> Path:
        """Return the options file a build in ``build`` would install."""
        return self.root / build / "_deps" / "arrow" / OPTIONS_FILE

    def stamp(self, step: str) -> Path:
        """Return the stamp ExternalProject leaves when ``step`` is done."""
        stamps = self.root / "b" / "_deps" / "arrow" / "src" / "vallis_arrow_ep-stamp"
        # A multi-config generator puts its stamps in a directory per configuration.
        per_config = stamps / "Debug"
        return (per_config if per_config.is_dir() else stamps) / f"vallis_arrow_ep-{step}"

    def install_fake_arrow(self) -> None:
        """Fill the prefix with what the pinned version's build would install."""
        build = self.root / "b"
        for location in build.rglob("*.txt"):
            if location.stem in {"arrow", "parquet", "bundled"}:
                library = Path(location.read_text())
                library.parent.mkdir(parents=True, exist_ok=True)
                library.touch()
        config = self.prefix / "lib" / "cmake" / "Arrow"
        config.mkdir(parents=True)
        version = (build / "version.txt").read_text()
        (config / "ArrowConfigVersion.cmake").write_text(f'set(PACKAGE_VERSION "{version}")\n')
        shutil.copy(self.wanted_options(), self.prefix)


@pytest.fixture
def consumer(tmp_path):
    """Return a scratch project whose prefix holds a matching fake Arrow."""
    project = Consumer(tmp_path)
    assert "building into" in project.configure()
    project.install_fake_arrow()
    return project


def test_matching_prefix_is_reused_from_any_build_tree(consumer):
    assert "using the build in" in consumer.configure()
    assert "using the build in" in consumer.configure("other")


def test_options_file_names_no_directory(consumer):
    options = consumer.wanted_options().read_text()
    assert consumer.root.name not in options
    lines = options.splitlines()
    assert lines == sorted(lines)
    keys = {line.partition("=")[0] for line in lines}
    assert keys >= {
        "ARROW_TAG",
        "ARROW_PARQUET",
        "CMAKE_CXX_COMPILER_ID",
        "CMAKE_CXX_COMPILER_VERSION",
        "CMAKE_C_COMPILER_ID",
        "CMAKE_C_COMPILER_VERSION",
        "CMAKE_SYSTEM_PROCESSOR",
    }
    # The hook depends on the CMake version and does not change the libraries.
    assert not keys & {
        "BOOST_LOCALE_HOOK",
        "CMAKE_CXX_COMPILER",
        "CMAKE_C_COMPILER",
        "CMAKE_INSTALL_PREFIX",
    }


def test_prefix_without_an_options_file_is_rebuilt(consumer):
    (consumer.prefix / OPTIONS_FILE).unlink()
    line = consumer.configure()
    assert "building into" in line
    assert f"no {OPTIONS_FILE}" in line


def test_prefix_with_other_options_is_rebuilt_and_they_are_named(consumer):
    options = consumer.prefix / OPTIONS_FILE
    options.write_text(options.read_text().replace("ARROW_WITH_LZ4=ON", "ARROW_WITH_LZ4=OFF"))
    line = consumer.configure()
    assert "building into" in line
    assert "ARROW_WITH_LZ4=OFF" in line
    assert "ARROW_WITH_LZ4=ON" in line
    assert "ARROW_WITH_ZSTD" not in line


@pytest.mark.parametrize("stale", [True, False], ids=["other options", "no options file"])
def test_rejected_prefix_undoes_a_finished_build(consumer, stale):
    """ExternalProject would otherwise take its own stamps for a finished build."""
    options = consumer.prefix / OPTIONS_FILE
    if stale:
        options.write_text("ARROW_TAG=other\n")
    else:
        options.unlink()
    consumer.stamp("discard_previous").touch()
    consumer.stamp("install").touch()
    consumer.configure()
    assert not consumer.stamp("discard_previous").exists()
    assert not consumer.stamp("install").exists()


def test_interrupted_build_is_resumed(consumer):
    """A rebuild that has started but not installed keeps what it has compiled."""
    (consumer.prefix / OPTIONS_FILE).unlink()
    consumer.stamp("discard_previous").touch()
    consumer.configure()
    assert consumer.stamp("discard_previous").exists()


@pytest.mark.parametrize("first_failure", ["build", "install"])
def test_install_interrupted_after_another_tree_built_leaves_no_options_file(
    consumer, first_failure
):
    """The other tree's options file must not vouch for a partly replaced install.

    A tree resumes at the step that failed, so one that failed in its install before
    the other tree finished must still remove the file on its next attempt.
    """
    sources = consumer.use_fake_arrow_sources()
    options = consumer.prefix / OPTIONS_FILE
    options.unlink()
    consumer.configure()
    consumer.configure("other")

    (sources / f"fail-{first_failure}").touch()
    assert consumer.build().returncode != 0
    assert consumer.stamp("discard_previous").exists()
    assert consumer.stamp("build").exists() == (first_failure == "install")
    assert not consumer.stamp("install").exists()

    (sources / f"fail-{first_failure}").unlink()
    result = consumer.build("other")
    assert result.returncode == 0, result.stdout + result.stderr
    assert options.read_text() == consumer.wanted_options("other").read_text()

    (sources / "fail-install").touch()
    assert consumer.build().returncode != 0
    assert consumer.stamp("build").exists()
    assert not consumer.stamp("install").exists()
    assert not options.exists()
    assert f"no {OPTIONS_FILE}" in consumer.configure("third")

    (sources / "fail-install").unlink()
    result = consumer.build()
    assert result.returncode == 0, result.stdout + result.stderr
    assert options.read_text() == consumer.wanted_options().read_text()


def test_finished_build_is_not_installed_again(consumer):
    sources = consumer.use_fake_arrow_sources()
    (consumer.prefix / OPTIONS_FILE).unlink()
    consumer.configure()
    result = consumer.build()
    assert result.returncode == 0, result.stdout + result.stderr

    (sources / "fail-install").touch()
    result = consumer.build()
    assert result.returncode == 0, result.stdout + result.stderr
