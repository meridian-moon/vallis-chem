"""OpenEye runtime setup shared by every ``vallis.chem`` extension module.

The extensions and ``libvallis_chem`` link the shared OpenEye libraries of the
``openeye-toolkits`` wheel by their versioned file names. Before any extension
is imported, :func:`prepare` makes those libraries loadable: it registers the
wheel's DLL directory on Windows, creates expected-name aliases in a per-user
cache when the installed toolkit's file names have drifted from the build's,
preloads the expected libraries, loads the extensions from that cache when
aliases were needed, and warns when the runtime toolkit version differs from
the build's.

Nothing here imports ``openeye.oechem`` or ``openeye.libs``: the wheel's
library directory is found on the filesystem, so importing a ``vallis``
package leaves OpenEye unimported until the caller imports it.
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.machinery
import importlib.util
import os
import re
import shutil
import sys
import warnings
from collections.abc import Iterable, Sequence
from importlib import metadata
from pathlib import Path
from types import ModuleType
from typing import Any

# Packages whose runtime is already prepared. Every extension of a package
# shares one _build_info and one library set, so the work is done once.
_PREPARED: set[str] = set()

# Windows DLL search-path registrations. Held for the life of the process
# because dropping a handle unregisters the directory again.
_OPENEYE_DLL_DIRECTORIES: list[Any] = []


def prepare(
    package: str,
    package_dir: Path,
    extension_modules: Sequence[str],
) -> None:
    """Make the OpenEye runtime loadable for a package's extension modules.

    Runs, in order, the DLL-directory, library-compatibility, preload,
    cached-extension and OpenEye-version steps. Extension modules whose file
    is absent from ``package_dir`` are skipped. A second call for the same
    ``package`` does nothing.

    :param package: Dotted name of the package that holds the extensions and
        its ``_build_info`` module, e.g. ``"vallis.chem"``.
    :param package_dir: Directory of that package.
    :param extension_modules: Extension module names within the package,
        e.g. ``["_io_ext", "_health_ext"]``.
    :raises ImportError: When a compatible OpenEye library cannot be found or
        the alias cache cannot be prepared.
    """
    if package in _PREPARED:
        return

    package_dir = Path(package_dir)
    extension_paths: dict[str, Path] = {}
    for module_name in extension_modules:
        extension_path = _find_extension_module_path(package_dir, module_name)
        if extension_path is not None:
            extension_paths[module_name] = extension_path

    build_info = _load_build_info(package)

    _add_openeye_dll_directory(build_info)
    preload_paths, cache_dir = _ensure_library_compat(
        build_info, extension_paths.values()
    )
    _preload_shared_libs(build_info, preload_paths)
    _preload_bundled_libs(package, package_dir)
    if cache_dir is not None:
        for module_name, extension_path in extension_paths.items():
            _load_cached_extension(
                package, package_dir, module_name, extension_path, cache_dir
            )
    _check_openeye_version(package, build_info)

    _PREPARED.add(package)


def _load_build_info(package: str) -> ModuleType | None:
    """Return the package's generated ``_build_info`` module, if any.

    :param package: Dotted package name.
    :returns: The module, or ``None`` when the package has not been built.
    """
    try:
        return importlib.import_module(f"{package}._build_info")
    except ImportError:
        return None


def _is_shared(build_info: ModuleType | None) -> bool:
    """Return whether the build linked the shared OpenEye libraries."""
    return getattr(build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") == "SHARED"


def _build_expected_libs(build_info: ModuleType | None) -> list[str]:
    """Return the shared OpenEye library file names recorded at build time."""
    return _runtime_shared_library_names(
        getattr(build_info, "OPENEYE_EXPECTED_LIBS", [])
    )


def _user_cache_root() -> Path:
    """Return the per-user cache root for OpenEye compatibility aliases."""
    cache_home = os.environ.get("XDG_CACHE_HOME")
    if cache_home:
        return Path(cache_home) / "vallis"
    return Path.home() / ".cache" / "vallis"


def _runtime_openeye_version() -> str:
    """Return the installed OpenEye toolkit distribution version if available."""
    try:
        return metadata.version("openeye-toolkits")
    except metadata.PackageNotFoundError:
        return "unknown"


def _cache_key(
    oe_lib_dir: str,
    expected_libs: Iterable[str],
    build_version: str | None,
    runtime_version: str | None,
) -> str:
    """Build a stable cache key for one OpenEye runtime library set."""
    key_data = "\n".join(
        [
            os.path.realpath(oe_lib_dir),
            build_version or "unknown",
            runtime_version or "unknown",
            *sorted(expected_libs),
        ]
    )
    return hashlib.sha256(key_data.encode("utf-8")).hexdigest()[:16]


def _runtime_shared_library_names(lib_names: Iterable[str]) -> list[str]:
    """Return filenames that can participate in runtime dynamic loading."""
    return [
        lib_name
        for lib_name in lib_names
        if ".so" in lib_name or lib_name.endswith((".dylib", ".dll"))
    ]


def _is_openeye_runtime_library_name(lib_name: str) -> bool:
    """Return whether a dependency belongs to the OpenEye runtime set."""
    return lib_name.startswith(("liboe", "libzstd."))


def _find_openeye_runtime_lib_dir(expected_libs: Iterable[str] = ()) -> str | None:
    """Find the OpenEye runtime library directory without importing oechem."""
    search_locations: list[str] = []
    openeye_module = sys.modules.get("openeye")
    openeye_path = getattr(openeye_module, "__path__", None)
    if openeye_path is not None:
        search_locations.extend(openeye_path)

    if not search_locations:
        try:
            openeye_spec = importlib.util.find_spec("openeye")
        except (ImportError, ValueError):
            openeye_spec = None
        if (
            openeye_spec is not None
            and openeye_spec.submodule_search_locations is not None
        ):
            search_locations.extend(openeye_spec.submodule_search_locations)

    expected = set(_runtime_shared_library_names(expected_libs or ()))
    fallback_dir = None
    for package_root in search_locations:
        libs_root = Path(package_root) / "libs"
        if not libs_root.is_dir():
            continue

        # Importing openeye.libs eagerly imports oechem in some environments.
        # The runtime libraries are shipped below openeye/libs, so filesystem
        # discovery preserves the fresh-import condition.
        for root, _, files in os.walk(libs_root):
            file_set = set(files)
            if expected and expected.intersection(file_set):
                return root
            if fallback_dir is None and any(
                ".dylib" in lib_name or ".so" in lib_name or ".dll" in lib_name
                for lib_name in files
            ):
                fallback_dir = root

    return fallback_dir


def _library_family(lib_name: str) -> str | None:
    """Return the stable library family name for a versioned shared library."""
    match = re.match(r"(lib\w+?)(-[\d.]+)?(\.[\d.]*\w+)$", lib_name)
    if match is None:
        return None
    return match.group(1)


def _candidate_runtime_libraries(oe_lib_dir: str, expected_name: str) -> list[str]:
    """Find runtime libraries with the same family as an expected filename."""
    family = _library_family(expected_name)
    if family is None:
        return []
    candidates = []
    for file_name in os.listdir(oe_lib_dir):
        candidate_path = os.path.join(oe_lib_dir, file_name)
        if not os.path.isfile(candidate_path):
            continue
        if file_name.startswith((f"{family}-", f"{family}.")):
            candidates.append(candidate_path)
    return sorted(candidates)


def _compatible_library_path(oe_lib_dir: str, expected_name: str) -> tuple[str, bool]:
    """Return a runtime library path and whether it needs an expected-name alias."""
    exact_path = os.path.join(oe_lib_dir, expected_name)
    if os.path.isfile(exact_path):
        return exact_path, False

    candidates = _candidate_runtime_libraries(oe_lib_dir, expected_name)
    if len(candidates) != 1:
        candidate_names = ", ".join(os.path.basename(path) for path in candidates)
        raise ImportError(
            f"Could not find a compatible OpenEye runtime library for "
            f"{expected_name!r} in {oe_lib_dir!r}. "
            f"Candidates: {candidate_names or 'none'}."
        )
    return candidates[0], True


def _extension_runtime_library_names(extension_path: Path) -> list[str]:
    """Return OpenEye runtime library names recorded by an extension."""
    if sys.platform == "darwin":
        return _mach_o_runtime_library_names(extension_path)
    if sys.platform.startswith("linux"):
        return _elf_runtime_library_names(extension_path)
    return []


def _mach_o_runtime_library_names(extension_path: Path) -> list[str]:
    """Return OpenEye dylib dependencies recorded in a Mach-O extension."""
    import subprocess

    try:
        result = subprocess.run(
            ["otool", "-L", str(extension_path)],
            check=True,
            capture_output=True,
            text=True,
        )
    except (FileNotFoundError, OSError, subprocess.CalledProcessError):
        return []

    dependencies = []
    for line in result.stdout.splitlines()[1:]:
        dependency = line.strip().split(" ", 1)[0]
        lib_name = os.path.basename(dependency)
        if _is_openeye_runtime_library_name(lib_name):
            dependencies.append(lib_name)
    return dependencies


def _elf_runtime_library_names(extension_path: Path) -> list[str]:
    """Return OpenEye shared-library dependencies recorded in an ELF extension."""
    import subprocess

    try:
        result = subprocess.run(
            ["readelf", "-d", str(extension_path)],
            check=True,
            capture_output=True,
            text=True,
        )
    except (FileNotFoundError, OSError, subprocess.CalledProcessError):
        return []

    dependencies = []
    for match in re.finditer(r"Shared library: \[(?P<name>[^\]]+)\]", result.stdout):
        lib_name = match.group("name")
        if _is_openeye_runtime_library_name(lib_name):
            dependencies.append(lib_name)
    return dependencies


def _ensure_cache_alias(cache_dir: Path, expected_name: str, target_path: str) -> Path:
    """Create or refresh an expected-name symlink in the user cache."""
    alias_path = cache_dir / expected_name
    if alias_path.is_symlink():
        if alias_path.resolve() == Path(target_path).resolve():
            return alias_path
        alias_path.unlink()
    elif alias_path.exists():
        raise ImportError(
            f"Cannot create OpenEye compatibility alias {alias_path}: "
            "a non-symlink file already exists at that path."
        )

    try:
        alias_path.symlink_to(target_path)
    except OSError as exc:
        raise ImportError(
            f"Could not create OpenEye compatibility alias "
            f"{alias_path} -> {target_path}: {exc}"
        ) from exc
    return alias_path


def _mirror_openeye_runtime_libs(oe_lib_dir: str, cache_dir: Path) -> None:
    """Mirror the full OpenEye runtime library set into the cache directory.

    Relocating an extension so its ``$ORIGIN`` can resolve name-drift aliases
    also drops the build-time RPATH entry that points at the OpenEye library
    directory. Transitive dependencies that are not recorded as direct
    dependencies of the extension (for example ``liboecuda``) would then be
    unresolvable from the cache. Mirroring every shared library from that
    directory reproduces the directory the dropped RPATH entry pointed at,
    restoring a complete, ``$ORIGIN``-local view of the runtime set.

    Symlinks are used rather than copies, so no library is loaded here and the
    global symbol namespace is left untouched; ``ld.so`` only resolves a
    mirrored library if the extension's dependency chain actually needs it.

    :param oe_lib_dir: The OpenEye runtime library directory to mirror.
    :param cache_dir: The user cache directory the extensions load from.
    """
    for file_name in sorted(os.listdir(oe_lib_dir)):
        if not _runtime_shared_library_names([file_name]):
            continue
        source_path = os.path.join(oe_lib_dir, file_name)
        if not os.path.isfile(source_path):
            continue
        _ensure_cache_alias(cache_dir, file_name, source_path)


def _ensure_library_compat(
    build_info: ModuleType | None,
    extension_paths: Iterable[Path],
) -> tuple[list[str], Path | None]:
    """Prepare compatibility aliases when OpenEye library filenames drift.

    A shared build records the exact versioned OpenEye library filenames
    (e.g., ``liboechem-4.3.0.1.dylib``). If the user upgrades
    openeye-toolkits, these filenames change and the dynamic linker fails to
    load the extensions.

    This creates expected-name aliases in a user-writable cache instead of
    mutating the installed package directory. When aliases are needed, the
    extensions are later loaded from the same cache directory so their
    ``$ORIGIN`` lookup can find those aliases.

    :param build_info: The package's ``_build_info`` module, or ``None``.
    :param extension_paths: Extension files whose recorded OpenEye
        dependencies join the expected set.
    :returns: The library paths to preload, and the cache directory the
        extensions must load from, or ``None`` when no alias was needed.
    :raises ImportError: When a library has no unique compatible candidate or
        the cache cannot be written.
    """
    if not _is_shared(build_info):
        return [], None

    expected_set = set(_build_expected_libs(build_info))
    for extension_path in extension_paths:
        expected_set.update(_extension_runtime_library_names(extension_path))
    expected_libs = sorted(expected_set)
    if not expected_libs:
        return [], None

    oe_lib_dir = _find_openeye_runtime_lib_dir(expected_libs)
    if oe_lib_dir is None or not os.path.isdir(oe_lib_dir):
        return [], None

    build_version = getattr(build_info, "OPENEYE_BUILD_VERSION", None)
    runtime_version = _runtime_openeye_version()
    cache_dir = (
        _user_cache_root()
        / "openeye-libs"
        / _cache_key(oe_lib_dir, expected_libs, build_version, runtime_version)
    )

    preload_paths = []
    needs_cached_origin = False
    for expected_name in expected_libs:
        actual_path, needs_alias = _compatible_library_path(oe_lib_dir, expected_name)
        if needs_alias:
            try:
                cache_dir.mkdir(parents=True, exist_ok=True)
            except OSError as exc:
                raise ImportError(
                    f"Could not create OpenEye compatibility cache directory "
                    f"{cache_dir}: {exc}"
                ) from exc
            alias_path = _ensure_cache_alias(cache_dir, expected_name, actual_path)
            preload_paths.append(str(alias_path))
            needs_cached_origin = True
        else:
            preload_paths.append(actual_path)

    if not needs_cached_origin:
        return preload_paths, None

    # The relocated extensions lose their build-time RPATH entry into the
    # OpenEye library directory, so mirror the full runtime set into the
    # cache to keep transitive dependencies (e.g. liboecuda) resolvable.
    _mirror_openeye_runtime_libs(oe_lib_dir, cache_dir)
    return preload_paths, cache_dir


def _extension_suffixes() -> tuple[str, ...]:
    """Return extension-module suffixes for the active Python interpreter."""
    return tuple(importlib.machinery.EXTENSION_SUFFIXES)


def _find_extension_module_path(package_dir: Path, module_name: str) -> Path | None:
    """Find an extension module's file in the package directory.

    :param package_dir: Directory of the package.
    :param module_name: Extension module name, e.g. ``"_io_ext"``.
    :returns: The file, or ``None`` when the extension is not built.
    """
    for suffix in _extension_suffixes():
        candidate = package_dir / f"{module_name}{suffix}"
        if candidate.is_file():
            return candidate
    # The dot keeps one module name from matching another it prefixes.
    for candidate in package_dir.glob(f"{module_name}.*"):
        if candidate.is_file() and str(candidate).endswith(_extension_suffixes()):
            return candidate
    return None


def _copy_if_stale(source_path: Path, target_path: Path) -> None:
    """Copy a file into the cache when size or mtime changed."""
    if (
        target_path.exists()
        and target_path.stat().st_size == source_path.stat().st_size
        and target_path.stat().st_mtime_ns == source_path.stat().st_mtime_ns
    ):
        return
    shutil.copy2(source_path, target_path)


def _copy_package_shared_sidecars(
    package_dir: Path, cache_dir: Path, extension_path: Path
) -> None:
    """Copy package-local shared library sidecars needed by cached extension."""
    for candidate in package_dir.iterdir():
        name = candidate.name
        if not candidate.is_file() or candidate == extension_path:
            continue
        if ".so" not in name and not name.endswith((".dylib", ".dll", ".pyd")):
            continue
        _copy_if_stale(candidate, cache_dir / name)


def _load_cached_extension(
    package: str,
    package_dir: Path,
    module_name: str,
    extension_path: Path,
    cache_dir: Path,
) -> ModuleType:
    """Load one extension from the alias cache under its package name.

    The copy in the cache resolves the expected-name aliases beside it through
    ``$ORIGIN``/``@loader_path``; ``libvallis_chem`` and the other sidecars are
    copied with it so they resolve the same way.

    :param package: Dotted package name.
    :param package_dir: Directory of the package.
    :param module_name: Extension module name within the package.
    :param extension_path: The extension's file in ``package_dir``.
    :param cache_dir: The alias cache directory.
    :returns: The module loaded from the cache, or the one already registered
        in ``sys.modules`` under the package name.
    :raises ImportError: When the cache cannot be written or the module fails
        to load.
    """
    qualified_name = f"{package}.{module_name}"
    if qualified_name in sys.modules:
        _bind_to_parent(package, module_name, sys.modules[qualified_name])
        return sys.modules[qualified_name]

    cached_extension_path = cache_dir / extension_path.name
    try:
        cache_dir.mkdir(parents=True, exist_ok=True)
        _copy_if_stale(extension_path, cached_extension_path)
        _copy_package_shared_sidecars(package_dir, cache_dir, extension_path)
    except OSError as exc:
        raise ImportError(
            f"Could not prepare cached {package} extension {module_name} "
            f"in {cache_dir}: {exc}"
        ) from exc

    spec = importlib.util.spec_from_file_location(qualified_name, cached_extension_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not create import spec for {cached_extension_path}")

    module = importlib.util.module_from_spec(spec)
    sys.modules[qualified_name] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(qualified_name, None)
        raise
    _bind_to_parent(package, module_name, module)
    return module


def _bind_to_parent(package: str, module_name: str, module: ModuleType) -> None:
    """Set ``module`` as an attribute of its parent package when it is missing.

    The import system does this after a normal import; a module loaded by hand
    does not get it, so ``package.module_name`` would raise ``AttributeError``.

    :param package: Dotted package name.
    :param module_name: Extension module name within the package.
    :param module: The loaded extension module.
    """
    parent = sys.modules.get(package)
    if parent is not None and not hasattr(parent, module_name):
        setattr(parent, module_name, module)


def _add_openeye_dll_directory(build_info: ModuleType | None) -> None:
    """Put the openeye-toolkits DLL directory on the Windows search path.

    Windows resolves an extension module's dependent DLLs from the directories
    registered with ``os.add_dll_directory``, plus the directory holding the
    ``.pyd`` itself, which CPython adds because it loads extensions with
    ``LOAD_WITH_ALTERED_SEARCH_PATH``. The ``openeye-toolkits`` wheel registers
    nothing: its ``openeye/libs/__init__.py`` is the same file on every
    platform and calls ``os.add_dll_directory`` nowhere. OpenEye's own
    extension modules resolve the toolkit DLLs only because they live in
    ``openeye/libs`` beside them. The ``vallis`` extensions live elsewhere, so
    they need the directory registered here, before anything imports them.

    A failure is swallowed rather than raised: the extension import that
    follows reports a missing dependency far more usefully than an ``OSError``
    naming only the directory.

    :param build_info: The package's ``_build_info`` module, or ``None``.
    """
    if sys.platform != "win32":
        return

    if not _is_shared(build_info):
        return

    oe_lib_dir = _find_openeye_runtime_lib_dir(_build_expected_libs(build_info))
    if oe_lib_dir is None or not os.path.isdir(oe_lib_dir):
        return

    try:
        _OPENEYE_DLL_DIRECTORIES.append(os.add_dll_directory(oe_lib_dir))
    except OSError:
        pass


def _preload_shared_libs(
    build_info: ModuleType | None, compat_preload_paths: Sequence[str]
) -> None:
    """Preload OpenEye shared libraries so the C extensions can find them.

    On Linux, the extension's RUNPATH (set at build time) normally handles
    dependency resolution, but preloading ensures libraries are available
    even if RUNPATH is stripped (e.g. by certain packaging tools).
    On macOS, @rpath references may not resolve without preloading.

    Only the libraries recorded in ``OPENEYE_EXPECTED_LIBS`` are loaded,
    and they are loaded with ``RTLD_GLOBAL`` so that cross-module C++
    symbol references resolve correctly. Loading the entire OpenEye
    library directory (which can contain 70+ unrelated shared objects)
    would pollute the global symbol namespace and cause segfaults in
    unrelated C extensions such as ``_sqlite3``.

    :param build_info: The package's ``_build_info`` module, or ``None``.
    :param compat_preload_paths: Paths chosen by the compatibility step; when
        empty, the expected libraries are taken from the OpenEye directory.
    """
    import ctypes

    if sys.platform not in ("linux", "darwin"):
        return

    if not _is_shared(build_info):
        return

    expected_libs = _build_expected_libs(build_info)
    if not expected_libs:
        return

    oe_lib_dir = _find_openeye_runtime_lib_dir(expected_libs)
    if oe_lib_dir is None or not os.path.isdir(oe_lib_dir):
        return

    paths = list(compat_preload_paths)
    if not paths:
        paths = [
            os.path.join(oe_lib_dir, lib_name)
            for lib_name in expected_libs
            if os.path.exists(os.path.join(oe_lib_dir, lib_name))
        ]

    for path in paths:
        if os.path.exists(path) or os.path.islink(path):
            try:
                ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
            except OSError:
                pass


def _preload_bundled_libs(package: str, package_dir: Path) -> None:
    """Preload libraries bundled by auditwheel from the .libs directory.

    auditwheel repair bundles non-manylinux dependencies (e.g. libraries
    from FetchContent or system packages) into a ``<distribution>.libs/``
    directory in site-packages. The bundled copies have hashed filenames
    and must be loaded before the C extension to satisfy its DT_NEEDED
    entries.

    Libraries may have inter-dependencies, so we do multiple passes
    until no new libraries can be loaded. Libraries are loaded without
    ``RTLD_GLOBAL`` to avoid polluting the global symbol namespace.

    :param package: Dotted package name; its distribution name is the same
        with dots replaced by underscores (``vallis_chem``).
    :param package_dir: Directory of the package.
    """
    import ctypes

    if sys.platform != "linux":
        return

    site_dir = Path(os.path.abspath(package_dir)).parents[package.count(".")]
    distribution = package.replace(".", "_")
    for libs_name in (f"{distribution}.libs", f".{distribution}.libs"):
        libs_dir = site_dir / libs_name
        if not libs_dir.is_dir():
            continue
        remaining = [
            str(libs_dir / file_name)
            for file_name in sorted(os.listdir(libs_dir))
            if ".so" in file_name
        ]
        while remaining:
            failed = []
            for lib_path in remaining:
                try:
                    ctypes.CDLL(lib_path)
                except OSError:
                    failed.append(lib_path)
            if len(failed) == len(remaining):
                break
            remaining = failed


def _check_openeye_version(package: str, build_info: ModuleType | None) -> None:
    """Warn when the runtime OpenEye version differs from the build's.

    :param package: Dotted package name, used to prefix the warnings.
    :param build_info: The package's ``_build_info`` module, or ``None``.
    """
    if not _is_shared(build_info):
        return

    build_version = getattr(build_info, "OPENEYE_BUILD_VERSION", None)
    if not build_version:
        return

    try:
        runtime_version = metadata.version("openeye-toolkits")
    except metadata.PackageNotFoundError:
        warnings.warn(
            f"{package}: openeye-toolkits package not found. "
            "Install with: pip install openeye-toolkits",
            ImportWarning,
        )
        return

    build_parts = build_version.split(".")[:2]
    runtime_parts = runtime_version.split(".")[:2]
    if build_parts != runtime_parts:
        warnings.warn(
            f"{package}: OpenEye version mismatch: built with "
            f"OpenEye Toolkits {build_version} but runtime has {runtime_version}. "
            "This may cause compatibility issues.",
            RuntimeWarning,
        )
