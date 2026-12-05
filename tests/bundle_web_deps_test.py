# Copyright (C) 2026 AmplifyP Contributors
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Unit tests for scripts/bundle_web_deps.py."""

from __future__ import annotations

import hashlib
import importlib.util
import io
import json
import stat
import sys
import tarfile
import tomllib
from pathlib import Path
from types import ModuleType
from unittest.mock import patch

import pytest

_PYODIDE_VERSION = "314.0.7"
_MSGPACK_WHEEL = "msgpack-1.1.2-cp314-cp314-pyemscripten_2026_0_wasm32.whl"


class _FakeDistribution:
    """Minimal Distribution stub for testing bundler validation paths."""

    def __init__(
        self,
        version: str,
        files: list[Path],
        base_dir: Path,
        requires: list[str] | None = None,
    ) -> None:
        self.version = version
        self.files = files
        self._base_dir = base_dir
        self.requires = requires or []

    def locate_file(self, path: Path) -> Path:
        return self._base_dir / path


def _load_bundle_module() -> ModuleType:
    script_path = (
        Path(__file__).resolve().parent.parent
        / "scripts"
        / "bundle_web_deps.py"
    )
    spec = importlib.util.spec_from_file_location(
        "bundle_web_deps", script_path
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["bundle_web_deps"] = module
    spec.loader.exec_module(module)
    return module


def _create_app_archive(path: Path, requirements: list[str]) -> None:
    with tarfile.open(path, "w:gz") as tar:
        main_bytes = b"print('hello')\n"
        main_info = tarfile.TarInfo(name="main.py")
        main_info.size = len(main_bytes)
        tar.addfile(main_info, io.BytesIO(main_bytes))

        req_bytes = "".join(f"{r}\n" for r in requirements).encode("utf-8")
        req_info = tarfile.TarInfo(name="requirements.txt")
        req_info.size = len(req_bytes)
        tar.addfile(req_info, io.BytesIO(req_bytes))


def _msgpack_lock_entry(wheel_bytes: bytes) -> dict[str, object]:
    return {
        "name": "msgpack",
        "version": "1.1.2",
        "file_name": _MSGPACK_WHEEL,
        "sha256": hashlib.sha256(wheel_bytes).hexdigest(),
        "depends": [],
    }


def _setup_mock_dist(
    tmp_path: Path,
    requirements: list[str],
    *,
    lock_packages: dict[str, dict[str, object]] | None = None,
    cached_wheels: dict[str, bytes] | None = None,
) -> tuple[Path, Path, Path]:
    """Create a mock published dist/ directory and optional wheel cache."""
    dist_dir = tmp_path / "dist"
    pyodide_dir = dist_dir / "pyodide"
    cache_root = tmp_path / "cache"
    pyodide_dir.mkdir(parents=True)

    for filename, payload in (cached_wheels or {}).items():
        cached_file = cache_root / _PYODIDE_VERSION / filename
        cached_file.parent.mkdir(parents=True, exist_ok=True)
        cached_file.write_bytes(payload)

    (pyodide_dir / "package.json").write_text(
        json.dumps({"version": _PYODIDE_VERSION}), encoding="utf-8"
    )
    (pyodide_dir / "pyodide-lock.json").write_text(
        json.dumps(
            {
                "info": {"python": "3.14.2"},
                "packages": lock_packages or {},
            }
        ),
        encoding="utf-8",
    )

    archive_path = dist_dir / "app.tar.gz"
    _create_app_archive(archive_path, requirements)
    return dist_dir, pyodide_dir, cache_root


def test_bundle_web_dependencies_real_project_deps(tmp_path: Path) -> None:
    """Verify bundling resolves flet/pyyaml/repath/six and cached msgpack."""
    mod = _load_bundle_module()
    pyproject_path = Path(__file__).resolve().parent.parent / "pyproject.toml"
    with pyproject_path.open("rb") as f:
        project_deps: list[str] = tomllib.load(f)["project"]["dependencies"]

    wheel_bytes = b"fake-msgpack-wasm-wheel-bytes"
    dist_dir, pyodide_dir, cache_root = _setup_mock_dist(
        tmp_path,
        project_deps,
        lock_packages={
            "msgpack": _msgpack_lock_entry(wheel_bytes),
            "pyyaml": {
                "name": "pyyaml",
                "version": "6.0.3",
                "file_name": "pyyaml-6.0.3-cp314-wasm32.whl",
                "sha256": "deadbeef",
                "depends": [],
            },
        },
        cached_wheels={_MSGPACK_WHEEL: wheel_bytes},
    )

    archive_path = dist_dir / "app.tar.gz"
    index_path = dist_dir / "index.html"
    index_path.write_text(
        '<script>flet.pyodideUrl="pyodide/pyodide.mjs";</script>\n',
        encoding="utf-8",
    )

    mod.bundle_web_dependencies(dist_dir, cache_root=cache_root)

    # Local pyodideUrl should be patched to a valid relative ES module specifier
    assert 'flet.pyodideUrl="./pyodide/pyodide.mjs";' in index_path.read_text(
        "utf-8"
    )

    # msgpack wheel should be copied into dist/pyodide/
    bundled_msgpack = pyodide_dir / _MSGPACK_WHEEL
    assert bundled_msgpack.is_file()
    assert bundled_msgpack.read_bytes() == wheel_bytes

    # Repacked archive should be world-readable (0o644 on POSIX; 0o666 on NTFS)
    mode = stat.S_IMODE(archive_path.stat().st_mode)
    if sys.platform != "win32":
        assert mode == 0o644
    else:
        assert mode & 0o444 == 0o444

    with tarfile.open(archive_path, "r:gz") as tar:
        names = set(tar.getnames())
        assert "main.py" in names
        assert "__pypackages__/flet/__init__.py" in names
        assert "__pypackages__/repath.py" in names
        assert "__pypackages__/six.py" in names
        assert "__pypackages__/yaml/__init__.py" in names
        # Native binaries and bytecode must never enter __pypackages__/
        assert not any(
            n.endswith((".so", ".pyd", ".pyc", ".pyo")) for n in names
        )
        # No runtime requirements remain since msgpack is auto-loaded
        req_file = tar.extractfile("requirements.txt")
        assert req_file is not None
        assert req_file.read().decode("utf-8").strip() == ""

    # Second invocation must reject already-bundled archive without deleting it
    with pytest.raises(RuntimeError, match="already bundled"):
        mod.bundle_web_dependencies(dist_dir, cache_root=cache_root)

    with tarfile.open(archive_path, "r:gz") as tar:
        names_after = set(tar.getnames())
        assert "__pypackages__/flet/__init__.py" in names_after
        assert "__pypackages__/yaml/__init__.py" in names_after


def test_bundle_web_dependencies_rejects_unverified_native_wrapper_pkg(
    tmp_path: Path,
) -> None:
    """Reject unverified native packages even when Python wrappers exist."""
    mod = _load_bundle_module()
    dist_dir, _pyodide_dir, cache_root = _setup_mock_dist(
        tmp_path, ["fake-pillow==13.0.0"]
    )

    wrapper_file = tmp_path / "PIL" / "Image.py"
    wrapper_file.parent.mkdir(parents=True)
    wrapper_file.write_text("# wrapper requiring _imaging\n", encoding="utf-8")

    fake_dist = _FakeDistribution(
        version="13.0.0",
        files=[Path("PIL/Image.py"), Path("PIL/_imaging.so")],
        base_dir=tmp_path,
    )
    with (
        patch("importlib.metadata.distribution", return_value=fake_dist),
        pytest.raises(RuntimeError, match="no verified pure-Python fallback"),
    ):
        mod.bundle_web_dependencies(dist_dir, cache_root=cache_root)


def test_bundle_web_dependencies_rejects_host_version_mismatch(
    tmp_path: Path,
) -> None:
    """Reject copying host files when installed version violates archive pin."""
    mod = _load_bundle_module()
    dist_dir, _pyodide_dir, cache_root = _setup_mock_dist(
        tmp_path, ["pyyaml==9.9.9"]
    )

    with pytest.raises(RuntimeError, match="does not satisfy required"):
        mod.bundle_web_dependencies(dist_dir, cache_root=cache_root)


def test_bundle_web_dependencies_pyodide_wheel_independent_of_host_version(
    tmp_path: Path,
) -> None:
    """Select compatible Pyodide wheel regardless of host package version."""
    mod = _load_bundle_module()
    wheel_bytes = b"fake-msgpack-wasm-wheel"
    dist_dir, pyodide_dir, cache_root = _setup_mock_dist(
        tmp_path,
        ["msgpack==1.1.2"],
        lock_packages={"msgpack": _msgpack_lock_entry(wheel_bytes)},
        cached_wheels={_MSGPACK_WHEEL: wheel_bytes},
    )

    fake_dist = _FakeDistribution(
        version="1.0.0",
        files=[Path("msgpack/_cmsgpack.so")],
        base_dir=tmp_path,
    )
    with patch("importlib.metadata.distribution", return_value=fake_dist):
        mod.bundle_web_dependencies(dist_dir, cache_root=cache_root)

    assert (pyodide_dir / _MSGPACK_WHEEL).read_bytes() == wheel_bytes


def test_ensure_pyodide_wheel_rejects_sha256_mismatch(tmp_path: Path) -> None:
    """Verify corrupted downloads fail SHA-256 verification."""
    mod = _load_bundle_module()
    pyodide_dir = tmp_path / "pyodide"
    cache_dir = tmp_path / "cache"
    pyodide_dir.mkdir()

    pkg_entry = {
        "name": "msgpack",
        "version": "1.1.2",
        "file_name": "msgpack-1.1.2-cp314-wasm32.whl",
        "sha256": "0" * 64,
    }

    with (
        patch(
            "urllib.request.urlopen",
            return_value=io.BytesIO(b"corrupted-bytes"),
        ),
        pytest.raises(RuntimeError, match="SHA-256 mismatch"),
    ):
        mod._ensure_pyodide_wheel(
            pkg_entry, _PYODIDE_VERSION, pyodide_dir, cache_dir
        )


def test_bundle_fallback_symbol_fonts_extracts_and_caches(
    tmp_path: Path,
) -> None:
    """Extract Noto Sans Symbols paths from main.dart.js and reuse cache."""
    mod = _load_bundle_module()
    dist_dir = tmp_path / "dist"
    font_cache_dir = tmp_path / "font_cache"
    dist_dir.mkdir()

    rel_a = "notosanssymbols/v43/sample_a.woff2"
    rel_b = "notosanssymbols2/v24/sample_b.woff2"
    (dist_dir / "main.dart.js").write_text(
        f'var fonts = ["{rel_a}", "{rel_b}", "{rel_a}", '
        '"notosanssc/v37/ignored_cjk.woff2"];',
        encoding="utf-8",
    )

    with patch(
        "urllib.request.urlopen",
        side_effect=lambda url, timeout=60: io.BytesIO(f"bytes:{url}".encode()),
    ) as mock_open:
        count = mod._bundle_fallback_symbol_fonts(dist_dir, font_cache_dir)

    assert count == 2
    assert mock_open.call_count == 2
    assert (dist_dir / "assets" / "fonts" / rel_a).read_bytes() == (
        f"bytes:https://fonts.gstatic.com/s/{rel_a}".encode()
    )
    assert (dist_dir / "assets" / "fonts" / rel_b).read_bytes() == (
        f"bytes:https://fonts.gstatic.com/s/{rel_b}".encode()
    )
    assert not (dist_dir / "assets" / "fonts" / "notosanssc" / "v37").exists()

    # Second run into a fresh dist/ should reuse cached fonts with zero network
    dist_dir_2 = tmp_path / "dist2"
    dist_dir_2.mkdir()
    (dist_dir_2 / "main.dart.js").write_text(f'"{rel_b}"', encoding="utf-8")
    with patch(
        "urllib.request.urlopen",
        side_effect=AssertionError("should not download when cached"),
    ):
        assert (
            mod._bundle_fallback_symbol_fonts(dist_dir_2, font_cache_dir) == 1
        )
    assert (dist_dir_2 / "assets" / "fonts" / rel_b).is_file()


def test_read_pyodide_metadata_fallbacks_and_errors(tmp_path: Path) -> None:
    """Cover _default_cache_root, lockfile error, info fallback, and main()."""
    mod = _load_bundle_module()

    assert (
        mod._default_cache_root() == Path.home() / ".flet" / "cache" / "pyodide"
    )

    missing_dir = tmp_path / "missing"
    missing_dir.mkdir()
    with pytest.raises(FileNotFoundError, match="Expected Pyodide lockfile"):
        mod._read_pyodide_metadata(missing_dir)

    # Fallback to info.version when package.json is absent
    info_only_dir = tmp_path / "info_only"
    info_only_dir.mkdir()
    (info_only_dir / "pyodide-lock.json").write_text(
        json.dumps(
            {
                "info": {"python": "3.14.0", "version": "0.29.3"},
                "packages": {},
            }
        ),
        encoding="utf-8",
    )
    pyodide_ver, python_ver, pkgs = mod._read_pyodide_metadata(info_only_dir)
    assert pyodide_ver == "0.29.3"
    assert python_ver == "3.14.0"
    assert pkgs == {}

    # Error when neither package.json nor info.version provides a version
    no_ver_dir = tmp_path / "no_ver"
    no_ver_dir.mkdir()
    (no_ver_dir / "pyodide-lock.json").write_text(
        json.dumps({"info": {"python": "3.14.0"}, "packages": {}}),
        encoding="utf-8",
    )
    with pytest.raises(
        RuntimeError, match="Could not determine Pyodide version"
    ):
        mod._read_pyodide_metadata(no_ver_dir)

    # CLI main() delegates to bundle_web_dependencies with resolved dist_dir
    with (
        patch.object(sys, "argv", ["bundle_web_deps.py", str(tmp_path)]),
        patch.object(mod, "bundle_web_dependencies") as mock_bundle,
    ):
        mod.main()
        mock_bundle.assert_called_once_with(tmp_path.resolve())


def test_bundle_web_deps_edge_cases_and_errors(tmp_path: Path) -> None:
    """Cover remaining branches in scripts/bundle_web_deps.py."""
    mod = _load_bundle_module()

    # 1. Missing app.tar.gz
    empty_dist = tmp_path / "empty_dist"
    empty_dist.mkdir()
    with pytest.raises(FileNotFoundError, match="Expected web archive"):
        mod.bundle_web_dependencies(empty_dist)

    # 2. _resolve_emscripten_graph: skipped marker, extras, unconditional dep
    env = mod._make_emscripten_env("3.14.2")
    dep_a = _FakeDistribution(
        version="1.0.0",
        files=[],
        base_dir=tmp_path,
        requires=[
            "dep-b>=1.0",
            'dep-c>=1.0; extra == "myextra"',
            'dep-win>=1.0; sys_platform == "win32"',
        ],
    )
    dep_leaf = _FakeDistribution(version="1.0.0", files=[], base_dir=tmp_path)

    def _fake_dist(name: str) -> _FakeDistribution:
        return dep_a if name.lower() == "pkg-a" else dep_leaf

    with patch("importlib.metadata.distribution", side_effect=_fake_dist):
        resolved = mod._resolve_emscripten_graph(
            [
                'ignored-win==1.0; sys_platform == "win32"',
                "pkg-a[myextra]==1.0.0",
                "pkg-a[myextra]>=1.0.0",
            ],
            env,
        )
    assert set(resolved.keys()) == {"pkg-a", "dep-b", "dep-c"}

    # 3. _ensure_pyodide_wheel: invalid name, existing dest, non-HTTPS, valid
    pyodide_dir = tmp_path / "pyodide"
    cache_dir = tmp_path / "cache"
    pyodide_dir.mkdir()

    with pytest.raises(RuntimeError, match="Invalid wheel entry"):
        mod._ensure_pyodide_wheel(
            {"file_name": "bad.tar.gz"},
            _PYODIDE_VERSION,
            pyodide_dir,
            cache_dir,
        )

    wheel_bytes = b"valid-wheel-payload"
    wheel_sha = hashlib.sha256(wheel_bytes).hexdigest()
    valid_entry = {
        "name": "numpy",
        "version": "2.0.0",
        "file_name": "numpy-2.0.0-cp314-wasm32.whl",
        "sha256": wheel_sha,
        "depends": ["missing-dep"],
    }

    # Non-HTTPS URL check
    with (
        patch.object(
            mod, "_CDN_WHEEL_URL", "http://insecure/{version}/{filename}"
        ),
        pytest.raises(ValueError, match="Refusing non-HTTPS wheel URL"),
    ):
        mod._ensure_pyodide_wheel(
            valid_entry, _PYODIDE_VERSION, pyodide_dir, cache_dir
        )

    # Valid download path
    with patch(
        "urllib.request.urlopen",
        return_value=io.BytesIO(wheel_bytes),
    ):
        dest = mod._ensure_pyodide_wheel(
            valid_entry, _PYODIDE_VERSION, pyodide_dir, cache_dir
        )
    assert dest.read_bytes() == wheel_bytes

    # Already exists in dest_path with matching sha256
    assert (
        mod._ensure_pyodide_wheel(
            valid_entry, _PYODIDE_VERSION, pyodide_dir, cache_dir
        )
        == dest
    )

    # 4. _ensure_pyodide_package_tree: already downloaded & missing dependency
    downloaded = {"already-done"}
    mod._ensure_pyodide_package_tree(
        "already-done", {}, _PYODIDE_VERSION, pyodide_dir, cache_dir, downloaded
    )
    with pytest.raises(RuntimeError, match="missing dependency 'missing-dep'"):
        mod._ensure_pyodide_package_tree(
            "numpy",
            {"numpy": valid_entry},
            _PYODIDE_VERSION,
            pyodide_dir,
            cache_dir,
            downloaded,
        )

    # 5. _repack_app_archive: directory member & exception cleanup
    dir_archive = tmp_path / "dir_app.tar.gz"
    with tarfile.open(dir_archive, "w:gz") as tar:
        dir_info = tarfile.TarInfo(name="subdir")
        dir_info.type = tarfile.DIRTYPE
        tar.addfile(dir_info)
    mod._repack_app_archive(dir_archive, {}, ["numpy==2.0.0"])

    with (
        patch("os.replace", side_effect=OSError("disk full")),
        pytest.raises(OSError, match="disk full"),
    ):
        mod._repack_app_archive(dir_archive, {}, [])

    # 6. _bundle_fallback_symbol_fonts: no match, existing, non-HTTPS, error
    font_dist = tmp_path / "font_dist"
    font_dist.mkdir()
    (font_dist / "main.dart.js").write_text("var x = 1;", encoding="utf-8")
    assert mod._bundle_fallback_symbol_fonts(font_dist, tmp_path / "fc") == 0

    rel_font = "notosanssymbols/v43/test.woff2"
    (font_dist / "main.dart.js").write_text(f'"{rel_font}"', encoding="utf-8")
    with (
        patch.object(mod, "_GSTATIC_FONT_URL", "http://insecure/{rel_path}"),
        pytest.raises(ValueError, match="Refusing non-HTTPS font URL"),
    ):
        mod._bundle_fallback_symbol_fonts(font_dist, tmp_path / "fc")

    with (
        patch("urllib.request.urlopen", side_effect=OSError("network err")),
        pytest.raises(OSError, match="network err"),
    ):
        mod._bundle_fallback_symbol_fonts(font_dist, tmp_path / "fc")

    existing_font = font_dist / "assets" / "fonts" / rel_font
    existing_font.parent.mkdir(parents=True)
    existing_font.write_bytes(b"already-here")
    assert mod._bundle_fallback_symbol_fonts(font_dist, tmp_path / "fc") == 1

    # 7. bundle_web_dependencies: non-autoloaded Pyodide wheel & no Python files
    dist_dir2, _pyodide_dir2, cache_root2 = _setup_mock_dist(
        tmp_path / "case_np",
        ["numpy==2.0.0"],
        lock_packages={
            "numpy": {
                "name": "numpy",
                "version": "2.0.0",
                "file_name": "numpy-2.0.0-cp314-wasm32.whl",
                "sha256": wheel_sha,
                "depends": [],
            },
            "msgpack": _msgpack_lock_entry(wheel_bytes),
        },
        cached_wheels={
            "numpy-2.0.0-cp314-wasm32.whl": wheel_bytes,
            _MSGPACK_WHEEL: wheel_bytes,
        },
    )
    fake_np = _FakeDistribution(
        version="2.0.0",
        files=[Path("numpy/_core.so")],
        base_dir=tmp_path,
    )
    with patch("importlib.metadata.distribution", return_value=fake_np):
        mod.bundle_web_dependencies(dist_dir2, cache_root=cache_root2)
    with tarfile.open(dist_dir2 / "app.tar.gz", "r:gz") as tar:
        req_f = tar.extractfile("requirements.txt")
        assert req_f is not None
        assert req_f.read().decode("utf-8").strip() == "numpy==2.0.0"

    dist_dir3, _pyodide_dir3, cache_root3 = _setup_mock_dist(
        tmp_path / "case_nopy",
        ["empty-pkg==1.0.0"],
    )
    empty_pkg = _FakeDistribution(
        version="1.0.0",
        files=[Path("empty_pkg/README.txt")],
        base_dir=tmp_path,
    )
    with (
        patch("importlib.metadata.distribution", return_value=empty_pkg),
        pytest.raises(RuntimeError, match="no Python files found"),
    ):
        mod.bundle_web_dependencies(dist_dir3, cache_root=cache_root3)
