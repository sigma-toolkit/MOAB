import sys
import pytest
import importlib
from unittest import mock
from pathlib import Path
from pymoab import paths

# TODO: Uncomment the test below once DeprecationWarning is removed from paths.py
#def test_pymoab_core_base_path_importerror(monkeypatch):
#    """Test ImportError raised when PyMOAB is not installed and no core path is found."""
#    monkeypatch.setitem(sys.modules['pymoab.paths'].__dict__, '__path__', None)
#    with mock.patch("os.path.exists", return_value=False), \
#         mock.patch("sysconfig.get_path", return_value="/mock/path"):
#        with pytest.raises(ImportError, match="MOAB is not installed."):
#            importlib.reload(paths)

def test_pymoab_core_base_path_warning(monkeypatch):
    """Test warning when running PyMOAB from source directory without dev mode enabled."""

    monkeypatch.setitem(sys.modules["pymoab.paths"].__dict__, '__path__', ["/mock/source/pymoab"])

    with mock.patch("os.path.exists", side_effect=[False, True, True]), \
         mock.patch("sysconfig.get_path", return_value="/mock/source"), \
         pytest.warns(RuntimeWarning, match="It seems that PyMOAB is being run from its source directory"):
        importlib.reload(paths)

def test_get_paths_non_recursive():
    """Test get_paths with non-recursive file search."""
    result = paths.get_paths("include", "*", recursive=False)
    assert isinstance(result, list)

def test_get_paths_recursive():
    """Test get_paths with recursive file search."""
    result = paths.get_paths("include", "*", recursive=True)
    assert isinstance(result, list)

def test_get_include_path():
    """Test retrieval of include files and their path."""
    include, include_path = paths.get_include_path()
    assert isinstance(include, list)
    assert isinstance(include_path, list)

def test_get_core_libraries():
    """Test retrieval of core library files and their path."""
    lib, lib_path = paths.get_core_libraries()
    assert isinstance(lib, list)
    assert isinstance(lib_path, list)

@pytest.mark.parametrize("platform_value, expected_dir_name, expected_ext", [
    ("darwin", ".dylibs", "dylib"),
    ("linux", "MOAB.libs", "so"),
    ("linux", "pymoab.libs", "so"),
])
def test_get_extra_libraries_cross_platform(tmp_path, platform_value, expected_dir_name, expected_ext):
    """Simulate different platforms to test get_extra_libraries logic completely."""
    lib_dir = tmp_path / expected_dir_name
    lib_dir.mkdir()
    dummy_file = lib_dir / f"libdummy.{expected_ext}"
    dummy_file.write_text("mock")

    with mock.patch.object(paths, "__path__", [str(tmp_path)]):
        with mock.patch("sys.platform", new=platform_value):
            extra_libs, extra_lib_path = paths.get_extra_libraries()

            assert isinstance(extra_libs, list)
            if extra_lib_path:
                assert isinstance(extra_lib_path, str)
                assert dummy_file in map(Path, extra_libs)
                assert extra_lib_path == str(lib_dir)
            else:
                assert extra_libs == []

def test_get_extra_libraries_missing_dir():
    """Test get_extra_libraries when expected directories are missing."""
    with mock.patch.object(paths, "__path__", ["/nonexistent/fakepath"]):
        extra_libs, extra_lib_path = paths.get_extra_libraries()
        assert extra_libs == []
        assert extra_lib_path == []

def test_get_extra_libraries_no_match(tmp_path):
    """Ensure get_extra_libraries returns empty if no known lib dirs exist."""
    isolated_path = tmp_path / "nothing_here"
    isolated_path.mkdir()

    with mock.patch.object(paths, "__path__", [str(isolated_path)]):
        extra_libs, extra_lib_path = paths.get_extra_libraries()
        assert extra_libs == []
        assert extra_lib_path == []
