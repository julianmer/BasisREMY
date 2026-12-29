####################################################################################################
#                                    test_packaging_smoke.py                                       #
####################################################################################################
#                                                                                                  #
# Purpose: Minimal packaging smoke tests for the ``basisremy`` console entry point.                #
#                                                                                                  #
#          These verify that the package imports, the CLI entry point is wired correctly, and the  #
#          application can initialize far enough to catch import/path errors -- without launching  #
#          the long-running GUI.                                                                   #
#                                                                                                  #
####################################################################################################

import importlib
import importlib.metadata as md

import pytest


def test_launcher_module_imports():
    """The package entry module imports and exposes a callable ``main``."""
    launcher = importlib.import_module("basisremy.__main__")
    assert callable(launcher.main)
    assert callable(launcher._prepare_runtime)
    assert callable(launcher._load_application)


def test_project_root_is_resolvable():
    """The launcher can locate a project root containing the package and externals."""
    launcher = importlib.import_module("basisremy.__main__")
    root = launcher._find_project_root()
    assert (root / "basisremy").is_dir()
    assert (root / "externals").is_dir()


def test_console_entry_point_registered():
    """The ``basisremy`` console script points at ``basisremy.__main__:main``.

    Skipped when the project is not installed (e.g. running pytest against a
    bare source checkout without ``uv sync`` / ``pip install``).
    """
    try:
        eps = md.entry_points(group="console_scripts")
    except TypeError:  # Python < 3.10 selection API
        eps = md.entry_points().get("console_scripts", [])

    match = {ep.name: ep.value for ep in eps}
    if "basisremy" not in match:
        pytest.skip("Project not installed; entry point unavailable.")
    assert match["basisremy"] == "basisremy.__main__:main"


def test_application_class_loads():
    """The GUI application class imports without opening a window.

    This exercises the full import chain (basisremy.gui -> core -> backends ->
    externals) so packaging/path regressions are caught early. It is skipped
    only when the NiceGUI toolkit itself is unavailable in the test environment.
    """
    launcher = importlib.import_module("basisremy.__main__")
    launcher._prepare_runtime()
    try:
        app_cls = launcher._load_application()
    except ModuleNotFoundError as exc:
        if "nicegui" in str(exc).lower() or "webview" in str(exc).lower():
            pytest.skip(f"NiceGUI toolkit unavailable: {exc}")
        raise
    assert isinstance(app_cls, type)
    assert app_cls.__name__ == "BasisREMYApp"


def test_fetch_engines_fetches_all_but_the_win_sequences(monkeypatch, capsys):
    """``basisremy --fetch-engines``: every engine's code and the conversion toolbox, each
    tried even where one fails, which the exit code then says."""
    from basisremy.core import externals
    launcher = importlib.import_module("basisremy.__main__")
    asked = []

    def ensure(name):
        asked.append(name)
        if name == 'spinach':
            raise externals.ExternalFetchError("no network")
        return f"/somewhere/{name}"
    monkeypatch.setattr(externals, 'ensure', ensure)
    assert launcher._fetch_engines() == 1
    assert asked == ['fidA', 'jbss', 'mrscloud', 'basic', 'spinach']
    assert "spinach: no network" in capsys.readouterr().out
    monkeypatch.setattr(externals, 'ensure', lambda name: f"/somewhere/{name}")
    assert launcher._fetch_engines() == 0
    assert launcher._build_parser().parse_args(['--fetch-engines']).fetch_engines


def test_version_is_single_sourced():
    """pyproject must not carry its own version string — basisremy.__version__
    is the single source (via [tool.setuptools.dynamic])."""
    import os
    import re
    import basisremy
    assert re.fullmatch(r"\d+\.\d+\.\d+", basisremy.__version__)
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(root, "pyproject.toml")) as f:
        pyproject = f.read()
    assert 'dynamic = ["version"]' in pyproject
    assert re.search(r'^version\s*=\s*"', pyproject, re.M) is None


def test_headless_falls_back_to_browser(monkeypatch):
    """Without a display (server, SSH login) or with ``--browser`` the launcher
    serves the UI for a browser instead of asking pywebview for a window."""
    import sys
    launcher = importlib.import_module("basisremy.__main__")
    pytest.importorskip("nicegui")
    import basisremy.gui.application as application

    calls = []
    monkeypatch.setattr(application, "run_app", lambda **kw: calls.append(kw))
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)

    launcher._start_gui()
    assert calls[-1]["native"] is False and calls[-1]["host"] == "127.0.0.1"
    banner = launcher._browser_banner(8080, auto=True)
    assert "No display found" in banner and "ssh -L 8080:localhost:8080" in banner

    monkeypatch.setenv("DISPLAY", ":0")
    launcher._start_gui()
    assert calls[-1] == {"native": True, "port": 8080}

    launcher._start_gui(browser=True, port=9000)
    assert calls[-1]["native"] is False and calls[-1]["port"] == 9000
    assert "No display" not in launcher._browser_banner(9000, auto=False)
