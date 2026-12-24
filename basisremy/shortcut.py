####################################################################################################
#                                           shortcut.py                                            #
####################################################################################################
#                                                                                                  #
# Purpose: ``basisremy --install-shortcut``: add a clickable BasisREMY launcher with the logo to   #
#          the desktop menus, so the GUI opens like a normal application.                          #
#                                                                                                  #
#          - macOS  : /Applications/BasisREMY.app (Finder, Launchpad, Spotlight, Dock).            #
#          - Linux  : ~/.local/share/applications/basisremy.desktop (app grid / menu), and the     #
#                     start script ~/.local/share/basisremy/basisremy for a terminal (--browser).  #
#          - Windows: BasisREMY.lnk in the Start Menu and on the Desktop.                          #
#                                                                                                  #
#          The launcher runs the same Python environment the command was started from, or          #
#          ``uvx basisremy`` when started through uvx (whose cached environment can be removed),   #
#          with the PATH of now (and a conda environment's activation, which its Octave needs).    #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import plistlib
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from PIL import Image

from basisremy import __version__

ICON_PNG = Path(__file__).resolve().parent / "assets" / "imgs" / "basisremy_icon.png"


def _launch_command() -> list[str]:
    """Return the command the launcher runs to open the GUI."""
    if "archive-v0" in Path(sys.executable).parts:  # uvx: a throw-away environment in uv's cache
        uvx = shutil.which("uvx")
        if uvx is None:
            raise RuntimeError("started through uvx, but 'uvx' is not on PATH")
        return [uvx, "basisremy"]
    return [sys.executable, "-m", "basisremy"]


def _activation() -> str:
    """Shell lines that give a conda environment's programs what activating it gives them: its
    packages' own activation scripts (conda's Octave does not start without the OCTAVE_HOME its
    script sets); none for another Python."""
    if not (Path(sys.prefix) / "conda-meta").is_dir():
        return ""
    scripts = shlex.quote(str(Path(sys.prefix) / "etc" / "conda" / "activate.d"))
    return (f"export CONDA_PREFIX={shlex.quote(sys.prefix)}\n"
            f'for script in {scripts}/*.sh; do [ -r "$script" ] && . "$script"; done\n')


def _home() -> str:
    """The line that keeps a BASISREMY_HOME set now (the installer's folder), if one is."""
    home = os.environ.get("BASISREMY_HOME")
    return f"export BASISREMY_HOME={shlex.quote(home)}\n" if home else ""


def _start_script(cmd: list[str]) -> str:
    """A shell script that starts BasisREMY as from this terminal: apps opened from a menu get a
    bare PATH (/usr/bin:/bin:...), so it keeps the PATH of now to still find docker, octave,
    Rscript, uvx, ...; its arguments go to BasisREMY."""
    return ("#!/bin/sh\n"
            f"export PATH={shlex.quote(os.environ.get('PATH', ''))}\n"
            + _home() + _activation() +
            f'exec {shlex.join(cmd)} "$@"\n')


def _install_macos(cmd: list[str]) -> list[Path]:
    # /Applications is where Finder and Launchpad look; ~/Applications if not writable.
    folder = Path("/Applications")
    if not os.access(folder, os.W_OK):
        folder = Path.home() / "Applications"
    # Build next to the target and move it in at once: Finder caches a bundle it
    # sees half-written (no executable yet) as broken, with a prohibited sign.
    target = folder / "BasisREMY.app"
    app = folder / ".BasisREMY.app.tmp"
    if app.exists():
        shutil.rmtree(app)
    (app / "Contents" / "MacOS").mkdir(parents=True)
    (app / "Contents" / "Resources").mkdir()

    Image.open(ICON_PNG).save(app / "Contents" / "Resources" / "BasisREMY.icns")
    with open(app / "Contents" / "Info.plist", "wb") as f:
        plistlib.dump({
            "CFBundleName": "BasisREMY",
            "CFBundleDisplayName": "BasisREMY",
            "CFBundleIdentifier": "io.github.julianmer.basisremy",
            "CFBundleExecutable": "BasisREMY",
            "CFBundleIconFile": "BasisREMY",
            "CFBundlePackageType": "APPL",
            "CFBundleShortVersionString": __version__,
            "NSHighResolutionCapable": True,
        }, f)

    exe = app / "Contents" / "MacOS" / "BasisREMY"
    exe.write_text(_start_script(cmd))
    exe.chmod(0o755)

    if target.exists():
        shutil.rmtree(target)
    app.rename(target)
    lsregister = ("/System/Library/Frameworks/CoreServices.framework/Frameworks/"
                  "LaunchServices.framework/Support/lsregister")
    if os.path.exists(lsregister):  # refresh the cached app record and icon
        subprocess.run([lsregister, "-f", str(target)], check=False)
    return [target]


def _install_linux(cmd: list[str]) -> list[Path]:
    data = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share")
    icon = data / "icons" / "basisremy.png"
    icon.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ICON_PNG, icon)

    script = data / "basisremy" / "basisremy"
    script.parent.mkdir(parents=True, exist_ok=True)
    script.write_text(_start_script(cmd))
    script.chmod(0o755)

    entry = data / "applications" / "basisremy.desktop"
    entry.parent.mkdir(parents=True, exist_ok=True)
    entry.write_text("[Desktop Entry]\n"
                     "Type=Application\n"
                     "Name=BasisREMY\n"
                     "Comment=Generate MRS basis sets from raw MRS data\n"
                     f'Exec="{script}"\n'
                     f"Icon={icon}\n"
                     "Terminal=false\n"
                     "Categories=Science;Education;\n")
    entry.chmod(0o755)
    return [entry, script]


# what a Windows shortcut to this Python starts, since a shortcut carries no environment: the
# PATH of now (with the installer's Octave) and BASISREMY_HOME, then the GUI. pythonw has no
# console, so what BasisREMY prints goes to a log beside the starter.
_STARTER = """import os
import runpy
import sys

if sys.stdout is None:
    sys.stdout = sys.stderr = open({log!r}, "a", encoding="utf-8", buffering=1)
os.environ["PATH"] = {path!r}
{home}runpy.run_module("basisremy", run_name="__main__", alter_sys=True)
"""


def _install_windows(cmd: list[str]) -> list[Path]:
    folder = Path(os.environ.get("LOCALAPPDATA") or Path.home()) / "BasisREMY"
    folder.mkdir(parents=True, exist_ok=True)
    if cmd[1:] == ["-m", "basisremy"]:   # this Python: its windowless twin runs the starter
        home = os.environ.get("BASISREMY_HOME")
        starter = folder / "BasisREMY.pyw"
        starter.write_text(_STARTER.format(
            log=str(folder / "BasisREMY.log"),
            path=os.environ.get("PATH", ""),
            home=f"os.environ.setdefault(\"BASISREMY_HOME\", {home!r})\n" if home else ""),
            encoding="utf-8")
        python = Path(cmd[0])
        if python.with_name("pythonw.exe").exists():
            python = python.with_name("pythonw.exe")
        cmd = [str(python), str(starter)]
    ico = folder / "basisremy.ico"
    Image.open(ICON_PNG).save(ico, sizes=[(16, 16), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])

    def ps(s: str) -> str:  # PowerShell single-quoted string
        return "'" + s.replace("'", "''") + "'"

    # WindowStyle 7 = minimised: the console window stays out of the way.
    script = (
        "$ErrorActionPreference = 'Stop'\n"   # an error stops it, and check=True reports it
        "$w = New-Object -ComObject WScript.Shell\n"
        "foreach ($d in @([Environment]::GetFolderPath('Programs'), [Environment]::GetFolderPath('Desktop'))) {\n"
        "  $p = Join-Path $d 'BasisREMY.lnk'\n"
        "  $s = $w.CreateShortcut($p)\n"
        f"  $s.TargetPath = {ps(cmd[0])}\n"
        f"  $s.Arguments = {ps(subprocess.list2cmdline(cmd[1:]))}\n"
        f"  $s.IconLocation = {ps(str(ico))}\n"
        f"  $s.WorkingDirectory = {ps(str(Path.home()))}\n"
        "  $s.WindowStyle = 7\n"
        "  $s.Save()\n"
        "  Write-Output $p\n"
        "}\n"
    )
    out = subprocess.run(["powershell", "-NoProfile", "-NonInteractive", "-Command", script],
                         capture_output=True, text=True, check=True).stdout
    return [Path(line) for line in out.splitlines() if line.strip()]


def install_shortcut() -> int:
    """Install the BasisREMY launcher for this platform and report where it went."""
    try:
        cmd = _launch_command()
        if sys.platform == "darwin":
            made = _install_macos(cmd)
        elif sys.platform == "win32":
            made = _install_windows(cmd)
        else:
            made = _install_linux(cmd)
    except Exception as exc:  # noqa: BLE001 - surface a friendly error
        sys.stderr.write(f"\nERROR: could not install the BasisREMY shortcut: {exc}\n\n")
        return 1

    print("BasisREMY shortcut installed:")
    for p in made:
        print(f"  {p}")
    print(f"It runs: {shlex.join(cmd)}")
    return 0
