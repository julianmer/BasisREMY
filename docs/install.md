# Install

Download [BasisREMY](https://github.com/julianmer/BasisREMY), unpack it, and double-click the
installer for your system:

| System | Installer | BasisREMY then opens from |
|---|---|---|
| macOS | `Install BasisREMY.command` | Applications |
| Windows | `Install BasisREMY.bat` | the Start menu and the desktop |
| Linux | `Install BasisREMY.sh` | the app menu |

Each installs BasisREMY with Python, Octave, and R into a folder of its own: `~/.basisremy`,
or `%USERPROFILE%\.basisremy` on Windows (`%SystemDrive%\BasisREMY\<user>` where the user
name has a space). `BASISREMY_HOME` names another folder. Run an installer again and it
installs anew.

The installers build that folder from `environment.yml`, with micromamba and conda-forge:

- Python, and BasisREMY from the downloaded folder;
- Octave 11.3 with its control 4.3.0 and signal 1.4.9 packages, built by Octave itself (on
  Windows, GNU's own Octave 11.3 zip, which conda-forge does not have);
- R with spant at the version BasisREMY pins;
- git, and with it the code of the engines and of the conversion toolbox, at the versions
  BasisREMY pins (see [below](#what-comes-on-first-use)), so that the first simulation needs
  no network.

On a Mac the installer first asks for Apple's Command Line Tools if they are missing: Octave
and R build their packages with them.

## For developers

For scripts, servers, or work on BasisREMY itself, there is the Python package alone, for
Python 3.11 or newer; everyone else needs only the installer above:

```bash
pip install basisremy
```

or, with [uv](https://docs.astral.sh/uv/), the GUI without installing anything first:

```bash
uvx basisremy
```

Simulating then needs an Octave for FID-A, Spinach, MRSCloud, and BasisSetSimulation, and R
for spant (see [Runtimes](#runtimes)); FSL-MRS runs in Python, and Vespa in an environment of
its own.

## What comes on first use

Other people's code BasisREMY runs, such as FID-A, Spinach, MRSCloud, BasisSetSimulation, and
the MRS Basis Set Conversion Toolbox, is not in the wheel. Each is fetched the first time it
is used, at the exact commit BasisREMY pins (`basisremy.core.externals.REGISTRY`), into
`BASISREMY_HOME` (else `~/.basisremy`), or used from `externals/` in a source checkout. This
needs `git` and the network once. FSL-MRS's simulator (denmatsim) and Vespa's spin systems are in the package.

The installers fetch all of it while installing. With the Python package alone,

```bash
basisremy --fetch-engines
```

does the same at any time.

## Runtimes

| Engines | Runtime | How BasisREMY finds it |
|---|---|---|
| FID-A, Spinach, MRSCloud, BasisSetSimulation | Octave with the signal package, or Docker | `octave-cli` on `PATH` first, else Docker; `BASISREMY_OCTAVE_RUNTIME=docker` turns the order |
| spant | R with spant, or Docker | an R with BasisREMY's spant version, else Docker, else any R (spant is installed into it); `BASISREMY_SPANT_RUNTIME=local` or `docker` forces one |
| Vespa | PyGAMMA in an environment of its own, or Docker | the environment is built with uv on first use; `BASISREMY_PYGAMMA_RUNTIME=env` or `docker` forces one |
| FSL-MRS | Python | in the package |

A local Octave counts only where it loads the signal package. Docker is the fallback: where a
runtime is missing, BasisREMY gets its own image on first use. The Octave 11.3 image is
downloaded, or built on your machine where the download fails; the image with R and spant is
built. `BASISREMY_NO_DOCKER=1` keeps the Octave engines off Docker; BasisREMY's own tests
use it.

To run everything in Docker instead, switch on **Run in Docker** at the top of the GUI: it
sets the three `..._RUNTIME` variables to `docker` while the GUI is open.

Other settings:

| Variable | Effect |
|---|---|
| `BASISREMY_OCTAVE_WORKERS` | Octave processes that simulate metabolites in parallel (default: half the CPUs, at most 4) |
| `BASISREMY_OCTAVE_TIMEOUT` | time limit in seconds for one Octave call in Docker (default: 7200) |
| `BASISREMY_RSCRIPT` | the `Rscript` to use when R is not on `PATH` |
| `BASISREMY_SEQUENCES_DIR` | where the sequence designer saves `.seq` files (default: `~/BasisREMY/sequences`) |
| `BASISREMY_VERBOSE` | `1` for detailed Octave runtime messages |

## What this machine has

```bash
basisremy --check
```

says what BasisREMY finds here (Python, the GUI, Docker, a local Octave with signal, a local R
with spant) and starts nothing.

## The GUI as an app

```bash
basisremy --install-shortcut
```

makes the GUI an app with BasisREMY's icon, for the Python it was installed in: in
Applications on macOS, in the app menu on Linux, and in the Start menu and on the desktop on
Windows. The installers do this as their last step. See `basisremy/shortcut.py`.

## On a server

Without a display, `basisremy` serves the GUI at `http://localhost:8080` for a browser
(`--browser` does the same anywhere, `--port` picks another port). From your own machine,
`ssh -L 8080:localhost:8080 user@server` and open that address.

## Developing

```bash
git clone --recurse-submodules https://github.com/julianmer/BasisREMY.git
cd BasisREMY
uv sync --extra dev
uv run basisremy
```
