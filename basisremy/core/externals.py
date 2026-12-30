####################################################################################################
#                                          externals.py                                            #
####################################################################################################
#                                                                                                  #
# Purpose: Fetch the large third-party Octave/MATLAB libraries that BasisREMY's simulation         #
#          backends rely on. These are NOT shipped in the wheel (they are big and carry their own  #
#          licenses, some of which forbid redistribution), so each is cloned on demand from its    #
#          original source at a pinned commit into ``externals_root()``.                           #
#                                                                                                  #
#          In a source checkout the ``externals/`` git submodules are already present, so          #
#          :func:`ensure` is a no-op there.                                                        #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import importlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

from basisremy.core.paths import externals_root

# name -> (git url, pinned commit). Commits match the repo's submodule pins.
REGISTRY: dict[str, tuple[str, str]] = {
    "fidA": (
        "https://github.com/CIC-methods/FID-A.git",
        "bc9edd2f76ccaeeeeb6696ea7b5dc4a0ee1f73bd",   # master, 4 Dec 2026
    ),
    "jbss": (
        "https://github.com/arcj-hub/BasisSetSimulation.git",
        "d3d6288c5a5df53d39b08a062d41e2b9bd48f376",   # main, 11 Dec 2026
    ),
    "mrscloud": (
        "https://github.com/shui5/MRSCloud.git",
        "5718fec905ae4b9897a9afdd14be8f6266105bab",   # main, 18 Aug 2026
    ),
    # MRS Basis Set Conversion Toolbox — used by core.exporters to write the
    # various basis-set formats (LCModel / jMRUI / FSL-MRS / Osprey).
    "basic": (
        "https://github.com/igweckay/MRS-Basis-Set-Conversion-Toolbox.git",
        "a795cbf2e6e6dc64ea614bd77e68cb97624cb832",
    ),
    # Spinach (Kuprov; MIT) — the spin-dynamics kernel behind the Spinach
    # backend. Fetched sparsely (see SPARSE) and patched for Octave (PATCHES).
    "spinach": (
        "https://github.com/IlyaKuprov/Spinach.git",
        "d56ab3b3c4aa893e13aec603ca0ddf5450b3c048",   # main, 20 Dec 2026
    ),
    # WIN MRS basis sets (Will Clarke, Oxford): FSL-MRS sequence descriptions
    # with the Siemens / Bruker pulse waveforms under sequences/<seq>/pulses.
    # Public repository without a licence file; its README asks users to link
    # to it and cite FSL-MRS (Clarke et al., MRM 2021). Fetched sparsely, the
    # files are read in place and never copied into BasisREMY. Its basis_sets/
    # (Git LFS) are checked out folder by folder on demand (core.win_basis).
    "win_mrs_basis": (
        "https://git.fmrib.ox.ac.uk/wclarke/win-mrs-basis-sets.git",
        "c4201dd403d5a49eb11c3246b7d1b95bfd162855",
    ),
}

# Externals that are too big to clone whole: only these directories are
# checked out (git sparse checkout, blobs fetched on demand). Spinach's
# repository is ~520 MB; its kernel is all the backend needs. FID-A, MRSCloud
# and the conversion toolbox carry hundreds of MB of example data and tests
# that no backend reads: FID-A's code folders (fida_backends, fida_run.m),
# MRSCloud's functions / pulses (mrscloud_backend) and basic's converter
# (exporters) are enough.
SPARSE: dict[str, list[str]] = {
    "spinach": ["kernel", "etc"],     # etc: isotopes.tsv, read by kernel/spin.m since 2.13
    "win_mrs_basis": ["sequences"],
    "fidA": ["inputOutput", "processingTools", "simulationTools", "rfPulseTools"],
    "mrscloud": ["functions", "pulses_universal", "run"],
    "basic": ["basis_converter"],
}

# Patches applied on top of the pinned commit (idempotent: skipped when the
# tree already carries them). Spinach is written for MATLAB R2024b; the patch
# is the small set of source edits Octave 7 needs (see spinach_octave.patch).
# MRSCloud: sim_signals.m / sim_signals_sLASER.m take their pulse-to-pulse gaps from
# MRS_opt.taus_design when set (a BasisREMY design's timing; see mrscloud_run_metab.m).
PATCHES: dict[str, str] = {
    "spinach": os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                            "adapters", "backends", "spinach_octave.patch"),
    "mrscloud": os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                             "adapters", "backends", "mrscloud_taus.patch"),
}


class ExternalFetchError(RuntimeError):
    """Raised when an external library could not be fetched."""


def is_present(name: str) -> bool:
    """Return True if the external ``name`` already exists locally."""
    dest = externals_root() / name
    return dest.is_dir() and any(dest.iterdir())


def ensure(name: str) -> str:
    """Ensure external ``name`` is available locally at its pinned commit and with its
    patch applied, cloning it if missing.

    Returns the path to the external as a string. Raises
    :class:`ExternalFetchError` if the name is unknown, git is missing, the clone
    or the pinned commit cannot be fetched, or the patch does not fit.
    """
    if name not in REGISTRY:
        raise ExternalFetchError(f"Unknown external '{name}'.")

    dest = externals_root() / name
    # Skip Git-LFS smudging during clone/checkout. Some upstreams (notably
    # FID-A) keep large example datasets in LFS and occasionally exceed their
    # LFS budget, which makes the smudge filter fail and aborts the whole
    # clone. We only need the Octave/MATLAB source, not the LFS sample data,
    # so disabling smudge keeps fetching robust regardless of LFS quota.
    env = {**os.environ, "GIT_LFS_SKIP_SMUDGE": "1"}

    if is_present(name):
        _repin(name, dest, env)
        # Self-heal fetches made before nested-submodule support: an
        # external's own submodules are left as empty directories by a plain
        # clone. A no-op (~ms) when already complete.
        _init_nested_submodules(dest, env)
        _apply_patch(name, dest, env)
        return str(dest)

    url, commit = REGISTRY[name]
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Built aside and moved into place when complete: a fetch interrupted half way (the
    # window closed during the first download) must not pass is_present() next time.
    work = dest.parent / f"{name}.partial-{os.getpid()}"
    shutil.rmtree(work, ignore_errors=True)

    print(
        f"Fetching '{name}' (one-time download from {url}). This may take a while...",
        file=sys.stderr,
    )
    try:
        if name in SPARSE:
            # blob-less sparse clone: only the listed directories are
            # materialised, and only their blobs are downloaded
            subprocess.run(
                ["git", "clone", "--quiet", "--filter=blob:none", "--sparse",
                 url, str(work)],
                check=True,
                env=env,
            )
            subprocess.run(
                ["git", "-C", str(work), "sparse-checkout", "set", *SPARSE[name]],
                check=True,
                env=env,
            )
        else:
            subprocess.run(
                ["git", "clone", "--quiet", url, str(work)],
                check=True,
                env=env,
            )
        # Pin to the recorded commit. Upstreams occasionally rewrite history and
        # drop the pinned commit (it may also live on a branch the default clone
        # didn't materialise). Try a direct fetch of the commit, and if it is
        # genuinely gone, fail: the default branch is code nobody here has checked.
        if not _checkout_pin(work, commit, env):
            raise ExternalFetchError(
                f"The pinned commit {commit[:10]} of '{name}' could not be fetched from "
                f"{url} (network down, or the commit is gone upstream).")
        # Externals may nest submodules of their own; without this their
        # directories stay empty after the clone.
        _init_nested_submodules(work, env)
        _apply_patch(name, work, env)
        if dest.is_dir() and not any(dest.iterdir()):
            dest.rmdir()
        try:
            os.replace(work, dest)
        except OSError:
            if not is_present(name):           # else another BasisREMY finished it first
                raise
    except FileNotFoundError as exc:  # git not installed
        raise ExternalFetchError(
            "git is required to fetch simulation backends but was not found on PATH."
        ) from exc
    except subprocess.CalledProcessError as exc:
        raise ExternalFetchError(
            f"Failed to fetch '{name}' from {url} (commit {commit[:10]}): {exc}"
        ) from exc
    finally:
        shutil.rmtree(work, ignore_errors=True)

    # A sys.path entry that pointed at this (then-missing) directory has been
    # negatively cached by the import system (sys.path_importer_cache), so
    # Python-package externals would stay
    # unimportable until the app restarts. Drop the stale caches.
    importlib.invalidate_caches()

    return str(dest)


def _checkout_pin(repo, commit, env, force=False) -> bool:
    """Check out ``commit`` in ``repo``, fetching it first when the clone lacks it."""
    git = ["git", "-C", str(repo)]
    co = [*git, "checkout", "--quiet", *(["--force"] if force else []), commit]
    if subprocess.run(co, env=env, capture_output=True).returncode == 0:
        return True
    subprocess.run([*git, "fetch", "--quiet", "origin", commit], env=env, capture_output=True)
    return subprocess.run(co, env=env, capture_output=True).returncode == 0


def _repin(name: str, dest, env) -> None:
    """Move a copy BasisREMY fetched to the pinned commit when the pin has moved on (an
    upgrade): it used to keep the old toolbox for good. The copies in a source checkout are the
    developer's submodules (their working trees may hold work) and a copy without git cannot be
    checked: both are left alone. The patch is applied again by the caller."""
    if (externals_root().parent / ".git").exists() or not (Path(dest) / ".git").exists():
        return
    url, commit = REGISTRY[name]
    head = subprocess.run(["git", "-C", str(dest), "rev-parse", "HEAD"], env=env,
                          capture_output=True, text=True).stdout.strip()
    if head == commit:
        return
    print(f"Updating '{name}' to the commit this BasisREMY is pinned to ({commit[:10]})...",
          file=sys.stderr)
    if not _checkout_pin(dest, commit, env, force=True):      # --force: drops the old patch
        raise ExternalFetchError(
            f"'{name}' at {dest} is at {head[:10]}, but this BasisREMY needs {commit[:10]}, "
            f"which could not be fetched from {url} (network down?).")
    if name in SPARSE:
        subprocess.run(["git", "-C", str(dest), "sparse-checkout", "set", *SPARSE[name]],
                       env=env, check=True)


def _init_nested_submodules(dest, env) -> None:
    """Initialize an external's own nested submodules (best effort)."""
    if not os.path.exists(os.path.join(str(dest), '.git')):
        return
    subprocess.run(
        ['git', '-C', str(dest), 'submodule', 'update', '--init',
         '--recursive', '--quiet'],
        env=env, check=False,
    )


def _apply_patch(name: str, dest, env) -> None:
    """Apply the Octave patch registered for ``name`` (no-op when absent or
    already applied). A checkout that carries an *older* version of the patch
    (a cached CI tree, a user upgrading BasisREMY) is completed file by file:
    every per-file chunk is skipped when already applied and applied when it
    fits. Raises :class:`ExternalFetchError` when a chunk fits neither way —
    the checkout is not the pinned commit."""
    patch = PATCHES.get(name)
    if patch is None or not os.path.exists(os.path.join(str(dest), '.git')):
        return
    patch = os.path.abspath(patch)
    git = ['git', '-C', str(dest)]
    kw = dict(env=env, capture_output=True)

    def fits(path, reverse=False):
        args = [*git, 'apply', '--check'] + (['--reverse'] if reverse else []) + [path]
        return subprocess.run(args, **kw).returncode == 0

    if fits(patch, reverse=True):
        return  # already applied
    if fits(patch):
        subprocess.run([*git, 'apply', patch], env=env, check=True)
        return
    # partially applied: go chunk by chunk
    import tempfile
    with open(patch, encoding='utf-8') as f:
        text = f.read()
    for chunk in _split_patch(text):
        tmp = tempfile.NamedTemporaryFile('w', suffix='.patch', delete=False, encoding='utf-8')
        try:
            tmp.write(chunk)
            tmp.close()
            if fits(tmp.name, reverse=True):
                continue
            if fits(tmp.name):
                subprocess.run([*git, 'apply', tmp.name], env=env, check=True)
                continue
            target = chunk.splitlines()[0]
            raise ExternalFetchError(
                f"The Octave patch for '{name}' does not fit the checkout at {dest} "
                f"({target}; expected commit {REGISTRY[name][1][:10]})."
            )
        finally:
            os.remove(tmp.name)


def _split_patch(text: str) -> list[str]:
    """Split a unified git diff into one chunk per file."""
    chunks, current = [], []
    for line in text.splitlines(keepends=True):
        if line.startswith('diff --git ') and current:
            chunks.append(''.join(current))
            current = []
        current.append(line)
    if current:
        chunks.append(''.join(current))
    return chunks
