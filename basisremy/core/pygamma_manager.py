####################################################################################################
#                                       pygamma_manager.py                                         #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 27/08/26                                                                                #
#                                                                                                  #
# Purpose: Manage the dedicated PyGAMMA side-environment for the Vespa backend. PyGAMMA only       #
#          publishes wheels for Python <= 3.9 (x86_64), so simulations run in a separate           #
#          uv-managed interpreter (x86_64 via Rosetta on Apple Silicon) driven through a           #
#          subprocess worker with a hard timeout.                                                  #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import json
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

from basisremy.core.paths import runtime_root

_WORKER = (Path(__file__).resolve().parents[1] / 'adapters' / 'backends'
           / 'pygamma_worker.py')
# The PyGAMMA release this BasisREMY runs (the newest on PyPI); the image tag carries it, so a
# new pin gets a new image
PYGAMMA_VERSION = '4.3.4'
_PACKAGES = (f'pygamma=={PYGAMMA_VERSION}', 'numpy<2')

# uv python keys per platform for the newest cpython with a pygamma wheel
_PY_KEYS = {
    ('Darwin', 'arm64'): 'cpython-3.9-macos-x86_64-none',    # Rosetta
    ('Darwin', 'x86_64'): 'cpython-3.9-macos-x86_64-none',
    ('Linux', 'x86_64'): 'cpython-3.9-linux-x86_64-gnu',
    ('Windows', 'AMD64'): 'cpython-3.9-windows-x86_64-none',
}


class PyGammaUnavailable(RuntimeError):
    """PyGAMMA cannot run on this machine (with guidance in the message)."""


def env_dir() -> Path:
    return runtime_root() / 'pygamma-env'


def env_python() -> Path:
    sub = ('Scripts', 'python.exe') if os.name == 'nt' else ('bin', 'python')
    return env_dir().joinpath(*sub)


def is_available() -> bool:
    return env_python().exists()


def _python_key() -> str:
    key = _PY_KEYS.get((platform.system(), platform.machine()))
    if key is None:
        raise PyGammaUnavailable(
            f"PyGAMMA has no wheel for {platform.system()}/{platform.machine()} "
            f"(wheels exist only for Python 3.9 on x86_64/AMD64); with Docker running, "
            f"BasisREMY runs it in a container instead."
        )
    return key


def ensure_env(create: bool = True, log=print) -> Path:
    """Return the side-env's python, creating the env on first use."""
    python = env_python()
    if python.exists():
        return python
    if not create:
        raise PyGammaUnavailable("PyGAMMA environment not set up yet.")
    uv = shutil.which('uv')
    if uv is None:
        raise PyGammaUnavailable(
            "Setting up the PyGAMMA environment needs the 'uv' tool "
            "(https://docs.astral.sh/uv/), which was not found on PATH."
        )
    key = _python_key()
    log(f"Setting up the PyGAMMA environment (one-time, ~1 min): {env_dir()}")
    try:
        subprocess.run([uv, 'python', 'install', key],
                       check=True, capture_output=True, text=True)
        subprocess.run([uv, 'venv', '--python', key, str(env_dir())],
                       check=True, capture_output=True, text=True)
        subprocess.run([uv, 'pip', 'install', '--python', str(python), *_PACKAGES],
                       check=True, capture_output=True, text=True)
    except BaseException as exc:
        # a half-built environment (python present, pygamma not) would pass for ready
        shutil.rmtree(env_dir(), ignore_errors=True)
        if not isinstance(exc, subprocess.CalledProcessError):
            raise
        raise PyGammaUnavailable(
            f"PyGAMMA environment setup failed:\n{exc.stderr or exc}"
        )
    log("✓ PyGAMMA environment ready")
    return python


_DOCKER_IMAGE = f'basisremy-pygamma:{PYGAMMA_VERSION}'
_DOCKERFILE = (
    "FROM --platform=linux/amd64 python:3.9-slim\n"
    f"RUN pip install --no-cache-dir {' '.join(repr(p) for p in _PACKAGES)}\n"
)
# the same image, built from _DOCKERFILE and published by .github/workflows/docker-image.yml;
# fetched before a build here is tried
_PREBUILT_IMAGE = f'ghcr.io/julianmer/{_DOCKER_IMAGE}'


def docker_available() -> bool:
    try:
        return subprocess.run(['docker', 'info'], capture_output=True,
                              timeout=10).returncode == 0
    except Exception:  # noqa: BLE001
        return False


def pull_docker_image(published: str, local: str, log=print, timeout: 'float | None' = None,
                      platform: 'str | None' = None) -> bool:
    """Fetch a published image and tag it `local`. False where that fails (offline, no image
    for this machine or this version), so the caller builds it instead."""
    log(f"Downloading the Docker image {published}...")
    pull = ['docker', 'pull', *(['--platform', platform] if platform else []), published]
    try:
        for cmd in (pull, ['docker', 'tag', published, local]):
            if subprocess.run(cmd, capture_output=True, timeout=timeout).returncode != 0:
                return False
    except (subprocess.TimeoutExpired, OSError):
        return False
    return True


def ensure_docker_image(log=print) -> str:
    """Get the PyGAMMA Docker image on first use (linux/amd64 wheel): the published one, else a
    build here."""
    have = subprocess.run(['docker', 'image', 'inspect', _DOCKER_IMAGE],
                          capture_output=True)
    if have.returncode == 0:
        return _DOCKER_IMAGE
    if pull_docker_image(_PREBUILT_IMAGE, _DOCKER_IMAGE, log, platform='linux/amd64'):
        log("✓ PyGAMMA Docker image ready")
        return _DOCKER_IMAGE
    log("Building the PyGAMMA Docker image (one-time, ~1-2 min)...")
    proc = subprocess.run(
        ['docker', 'build', '--platform', 'linux/amd64',
         '-t', _DOCKER_IMAGE, '-'],
        input=_DOCKERFILE, capture_output=True, text=True,
    )
    if proc.returncode != 0:
        raise PyGammaUnavailable(
            f"PyGAMMA Docker image build failed:\n{proc.stderr[-800:]}")
    log("✓ PyGAMMA Docker image ready")
    return _DOCKER_IMAGE


def _docker_marker() -> Path:
    return env_dir().with_name('pygamma-prefer-docker')


def _env_healthy(timeout: float = 60.0) -> bool:
    """Does the side-env import pygamma within `timeout` s? A wedged Rosetta
    translation hangs or crashes right here, so this is also the probe that
    lets a stale 'prefer docker' marker heal itself."""
    python = env_python()
    if not python.exists():
        return False
    try:
        return subprocess.run([str(python), '-c', 'import pygamma'],
                              capture_output=True, timeout=timeout).returncode == 0
    except Exception:  # noqa: BLE001  (timeout, unrunnable interpreter, ...)
        return False


def preferred_runtime() -> str:
    """The local side-env is the default. A running Docker serves instead when the
    platform has no PyGAMMA wheel, when there is no side-env yet and no uv to build
    it, or when a ``pygamma-prefer-docker`` marker sits next to the env and the env
    does not respond; the marker is dropped again as soon as the side-env responds
    (e.g. after the reboot that clears a wedged Rosetta cache).
    ``BASISREMY_PYGAMMA_RUNTIME=docker`` or ``env`` forces one."""
    if os.environ.get('BASISREMY_PYGAMMA_RUNTIME') in ('docker', 'env'):
        return os.environ['BASISREMY_PYGAMMA_RUNTIME']
    marker = _docker_marker()
    if marker.exists() and docker_available():
        if _env_healthy():
            marker.unlink(missing_ok=True)
            print("✓ PyGAMMA side-environment responds again — using it "
                  "(Docker marker removed)")
        else:
            return 'docker'
    try:
        _python_key()
    except PyGammaUnavailable:
        if docker_available():
            return 'docker'
        raise
    # the side-env is built with uv: without uv (a plain pip install) and no env yet, a running
    # Docker serves instead of failing with "needs the 'uv' tool"
    if not env_python().exists() and shutil.which('uv') is None and docker_available():
        return 'docker'
    return 'env'


def run_worker(job: dict, timeout: 'float | None' = None,
               python: 'Path | None' = None,
               worker: 'Path | None' = None,
               runtime: 'str | None' = None,
               stop_event=None) -> dict:
    """Run one simulation job; returns the worker's basis dict.

    runtime 'env' uses the uv side-environment (or the interpreter given as
    ``python``); 'docker' runs the worker in
    the linux/amd64 PyGAMMA image (isolated from any host Rosetta state).
    No time limit by default: Vespa's own choline systems (nine methyl
    protons, GPC with a real 14N) run for many minutes. Setting
    ``stop_event`` stops the worker mid-run (RuntimeError 'stopped').
    """
    worker = Path(worker) if worker else _WORKER
    if runtime is None:
        runtime = 'env' if python else preferred_runtime()
    with tempfile.TemporaryDirectory(prefix='basisremy_pygamma_') as tmp:
        tmp_path = Path(tmp)
        job_path = tmp_path / 'job.json'
        out_path = tmp_path / 'out.json'
        job_path.write_text(json.dumps(job))
        container = None
        if runtime == 'docker':
            image = ensure_docker_image()
            shutil.copy2(worker, tmp_path / 'worker.py')
            container = f'basisremy_pygamma_{os.getpid()}_{tmp_path.name[-8:]}'
            cmd = ['docker', 'run', '--rm', '--name', container, '--platform', 'linux/amd64',
                   '-v', f'{tmp}:/data', image,
                   'python', '/data/worker.py', '/data/job.json',
                   '/data/out.json']
        else:
            python = Path(python) if python else ensure_env(create=True)
            cmd = [str(python), str(worker), str(job_path), str(out_path)]
        log_path = tmp_path / 'worker.log'
        with open(log_path, 'w') as log:
            proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
            waited, stopped = 0.0, False
            while proc.poll() is None:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    waited += 0.5
                stopped = bool(stop_event is not None and stop_event.is_set())
                if proc.poll() is None and (stopped or (timeout is not None and waited >= timeout)):
                    if container:      # killing the client alone leaves the container running
                        subprocess.run(['docker', 'kill', container], capture_output=True)
                    proc.kill()
                    proc.wait()
                    if stopped:
                        raise RuntimeError("PyGAMMA worker stopped.")
                    raise RuntimeError(
                        f"PyGAMMA worker timed out after {timeout:.0f}s. If this "
                        f"happens right after a crash on Apple Silicon, Rosetta's "
                        f"translation cache may be wedged — reboot, or use the "
                        f"Docker runtime."
                    )
        if proc.returncode != 0:
            raise RuntimeError(
                f"PyGAMMA worker failed (exit {proc.returncode}):\n"
                f"{log_path.read_text().strip()[-1000:]}"
            )
        result = json.loads(out_path.read_text())
    if not result.get('ok'):
        raise RuntimeError(f"PyGAMMA simulation error: {result.get('error')}")
    return result['basis']
