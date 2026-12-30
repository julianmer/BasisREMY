####################################################################################################
#                                         octave_manager.py                                        #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 11/02/26                                                                                #
#                                                                                                  #
# Purpose: Manages Octave runtime environment with Docker and local fallback support.              #
#                                                                                                  #
####################################################################################################


#*************#
#   imports   #
#*************#
import os
import subprocess
import shutil
import time

# Probe results (Docker socket pings, an `octave --eval` with a 30 s timeout)
# are remembered for a short while: the GUI asks on every backend switch and
# every Simulate click.
_PROBE_TTL_S = 120.0
_probe_cache: dict[str, tuple[float, bool]] = {}


def _check_working_directory() -> None:
    """The engines reach their code as ./externals and Docker mounts the working directory: a
    script run from elsewhere must call basisremy.prepare_runtime() first (the GUI does)."""
    from pathlib import Path
    from basisremy.core.paths import runtime_root
    cwd = Path.cwd().resolve()
    if cwd != runtime_root().resolve() and not (cwd / 'externals').is_dir():
        raise RuntimeError(
            f"BasisREMY's simulation engines run from its runtime folder ({runtime_root()}), not "
            f"from {cwd}: call basisremy.prepare_runtime() at the start of the script and give "
            f"file paths as absolute paths.")


def docker_disabled() -> bool:
    """True when ``BASISREMY_NO_DOCKER`` is set: never use (or probe) Docker,
    even if a daemon is running — a local Octave is the only runtime then.
    CI uses it so that only one job runs the Octave-backed tests."""
    return os.environ.get('BASISREMY_NO_DOCKER', '').lower() in ('1', 'true', 'yes')


def _prefer_octave_cli() -> None:
    """Point oct2py at octave-cli, the Octave the probe below finds. On Windows oct2py otherwise
    takes octave.exe, Octave's GUI launcher, which hangs or fails without Qt; and oct2py starts
    a session as soon as it is imported, so this runs when this module is imported, before
    anything imports oct2py (the backends, the tests' conftest and OctaveManager import it here)."""
    cli = shutil.which('octave-cli')
    if cli and not (os.environ.get('OCTAVE_EXECUTABLE') or os.environ.get('OCTAVE')):
        os.environ['OCTAVE_EXECUTABLE'] = cli


_prefer_octave_cli()


def prefers_docker() -> bool:
    """Docker first only when ``BASISREMY_OCTAVE_RUNTIME=docker``: otherwise a local Octave
    that works (the installer's) comes first and Docker is the fallback."""
    return os.environ.get('BASISREMY_OCTAVE_RUNTIME', '').lower() == 'docker'


RUNTIME_VARS = ('BASISREMY_OCTAVE_RUNTIME', 'BASISREMY_SPANT_RUNTIME', 'BASISREMY_PYGAMMA_RUNTIME')


def docker_mode() -> bool:
    """True when Octave, spant, and PyGAMMA are all set to run in Docker (RUNTIME_VARS)."""
    return all(os.environ.get(v, '').lower() == 'docker' for v in RUNTIME_VARS)


def set_docker_mode(on: bool) -> None:
    """Set Octave, spant, and PyGAMMA to run in Docker (the GUI's 'Run in Docker'), or back to
    each runtime's own order. An Octave session that is already open stays as it is."""
    for v in RUNTIME_VARS:
        if on:
            os.environ[v] = 'docker'
        else:
            os.environ.pop(v, None)


def _cached(key):
    hit = _probe_cache.get(key)
    if hit and time.monotonic() - hit[0] < _PROBE_TTL_S:
        return hit[1]
    return None


def _remember(key, value):
    # only a runtime that is there: a user told to start Docker must not be told again for
    # two minutes after starting it (a failed probe is quick)
    if value:
        _probe_cache[key] = (time.monotonic(), True)
    return value


#**************************************************************************************************#
#                                         OctaveManager                                            #
#**************************************************************************************************#
#                                                                                                  #
# Manages the Octave runtime environment. Uses a local Octave that loads the signal package first  #
# (the installer's), and Docker as the fallback; BASISREMY_OCTAVE_RUNTIME=docker turns the order.  #
#                                                                                                  #
#**************************************************************************************************#
class OctaveManager:
    """
    Manages Octave runtime: a working local Octave first, Docker as the fallback.

    Priority order:
    1. Try local Octave (if it runs and loads the signal package)
    2. Fall back to Docker (if available and running)
    3. Raise error with helpful instructions if neither is available
    BASISREMY_OCTAVE_RUNTIME=docker swaps 1 and 2.
    """

    def __init__(self, verbose=False):
        self.runtime_type = None  # Will be 'docker', 'local', or None
        self.octave_instance = None
        self.docker_available = False
        self.local_octave_available = False

        # Check for environment variable to enable verbose mode
        env_verbose = os.environ.get('BASISREMY_VERBOSE', '').lower() in ('1', 'true', 'yes')
        self.verbose = bool(verbose) or env_verbose

        if self.verbose and env_verbose:
            print("✓ Verbose mode enabled via BASISREMY_VERBOSE environment variable")

    def check_docker_availability(self):
        """Check if a Docker daemon answers (False when BASISREMY_NO_DOCKER is set; the
        answer is remembered for a while)."""
        cached = _cached('docker')
        if cached is not None:
            self.docker_available = cached
            return cached
        return _remember('docker', self._probe_docker())

    def _probe_docker(self):
        if docker_disabled():
            self.docker_available = False
            return False
        try:
            import docker

            # Try to connect to Docker - handle different socket locations
            # First try default (works for most setups)
            try:
                client = docker.from_env()
                try:
                    client.ping()
                finally:
                    client.close()
                self.docker_available = True
                return True
            except Exception:
                # Try OrbStack socket location (macOS)
                try:
                    orbstack_socket = os.path.expanduser('~/.orbstack/run/docker.sock')
                    if os.path.exists(orbstack_socket):
                        client = docker.DockerClient(base_url=f'unix://{orbstack_socket}')
                        try:
                            client.ping()
                        finally:
                            client.close()
                        self.docker_available = True
                        return True
                except Exception:
                    pass

                # Try other common locations
                for socket_path in ['/var/run/docker.sock',
                                   os.path.expanduser('~/Library/Containers/com.docker.docker/Data/docker.sock')]:
                    try:
                        if os.path.exists(socket_path):
                            client = docker.DockerClient(base_url=f'unix://{socket_path}')
                            try:
                                client.ping()
                            finally:
                                client.close()
                            self.docker_available = True
                            return True
                    except Exception:
                        continue

                return False

        except ImportError:
            # Docker Python package not installed
            return False
        except Exception:
            # Docker not running or other error
            return False

    def check_local_octave_availability(self):
        """Check for a local Octave that loads the signal package (jbss and FID-A's pulse
        resampling need it): one without it does not count, and Docker stands in."""
        cached = _cached('local')
        if cached is not None:
            self.local_octave_available = cached
            return cached
        return _remember('local', self._probe_local_octave())

    def _probe_local_octave(self):
        try:
            # Check if octave or octave-cli is in PATH
            octave_cmd = shutil.which('octave-cli') or shutil.which('octave')
            if octave_cmd:
                # Try to run a simple command to verify it works
                result = subprocess.run(
                    [octave_cmd, '--eval', 'pkg load signal; disp("test")'],
                    capture_output=True,
                    timeout=30,
                    text=True
                )
                if result.returncode == 0:
                    self.local_octave_available = True
                    return True
        except (subprocess.TimeoutExpired, FileNotFoundError, Exception):
            pass
        return False

    def initialize_octave(self, prefer_docker=None, verbose=None):
        """
        Initialize Octave runtime with fallback logic.

        Args:
            prefer_docker: If True, try Docker first. If False, try local first. None (the
                default): local first, unless BASISREMY_OCTAVE_RUNTIME=docker.
            verbose: If provided, sets the manager's verbose flag (it stays set after the call).

        Returns:
            octave_instance: Either DockerOctave or Oct2Py instance

        Raises:
            RuntimeError: If neither Docker nor a local Octave is available, if the chosen
                runtime fails to start (there is no fallback then), or if the working
                directory is not BasisREMY's runtime folder (call
                basisremy.prepare_runtime() first)
        """
        # Allow per-call verbose override
        if verbose is not None:
            self.verbose = bool(verbose)
        _check_working_directory()
        if prefer_docker is None:
            prefer_docker = prefers_docker()

        if prefer_docker:
            # Try Docker first
            if self.check_docker_availability():
                return self._initialize_docker()
            # Fall back to local
            elif self.check_local_octave_availability():
                return self._initialize_local()
            else:
                raise RuntimeError(self._get_installation_instructions())
        else:
            # Try local first
            if self.check_local_octave_availability():
                return self._initialize_local()
            # Fall back to Docker
            elif self.check_docker_availability():
                return self._initialize_docker()
            else:
                raise RuntimeError(self._get_installation_instructions())

    def _initialize_docker(self):
        """Initialize Docker-based Octave."""
        try:
            from basisremy.docker.docker_octave import DockerOctave

            if self.verbose:
                print("Initializing Docker-based Octave runtime (verbose mode)...")

            # Pass verbose flag to DockerOctave
            self.octave_instance = DockerOctave(verbose=self.verbose)
            self.runtime_type = 'docker'

            if self.verbose:
                print("✓ Docker Octave runtime initialized successfully")
            else:
                print("✓ Using Docker for Octave runtime")

            return self.octave_instance
        except Exception as e:
            raise RuntimeError(f"Failed to initialize Docker Octave: {e}")

    def _initialize_local(self):
        """Initialize local Octave installation."""
        try:
            from oct2py import Oct2Py
            self.octave_instance = Oct2Py()
            self.runtime_type = 'local'
            print("✓ Using local Octave installation")
            return self.octave_instance
        except Exception as e:
            raise RuntimeError(f"Failed to initialize local Octave: {e}")

    def _get_installation_instructions(self):
        """Generate helpful installation instructions based on what's missing."""
        instructions = [
            "\n" + "="*80,
            "Octave Runtime Not Available",
            "="*80,
            "",
            "BasisREMY requires Octave to run simulations. You have two options:",
            "",
        ]

        # Check what's available and provide specific instructions
        docker_checked = self.check_docker_availability()
        octave_checked = self.check_local_octave_availability()

        instructions.append("OPTION 1: Use Docker")
        instructions.append("-" * 40)
        if not docker_checked:
            instructions.extend([
                "Docker is not installed or not running.",
                "",
                "To install Docker:",
                "  • macOS: Download from https://www.docker.com/products/docker-desktop",
                "  • Linux: sudo apt-get install docker.io (Ubuntu/Debian)",
                "           sudo yum install docker (RedHat/CentOS)",
                "  • Windows: Download from https://www.docker.com/products/docker-desktop",
                "",
                "After installation, make sure Docker is running and try again.",
                "",
            ])
        else:
            instructions.extend([
                "✓ Docker is available!",
                "",
            ])

        instructions.append("OPTION 2: Install Octave Locally")
        instructions.append("-" * 40)
        if not octave_checked:
            instructions.extend([
                "No local Octave that loads the signal package.",
                "",
                "The BasisREMY installer (Install BasisREMY.command / .bat) brings one;",
                "or install Octave and its signal package (pkg install -forge signal):",
                "  • macOS: brew install octave",
                "  • Linux: sudo apt-get install octave (Ubuntu/Debian)",
                "           sudo yum install octave (RedHat/CentOS)",
                "  • Windows: Download from https://www.gnu.org/software/octave/",
                "",
            ])
        else:
            instructions.extend([
                "✓ Local Octave is available!",
                "",
            ])

        instructions.append("="*80)

        return "\n".join(instructions)

    def get_runtime_info(self):
        """Get information about the current runtime."""
        return {
            'runtime_type': self.runtime_type,
            'docker_available': self.docker_available,
            'local_octave_available': self.local_octave_available,
            'verbose': self.verbose,
        }
