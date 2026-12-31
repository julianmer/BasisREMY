####################################################################################################
#                                             base.py                                              #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 08/10/25                                                                                #
#                                                                                                  #
# Purpose: Defines the abstract Backend class as a base for all simulation backends.               #
#                                                                                                  #
####################################################################################################


from __future__ import annotations

import os
import queue
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed

from basisremy.core.metabolite_identity import metabolite_identity

# one pulse staged at a time: the metabolites' threads stage the same pulse, and Windows refuses
# to open a file another thread is still writing (PermissionError in filecmp)
_STAGE_LOCK = threading.Lock()


#**************************************************************************************************#
#                                             Backend                                              #
#**************************************************************************************************#
#                                                                                                  #
# Defines the backend structure for the simulations. Inherit from this class to create a new       #
# simulation backend with all mandatory attributes and methods.                                    #
#                                                                                                  #
#**************************************************************************************************#
class Backend:
    def __init__(self):
        self.name = None

        # Human-friendly label shown inside the per-category dropdown.
        # Defaults to `name` if a subclass doesn't override it. The GUI uses
        # `display_name` for the visible label but always identifies the
        # backend by `name` (so tests, scripts, and `BasisREMY.set_backend()`
        # keep working with the stable identifier).
        self.display_name = None

        # Top-level category this backend belongs to. The GUI groups backends
        # by category, exposing a Category combo and then a Backend combo.
        # New backends MUST set this; existing ones default to a sensible
        # value via the legacy mapping in core.basisremy.
        self.category: str = 'Other'

        # Octave runtime management
        self.requires_octave = False  # Set to True in subclasses that need Octave
        self.octave = None  # Will be initialized when needed

        # define possible metabolites
        self.metabs = {}

        # dropdown options
        self.dropdown = {}

        # add file selection fields
        self.file_selection = []

        # {key: word}: a non-numeric value a numeric field also accepts (spant's Linewidth
        # 'per molecule')
        self.words = {}

        # define dictionary of mandatory parameters
        self.mandatory_params = {}

        # define dictionary of optional parameters
        self.optional_params = {}

        # Keys whose value changes affect WHICH parameters are visible in
        # the GUI (e.g. selecting MEGA in MRSCloud reveals Edit On/Off).
        # The GUI rebuilds the parameter panel whenever one of these keys
        # changes. Backends override this set as needed.
        self.schema_affecting_keys: set[str] = set()

        # Mode support - every backend has at least 'Default'
        # Subclasses override to add more modes
        self.modes = ['Default']
        self.current_mode = 'Default'

        # Internal scratch directory for backends that need to write intermediate
        # files (FID-A, MRSCloud). Allocated lazily by `ensure_workdir()`. It is
        # NOT exposed to the user — final export is handled by core.exporters.
        self._workdir = None

    # ------------------------------------------------------------------ work dir
    def ensure_workdir(self) -> str:
        """Return (and lazily create) a private scratch directory for this run.

        Backends that wrap MATLAB/Octave scripts often need to write intermediate
        artifacts. This directory is internal — users see exports only through
        the Export dialog (core/exporters.py).
        """
        import os, tempfile, time
        if self._workdir is None or not os.path.isdir(self._workdir):
            base = os.path.join(os.path.abspath('./output'), '.basisremy_work')
            os.makedirs(base, exist_ok=True)
            tag = (self.name or 'backend').replace(' ', '_').lower()
            self._workdir = tempfile.mkdtemp(
                prefix=f'{tag}_{time.strftime("%Y%m%d_%H%M%S")}_',
                dir=base,
            )
            # scratch only (staged pulse files, intermediate .mat): remove it
            # when the process ends instead of piling up one per run
            import atexit
            import shutil
            atexit.register(shutil.rmtree, self._workdir, ignore_errors=True)
        return self._workdir

    def _stage_into_workdir(self, src_path) -> str:
        """Copy ``src_path`` into this run's workdir and return the copy's path.

        Octave may run inside Docker, where only the project tree is mounted —
        a user-picked file elsewhere on the host (e.g. under $HOME) would be
        unreachable from the container without this staging step.
        """
        import filecmp, os, shutil
        from basisremy.core.pulse_library import resolve_pulse
        workdir = self.ensure_workdir()
        with _STAGE_LOCK:
            src_path = resolve_pulse(src_path, workdir)   # 'standard:<name>' -> generated file
            dest = os.path.join(workdir, os.path.basename(src_path))
            if os.path.abspath(src_path) != os.path.abspath(dest):
                # two different files of one name (refocusing and editing 'pulse.pta') must not
                # overwrite each other; the same file is not written again under a running Octave
                stem, ext = os.path.splitext(dest)
                n = 1
                while os.path.exists(dest) and not filecmp.cmp(src_path, dest, shallow=False):
                    dest, n = f"{stem}_{n}{ext}", n + 1
                if not os.path.exists(dest):
                    shutil.copy2(src_path, dest)
        return dest

    def cleanup_workdir(self):
        """Best-effort removal of the internal scratch directory."""
        import os, shutil
        if self._workdir and os.path.isdir(self._workdir):
            shutil.rmtree(self._workdir, ignore_errors=True)
        self._workdir = None

    def get_modes(self):
        """Return list of available modes for this backend"""
        return self.modes

    def get_current_mode(self):
        """Return currently selected mode"""
        return self.current_mode

    def set_mode(self, mode):
        """
        Set the current mode and return parameters for that mode.

        Subclasses should override get_params_for_mode() to define
        mode-specific parameter sets.

        Args:
            mode: One of the values from self.modes

        Returns:
            dict: Parameters to display for this mode
        """
        if mode not in self.modes:
            raise ValueError(f"Unknown mode '{mode}'. Available: {self.modes}")
        self.current_mode = mode
        return self.get_params_for_mode(mode)

    def get_params_for_mode(self, mode=None):
        """
        Return parameters to display in GUI for the given mode.

        Default implementation returns all mandatory_params.
        Subclasses override this to return mode-specific parameter sets.

        Args:
            mode: Mode name (uses current_mode if None)

        Returns:
            dict: Parameters to show in GUI
        """
        return dict(self.mandatory_params)

    def initialize_octave(self, prefer_docker=None, verbose=False):
        """
        Initialize Octave runtime if required by this backend.

        Args:
            prefer_docker: If True, try Docker first, if False local first; None leaves it to
                OctaveManager (local first unless BASISREMY_OCTAVE_RUNTIME=docker)
            verbose: Enable verbose output for debugging

        Returns:
            True, also when the backend needs no Octave

        Raises:
            RuntimeError: If Octave is required but cannot be initialized
        """
        if not self.requires_octave:
            return True

        from basisremy.core.octave_manager import OctaveManager
        manager = OctaveManager(verbose=verbose)

        try:
            self.octave = manager.initialize_octave(prefer_docker=prefer_docker)

            # If using Docker, check for and clean up old processes
            # (hasattr is unsafe here: oct2py resolves unknown attributes in the
            # Octave workspace and raises Oct2PyError for a local instance)
            from basisremy.docker.docker_octave import DockerOctave
            if isinstance(self.octave, DockerOctave):
                existing = self.octave.check_running_processes()   # ours only
                if existing:
                    print(f"⚠️  Found {len(existing)} stale Octave process(es) "
                          f"from this session")
                    print("   Cleaning up...")
                    self.octave.kill_running_processes()
                    print("✓ Ready for new simulation")

            return True
        except RuntimeError as e:
            raise RuntimeError(f"Failed to initialize Octave for {self.name} backend:\n{e}")

    def update_from_backend(self, backend):
        # Update the backend parameters from another backend instance, transferring
        # only the values that make sense across backends (scan-physics params like
        # Samples, Bandwidth, TE, Bfield, …).
        #
        # Keys intentionally excluded from the transfer:
        #   'Sequence'    – options differ completely per backend (e.g. MRSCloud uses
        #                   combined labels like 'MEGA-PRESS'; FID-A uses 'Spin Echo').
        #                   Blindly copying a stale value breaks the dropdown.
        #   'Metabolites' – each backend uses its own name conventions; copying a
        #                   MRSCloud list into a FID-A backend produces names the FID-A
        #                   spinSystems.mat library does not recognise.
        _skip = {'Sequence', 'Metabolites'}

        # Metabolite on/off state moves by identity ('Ins' → 'mI' → 'ins'), see
        # core/metabolite_identity.py; names without a counterpart are left alone.
        theirs, ours = getattr(backend, 'category', None), getattr(self, 'category', None)
        carried = {metabolite_identity(k, theirs): v for k, v in backend.metabs.items()}
        for k in self.metabs:
            if metabolite_identity(k, ours) in carried:
                self.metabs[k] = carried[metabolite_identity(k, ours)]
        # a word one engine takes in a numeric field (spant's 'per molecule') is no value here
        self.mandatory_params.update({k: v for k, v in backend.mandatory_params.items()
                                      if k in self.mandatory_params and k not in _skip
                                      and v != backend.words.get(k)})
        self.optional_params.update({k: v for k, v in backend.optional_params.items()
                                     if k in self.optional_params})

        # Rebuild the Metabolites list from the (possibly updated) metabs dict so the
        # new backend's checkboxes reflect the shared enabled/disabled state.
        if hasattr(self, '_refresh_metab_list'):
            self._refresh_metab_list()
        elif 'Metabolites' in self.mandatory_params:
            self.mandatory_params['Metabolites'] = [k for k, v in self.metabs.items() if v]

        # note: dropdown option lists are never copied, they are backend-specific.

    def map_sequence_in(self, seq: str) -> 'str | None':
        """Translate a sequence name from another backend into this backend's
        own vocabulary.

        Default implementation: exact case-insensitive match against this
        backend's Sequence dropdown options.  Backends override this to handle
        cross-backend synonyms.

        Returns the matched option string, or None if no plausible mapping
        exists (the caller then keeps the Sequence the new backend already
        holds: the one parsed from the loaded file, if any).
        """
        options = self.dropdown.get('Sequence', [])
        if not options or not seq:
            return None
        seq_l = seq.strip().lower()
        for opt in options:
            if opt.lower() == seq_l:
                return opt
        return None

    def parseREMY(self, MRSinMRS):
        # parse REMY output to parameters and optional parameters for the backend
        raise NotImplementedError("This method should be overridden by subclasses.")

    def parseProtocol(self, protocol):
        # parse the sequence name from the raw MRS data protocol to
        # a backend-specific sequence name if needed
        raise NotImplementedError("This method should be overridden by subclasses.")

    # the nuclei whose spin systems the engine ships; spant adds 31P
    nuclei = ('1H',)

    def require_nucleus(self, params):
        """Raise for a nucleus the engine has no spin systems for: the scan would come back as
        a basis set of another nucleus at the wrong frequency."""
        from basisremy.core.field import nucleus_of
        nucleus = nucleus_of(params)
        if nucleus not in self.nuclei:
            engine = getattr(self, 'category', None) or self.name
            hint = '' if nucleus != '31P' else ' spant simulates 31P (Pulse-acquire and Spin Echo).'
            raise ValueError(f"The scan's nucleus is {nucleus}; {engine} simulates "
                             f"{' and '.join(self.nuclei)} only.{hint}")

    @staticmethod
    def press_split(te, tau1, tau2, who='PRESS'):
        """(Tau 1, Tau 2) in ms of a PRESS echo: a blank one is the rest of TE (both blank:
        TE/2 each); two given values must add up to TE, or the basis would carry a TE the
        simulation did not run at. Without a TE both must be given."""
        def num(v):
            return None if v is None or (isinstance(v, str) and not v.strip()) else float(v)
        te, tau1, tau2 = num(te), num(tau1), num(tau2)
        if te is None:
            if tau1 is None or tau2 is None:
                raise ValueError(f"{who}: 'TE' (or both 'Tau 1' and 'Tau 2') is required.")
            return tau1, tau2
        if tau1 is None and tau2 is None:
            return te / 2.0, te / 2.0
        if tau1 is None:
            tau1 = te - tau2
        elif tau2 is None:
            tau2 = te - tau1
        if tau1 <= 0 or tau2 <= 0 or abs(tau1 + tau2 - te) > 0.01:
            raise ValueError(
                f"{who}: Tau 1 ({tau1:g} ms) + Tau 2 ({tau2:g} ms) must equal TE ({te:g} ms).")
        return tau1, tau2

    @staticmethod
    def require_one_field(params):
        """Raise when 'Bfield' and 'Center Freq' name different fields: some engines read the
        one, some the other, so a sheet where only one was changed would simulate at two fields."""
        try:
            b0, cf = float(params.get('Bfield')), float(params.get('Center Freq'))
        except (TypeError, ValueError):
            return                                   # one of them is not set: nothing to compare
        cf = cf / 1e6 if cf > 1000 else cf           # Hz -> MHz
        if cf < 20 or b0 <= 0:                       # a ppm centre (FID-A shaped), not a frequency
            return
        from basisremy.core.field import gamma_mhz_per_t, nucleus_of
        gamma = gamma_mhz_per_t(nucleus_of(params))
        if abs(cf - gamma * b0) > 0.005 * cf:
            raise ValueError(
                f"Bfield ({b0:g} T = {gamma * b0:.2f} MHz) and Center Freq ({cf:g} MHz) "
                f"disagree: set both to the same field.")

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        raise NotImplementedError("This method should be overridden by subclasses.")

    def _required(self, params, key) -> float:
        """A positive number the run needs: a blank one stops it with the field's name (it used
        to run on a stand-in: TM 10, a 5 ms pulse, a 14 / 20 ms editing pulse)."""
        try:
            value = float(params.get(key))
        except (TypeError, ValueError):
            value = None
        if value is None or not value > 0:
            raise ValueError(f"{self.name}: '{key}' is missing or not a positive number.")
        return value

    # ------------------------------------------------------------ parallel runs
    @staticmethod
    def octave_workers() -> int:
        """Octave processes to run at once: $BASISREMY_OCTAVE_WORKERS, else
        half the CPUs, at most 4 (each Octave holds a few hundred MB)."""
        env = os.environ.get('BASISREMY_OCTAVE_WORKERS')
        if env:
            try:
                return max(1, int(env))
            except ValueError:
                pass
        return max(1, min(4, (os.cpu_count() or 2) // 2))

    def setup_octave_paths(self, octave=None):
        """Put this backend's adapters on the path of ``octave`` (default:
        ``self.octave``). Octave backends override it."""

    def _octave_sessions(self, n):
        """``n`` sessions ready for this backend: the Docker runner is
        reentrant (one octave-cli process per call), so it is shared; a local
        Octave is one process, so extra oct2py sessions are spawned with the
        same paths. Returns (sessions, sessions_to_close)."""
        try:
            from oct2py import Oct2Py
        except ImportError:
            Oct2Py = None
        if n <= 1 or Oct2Py is None or not isinstance(self.octave, Oct2Py):
            # Docker runner (or anything that is not a single local Octave
            # process): reentrant, shared by every worker
            return [self.octave] * max(1, n), []
        extra = []
        try:
            for _ in range(n - 1):
                session = Oct2Py()
                extra.append(session)
                self.setup_octave_paths(session)
        except BaseException:
            for session in extra:                    # do not leave the ones already started
                try:
                    session.exit()
                except Exception:                    # noqa: BLE001
                    pass
            raise
        return [self.octave] + extra, extra

    def simulate_in_parallel(self, items, work, progress_callback=None, stop_event=None):
        """Run ``work(octave_session, item)`` for every item over several Octave
        processes and return ``{item: result}`` in the order of ``items``.
        Progress counts completed items; a set ``stop_event`` stops submitting
        (running items finish); the first failure is raised after the others
        are canceled."""
        items = list(items)
        n = min(self.octave_workers(), len(items))
        sessions, to_close = self._octave_sessions(n)
        free = queue.Queue()
        for s in sessions:
            free.put(s)
        results = {}
        failed = threading.Event()      # set by the failing worker itself: a freed worker must
                                        # not start the next item before the caller cancels it

        def task(item):
            if failed.is_set() or (stop_event and stop_event.is_set()):
                return item, None
            session = free.get()
            try:
                if failed.is_set():
                    return item, None
                return item, work(session, item)
            except BaseException:
                failed.set()
                raise
            finally:
                free.put(session)

        try:
            with ThreadPoolExecutor(max_workers=max(1, n)) as pool:
                futures = []
                for item in items:
                    if stop_event and stop_event.is_set():
                        print(f"  ⏹  Stopped before simulating {item}.")
                        break
                    futures.append(pool.submit(task, item))
                done = 0
                try:
                    for fut in as_completed(futures):
                        item, result = fut.result()
                        if result is not None:
                            results[item] = result
                        done += 1
                        if progress_callback:
                            progress_callback(done, len(items))
                except BaseException:
                    for fut in futures:
                        fut.cancel()
                    # the runs still going are discarded: stop them, or leaving the pool
                    # below waits (minutes) for each to finish
                    try:
                        from basisremy.docker.docker_octave import DockerOctave
                        if isinstance(self.octave, DockerOctave):
                            self.octave.kill_running_processes()
                    except Exception:                        # noqa: BLE001 - the failure matters
                        pass
                    raise
        finally:
            for s in to_close:
                try:
                    s.exit()
                except Exception:
                    pass
        return {item: results[item] for item in items if item in results}
