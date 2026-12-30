####################################################################################################
#                                         fida_backends.py                                         #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 25/04/26                                                                                #
#                                                                                                  #
# Purpose: One-stop module for the entire "FID-A" backend family. Each FID-A simulation entry      #
#          point under externals/fidA/simulationTools/ is exposed as a small subclass of           #
#          FidaBackend. They all share:                                                            #
#            * the spinSystems.mat metabolite library                                              #
#            * Octave path setup                                                                   #
#            * REMY → param parsing                                                                #
#            * the per-metabolite driver loop                                                      #
#                                                                                                  #
#          Only the parameter schema and the `kind` dispatched into the shared Octave adapter      #
#          (adapters/backends/fida_run.m) differ between subclasses. FidaIdeal is the              #
#          ex-"LCModel" backend, now living natively under FID-A.                                  #
#                                                                                                  #
####################################################################################################


from __future__ import annotations

import os
import re

import numpy as np

from basisremy.backends.base import Backend
from basisremy.core.pulse_library import siemens_refocusing


# --------------------------------------------------------------------------- defaults
# Default metabolite map (matches the entries available in
# externals/fidA/simulationTools/metabolites/spinSystems.mat).
_DEFAULT_FIDA_METABS = {
    'Ace': False, 'Ala': False, 'Asc': True,  'Asp': False, 'Ch':  False, 'Cit': False,
    'Cr':  True,  'EtOH': False,'GABA': True, 'GPC': True,  'GSH': True,
    'Glc': True,  'Gln': True,  'Glu': True,  'Gly': True,  'H2O': False,
    'Ins': True,  'Lac': True,  'Lip': False, 'NAA': True,  'NAAG': True,
    'PCh': True,  'PCr': True,  'PE':  True,  'Phenyl': False,
    'Ref0ppm': False, 'Scyllo': True, 'Ser': False, 'Tau': True, 'Tyros': False,
}


# FID-A has no built-in defaults: its run scripts (externals/fidA/exampleRunScripts) set them per
# sequence. A scan's slab keeps the script's fov / slab ratio (Julian, 21 Dec 2026); Spinach,
# which publishes no MRS sequence, takes the same.
FIDA_SCRIPTS = {
    'press':       {'src': 'run_simPressShaped_fast.m', 'centre': 2.3, 'n': 32,
                    'ratio': 4 / 1.66, 'lw': 2.0},
    'slaser':      {'src': 'run_simSemiLASERShaped_fast.m', 'centre': 2.3, 'n': 32,
                    'ratio': 3 / 2, 'lw': 2.0},
    'steam':       {'src': 'run_simSteamShaped.m', 'centre': 2.7, 'n': 9, 'ratio': 5 / 2.5,
                    'lw': 1.0, 'tm': 32.0},
    'spinecho':    {'src': 'run_simSpinEchoShaped.m', 'centre': 4.65, 'n': 32,
                    'ratio': 4 / 1.66, 'lw': 2.0},          # sim_spinecho_shaped: 4.65 fixed
    'mega':        {'src': 'run_simMegaPressShaped_fast.m', 'centre': 3.0, 'n': 8,
                    'ratio': 5 / 3, 'lw': 2.0, 'on': 1.88, 'off': 7.5, 'tp': 14.0, 'te1': 10.0},
    'mega_edit':   {'src': 'run_simMegaPressShapedEdit.m', 'centre': 3.0, 'lw': 2.0,
                    'on': 1.88, 'off': 7.4, 'tp': 20.0, 'te1': 10.0},
    'megaspecial': {'src': 'run_simMegaSpecialShaped.m', 'centre': 3.0, 'n': 12,
                    'ratio': 4.4 / 3, 'lw': 2.0, 'on': 1.88, 'off': 7.5, 'tp': 14.0},
    'ideal':       {'src': 'run_simExampleBasisSet.m', 'lw': 2.0},
}
_THK = 2.0      # the sheet's slab until a scan gives one [cm]
# FID-A's shaped run scripts play each refocusing (STEAM: excitation) pulse resampled to 100 points
# (rf_resample; universal-ref 3.2 %, sinc-ref 0.6 % below the full waveform at 1.6x the speed;
# 22 Dec 2026). The sheet's advanced 'Points per Pulse'; 'all' plays every sample
_FIDA_POINTS = 100
# ideal editing flips every spin within +-band/2 of 'Edit On'. FID-A's scripts write the flips by hand
# (GABA ON [0 0 180 180 0 0]: the 1.888 ppm pair only); 0.5 ppm reproduces that, 1.0 also flipped
# GABA's 2.284 pair (a real 14 ms pulse: 36 %). At 1.88 ppm GSH's 2.15 ppm spins stay out (Julian,
# 22 Dec 2026)
_FIDA_EDIT_BAND = 0.5


def script_fov(script: str, thk) -> float | None:
    """The simulated extent [cm] FID-A's run script for ``script`` gives a slab of ``thk`` cm."""
    try:
        return round(FIDA_SCRIPTS[script]['ratio'] * float(thk), 3)
    except (KeyError, TypeError, ValueError):
        return None


def pulse_points(who: str, value) -> int:
    """The points FID-A's rf_resample makes of each pulse; 0 for 'all' (the waveform as given)."""
    if str(value).strip().lower() == 'all':
        return 0
    try:
        n = float(value)
    except (TypeError, ValueError):
        n = 0
    if n < 1:
        raise ValueError(f"{who}: 'Points per Pulse' must be 'all' or a number of at least 1.")
    return int(n)


def _shaped_params(extra: dict | None = None, script: str = 'press') -> dict:
    """Common parameter sheet for shaped 2-D-localized FID-A sims, with the defaults of FID-A's
    run script for ``script``."""
    sc = FIDA_SCRIPTS[script]
    base = {
        'Samples':       None,
        'Bandwidth':     None,
        'Bfield':        None,
        'Linewidth':     sc['lw'],
        'TE':            None,
        'Flip Angle':    180.0,
        'RefTp':         5.0,
        'thkX':          _THK,
        'thkY':          _THK,
        'fovX':          script_fov(script, _THK),
        'fovY':          script_fov(script, _THK),
        'nX':            sc['n'],
        'nY':            sc['n'],
        'Sim Centre (ppm)': sc['centre'],
        'Path to Pulse': None,
        'Points per Pulse': _FIDA_POINTS,
        'Metabolites':   [],
    }
    if extra:
        base.update(extra)
    return base


# =================================================================== base class
class FidaBackend(Backend):
    """Common scaffolding for FID-A simulation wrappers.

    Subclasses set:
      * ``self.name`` / ``self.display_name``
      * ``self._kind``: string passed to ``fida_run.m`` to pick the simulator
      * ``self.mandatory_params`` (and optionally ``self.dropdown`` /
        ``self.file_selection`` / ``self.modes``)
      * ``self._build_args(params, metab)``: positional args for ``fida_run``
        AFTER the metabolite name and the ``kind`` argument

    A subclass with ``self._kind == ''`` is considered a stub — the GUI shows
    it, but ``run_simulation`` raises NotImplementedError until the matching
    branch is added inside ``adapters/backends/fida_run.m``.
    """

    _kind: str = ''      # dispatch key for fida_run.m
    _is_stub: bool = False

    def _given(self, params, key):
        """The sheet's value, else this engine's own default (its FID-A run script's)."""
        v = params.get(key)
        return self.mandatory_params.get(key) if v in (None, '') else v

    def _pulse_points(self, params):
        """'Points per Pulse' for fida_run.m / spinach_run.m: 0 plays every sample ('all')."""
        return pulse_points(self.name, params.get('Points per Pulse', _FIDA_POINTS))

    def __init__(self):
        super().__init__()
        self.category = 'FID-A'
        self.requires_octave = True
        self.metabs = dict(_DEFAULT_FIDA_METABS)
        self.optional_params = {'Nucleus': None, 'TR': None}

    # -------------------------------------------------- sequence mapping
    def map_sequence_in(self, seq: str) -> 'str | None':
        """Translate any sequence name into this FID-A backend's vocabulary: an exact,
        case-insensitive match against its Sequence options (None for the single-sequence
        backends, which have none). FidaIdeal overrides it with cross-backend synonyms."""
        options = self.dropdown.get('Sequence', [])
        if not options or not seq:
            return None
        s = seq.strip().lower()
        for opt in options:
            if opt.lower() == s:
                return opt
        return None

    # -------------------------------------------------- helpers
    def _refresh_metab_list(self):
        active = [k for k, v in self.metabs.items() if v]
        if 'Metabolites' in self.mandatory_params:
            self.mandatory_params['Metabolites'] = active

    @staticmethod
    def _make_relative(path):
        """Convert absolute paths → relative for Docker-Octave compat."""
        if path and isinstance(path, str) and os.path.isabs(path):
            try:
                return os.path.relpath(path)
            except ValueError:
                return path.replace('\\', '/')
        return path

    # -------------------------------------------------- Octave
    def setup_octave_paths(self, octave=None):
        octave = octave or self.octave
        if octave is None:
            raise RuntimeError("Octave not initialized.")
        # Fetch FID-A on first use (no-op in a source checkout).
        from basisremy.core.externals import ensure
        from basisremy.core.paths import octave_adapters_base
        ensure('fidA')
        adapters_base = octave_adapters_base(octave)
        octave.eval("warning('off', 'all');")
        # First add the FID-A tree recursively so nested helpers (e.g.
        # rfPulseTools/mklassenTools/bes.m, used by io_loadRFwaveform for
        # phase-modulated waveforms like GOIA) are resolvable. Without this,
        # shaped-pulse sims fail with "error: 'bes' undefined".
        octave.eval("addpath(genpath('./externals/fidA/'));")
        # THEN add our adapter dirs — addpath() prepends, so these now win
        # over the upstream FID-A files. We use this to:
        #   * ship a patched sim_lcmrawbasis.m
        #   * ship a non-interactive io_loadRFwaveform.m (the upstream one
        #     calls plot()/input() for phase-modulated pulses, which fails
        #     in headless Docker Octave with "ft_text_renderer: invalid
        #     bounding box, cannot render, unable to create graphics handle").
        octave.addpath(adapters_base + '/backends/')

    # -------------------------------------------------- REMY
    def parseREMY(self, MRSinMRS):
        mandatory = {
            'Samples':     MRSinMRS.get('NumberOfDatapoints', None),
            'Bandwidth':   MRSinMRS.get('SpectralWidth', None),
            'Bfield':      MRSinMRS.get('B0', None),
            'TE':          MRSinMRS.get('TE', None),
            'Center Freq': MRSinMRS.get('Center Freq', None),
        }
        # Only keys this backend actually exposes.
        mandatory = {k: v for k, v in mandatory.items()
                     if k in self.mandatory_params}
        optional = {
            'Nucleus':         MRSinMRS.get('Nucleus', None),
            'TR':              MRSinMRS.get('TR', None),
            'Model':           MRSinMRS.get('Model', None),
            'SoftwareVersion': MRSinMRS.get('SoftwareVersion', None),
            'BodyPart':        MRSinMRS.get('BodyPart', None),
        }
        return mandatory, optional

    def parseProtocol(self, protocol):
        return protocol

    # -------------------------------------------------- edited sub-spectra
    def _run_on_off_subspectra(self, params, base_args,
                               progress_callback=None, stop_event=None):
        """Run each metabolite twice (edit ON / OFF) and return the flat
        '<metab> (ON/OFF/DIFF)' basis convention used by edited backends."""
        kind = self.active_kind()

        def work(octave, metab):
            fids = {}
            for label, flag in (('ON', 1), ('OFF', 0)):
                fid_re, fid_im, _npts, _sw, _cf = octave.feval(
                    'fida_run', metab, kind, *base_args, flag, nout=5,
                )
                fids[label] = (np.asarray(fid_re, dtype=float).flatten()
                               + 1j * np.asarray(fid_im, dtype=float).flatten())
            return fids

        basis = {}
        per_metab = self.simulate_in_parallel(params.get('Metabolites') or [], work,
                                              progress_callback, stop_event)
        for metab, fids in per_metab.items():
            basis[f'{metab} (ON)'] = fids['ON']
            basis[f'{metab} (OFF)'] = fids['OFF']
            basis[f'{metab} (DIFF)'] = fids['ON'] - fids['OFF']
        return basis

    # -------------------------------------------------- per-subclass hook
    def _build_args(self, params, metab):
        """Positional args (AFTER metab + kind) for ``fida_run.m``."""
        raise NotImplementedError

    # -------------------------------------------------- driver
    def active_kind(self):
        """`fida_run.m` kind for the current mode (subclasses with modes
        override this)."""
        return self._kind

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        if self._is_stub or not self._kind:
            raise NotImplementedError(
                f"{self.name}: this FID-A wrapper is a stub. The schema is "
                "complete but the matching branch in adapters/backends/"
                "fida_run.m has not been implemented yet. See FidaIdeal / "
                "FidaPressShaped (kinds 'ideal' / 'press_shaped') for the "
                "canonical reference."
            )

        if self.octave is None:
            print("Initializing Octave runtime...")
            self.initialize_octave()
        self.setup_octave_paths()
        self.ensure_workdir()

        kind = self.active_kind()

        def work(octave, metab):
            extra_args = self._build_args(params, metab)
            fid_re, fid_im, _npts, _sw, _cf = octave.feval(
                'fida_run', metab, kind, *extra_args, nout=5,
            )
            # FID-A's sim_readout stores `out.specs = fftshift(ifft(out.fids))`
            # with a ppm axis `ppm = -freq/larmor + 4.65`.  fida_run.m returns
            # out.fids directly (no conjugation applied), so the FID oscillates
            # at -(δ - centreFreq)*larmor Hz for a metabolite at δ ppm.  Our
            # GUI computes `fftshift(fft(fid))` and uses a ppm axis
            # `+freq/larmor + 4.65`.  fft of a −f0 signal peaks at −f0 →
            # maps to (−f0/larmor + 4.65) ppm — which correctly equals δ ppm
            # when centreFreq = 4.65.  No conjugation needed here.
            return (np.asarray(fid_re, dtype=float).flatten()
                    + 1j * np.asarray(fid_im, dtype=float).flatten())

        # metabolites run concurrently over several Octave processes
        return self.simulate_in_parallel(params.get('Metabolites') or [], work,
                                         progress_callback, stop_event)


# =================================================================== Ideal (ex-LCModel)
class FidaIdeal(FidaBackend):
    """sim_lcmrawbasis: ideal-pulse Spin Echo / PRESS / STEAM / LASER.

    Canonical "Ideal" entry under the FID-A category. This is the renamed
    successor of the historical ``LCModelBackend``: same simulator (FID-A's
    ``sim_lcmrawbasis``), different home.
    """

    _kind = 'ideal'

    def __init__(self):
        super().__init__()
        self.name = 'FidaIdeal'
        self.display_name = 'Ideal (SE / PRESS / STEAM / LASER)'

        self.dropdown = {
            'Sequence': ['Spin Echo', 'PRESS', 'STEAM', 'LASER'],
        }
        self.mandatory_params = {
            'Sequence':    None,
            'Samples':     None,
            'Bandwidth':   None,
            'Bfield':      None,
            'Linewidth':   FIDA_SCRIPTS['ideal']['lw'],
            'TE':          None,
            'TE2':         0,
            'TM':          FIDA_SCRIPTS['steam']['tm'],
            'Metabolites': [],
        }
        # TM is only shown for STEAM — rebuild the panel on Sequence changes.
        self.schema_affecting_keys = {'Sequence'}
        self._refresh_metab_list()

    def get_params_for_mode(self, mode=None):
        # TM applies to STEAM only, TE2 (the PRESS echo split) to PRESS only.
        params = dict(self.mandatory_params)
        if params.get('Sequence') != 'STEAM':
            params.pop('TM', None)
        if params.get('Sequence') != 'PRESS':
            params.pop('TE2', None)
        return params

    # ---- sequence mapping ----------------------------------------------
    def map_sequence_in(self, seq: str) -> 'str | None':
        """Translate an arbitrary sequence name into FidaIdeal's vocabulary."""
        if not seq:
            return None
        s = seq.strip().lower()
        # Exact match
        for opt in self.dropdown.get('Sequence', []):
            if opt.lower() == s:
                return opt
        if 'mega' in s or 'hermes' in s or 'herc' in s:
            return None
        # Cross-backend synonyms
        if 'steam' in s:
            return 'STEAM'
        if re.search(r'(?<!sup)press', s):
            return 'PRESS'
        if 'spin echo' in s or 'spinecho' in s or s == 'se':
            return 'Spin Echo'
        if 'laser' in s and 'mega' not in s and 'slaser' not in s and 'semi' not in s:
            return 'LASER'
        # sLASER, MEGA-*, HERMES, HERCULES — no equivalent in FidaIdeal
        return None

    # ---- REMY ---------------------------------------------------------
    def parseREMY(self, MRSinMRS):
        mandatory, optional = super().parseREMY(MRSinMRS)
        mandatory['Sequence'] = self.parseProtocol(MRSinMRS.get('Protocol', None))
        # extra optional fields used by the export dialog
        for k in ('Manufacturer', 'NumberOfAverages', 'WaterSuppression',
                  'BodyPart', 'VOI', 'AnteriorPosteriorSize', 'LeftRightSize',
                  'CranioCaudalSize'):
            if k in MRSinMRS:
                optional[k.replace('Manufacturer', 'System')] = MRSinMRS[k]
        return mandatory, optional

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        p = str(protocol).lower()
        if 'mega' in p or 'hermes' in p or 'herc' in p:
            return None      # an edited scan is not the plain sequence of its localisation
        if 'slaser' in p:
            print("Warning: FidaIdeal does not support sLASER. Switch backend.")
            return None
        if re.search(r'(?<!sup)press', p) or 'svs_se' in p:   # svs_se: Siemens product PRESS
            return 'PRESS'                                     # (not 'unsuppressed')
        if 'steam' in p:      return 'STEAM'
        # 'laser' must be tested before the bare 'se' substring — "laser"
        # contains "se", which used to shadow this branch entirely.
        if 'laser' in p:      return 'LASER'
        # SPECIAL: the add/subtract of the adiabatic inversion leaves a spin echo at TE
        if 'special' in p:    return 'Spin Echo'
        if 'spin' in p or re.search(r'(^|[^a-z])se([^a-z]|$)', p): return 'Spin Echo'
        return None

    # ---- args ---------------------------------------------------------
    _VALID_SEQUENCES = {'Spin Echo': 'se', 'PRESS': 'p', 'STEAM': 'st', 'LASER': 'l'}

    @staticmethod
    def _seq_to_fida(seq):
        mapped = FidaIdeal._VALID_SEQUENCES.get(seq)
        if mapped is None:
            valid = list(FidaIdeal._VALID_SEQUENCES.keys())
            raise ValueError(
                f"FidaIdeal: unrecognized Sequence '{seq}'. "
                f"Please choose one of: {valid}. "
                f"If REMY set this from the file's Protocol (e.g. 'UnEdited'), "
                f"the protocol wasn't recognized — select the sequence manually."
            )
        return mapped

    def _build_args(self, params, metab):
        # workdir for the FID-A-side .RAW writes (kept for parity with the
        # original sim_lcmrawbasis flow; the adapter ignores it but it
        # keeps the path structure consistent across runs).
        out = self._make_relative(self.ensure_workdir()) + os.sep
        seq = params['Sequence']
        te = float(params['TE'])
        if seq == 'STEAM':
            tau1, tau2 = te, self._required(params, 'TM')   # sim_steam: (TE, TM)
        elif seq == 'PRESS':
            # sim_press evolves tau1/2 - 180 - (tau1+tau2)/2 - 180 - tau2/2 with
            # TE = tau1 + tau2. 'TE2' is the second echo; blank or 0 means a
            # symmetric PRESS (TE/2 each). Passing (TE, 0) — the old behaviour —
            # put the second 180 right before the readout, i.e. a spin echo:
            # singlets were unaffected, strongly coupled spins (Glu) were not.
            te2 = float(params.get('TE2') or 0)
            tau2 = te2 if te2 > 0 else te / 2.0
            tau1 = te - tau2
        else:
            tau1, tau2 = te, 0.0   # spin echo / LASER use tau1 only
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            tau1,
            tau2,
            self._seq_to_fida(seq),
            out,
        ]


# =================================================================== PRESS shaped
class FidaPressShaped(FidaBackend):
    """PRESS with a shaped refocusing pulse on a spatial grid — FID-A's fast
    method (Zhang 2017): first pulse over the x grid, second over the y grid,
    nX + nY runs with coherence-order filtering instead of nX × nY."""

    _kind = 'press_shaped'

    def __init__(self):
        super().__init__()
        self.name = 'FidaPressShaped'
        self.display_name = 'PRESS shaped'
        self.file_selection = ['Path to Pulse']
        self.mandatory_params = _shaped_params({
            'Tau 1': None,   # ms; defaults to TE/2 if blank
            'Tau 2': None,
            'Path to Pulse': 'standard:sinc-ref',   # open pulse until a vendor file is picked
        })
        # Move Tau 1/Tau 2 right after TE for a nicer GUI ordering.
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        return 'PRESS' if 'press' in str(protocol).lower() else None

    def _build_args(self, params, metab):
        tau1, tau2 = self.press_split(params.get('TE'), params.get('Tau 1'),
                                      params.get('Tau 2'), self.name)

        pulse_src = params.get('Path to Pulse')
        if not pulse_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' is required (refocusing waveform).")
        # Stage the waveform inside the (mounted) workdir — the picked file may
        # live outside the tree the Docker container can see.
        pulse_path = self._make_relative(self._stage_into_workdir(pulse_src))

        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(tau1), float(tau2),
            pulse_path,
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'thkY')),
            float(self._given(params, 'fovX')),
            float(self._given(params, 'fovY')),
            int(float(self._given(params, 'nX'))),
            int(float(self._given(params, 'nY'))),
            float(params.get('Flip Angle') or 180.0),
            # rotating-frame centre of the shaped-pulse simulation, in ppm
            float(self._given(params, 'Sim Centre (ppm)')),
            self._pulse_points(params),
        ]


# =================================================================== Shaped
# (A future not-yet-implemented backend can set `_is_stub = True` on its
# class to get the GUI's "(in development)" treatment and the guarded
# NotImplementedError in run_simulation.)

class FidaSemiLaserShaped(FidaBackend):
    """semi-LASER (Öz 2018) with one shaped AFP waveform for both refocusing
    pairs on a spatial grid. 'Standard' uses FID-A's fast method (Zhang 2017:
    the X pair over the x grid, the Y pair over the y grid, nX + nY runs,
    coherence-order filtered — r = 0.99 against the phase cycle at a fifth of
    the cost); 'Phase cycled' runs FID-A's explicit 4-step cycle on the full
    nX × nY grid. FID-A's own `sim_semiLASER_shaped` is not used: it ignores
    its centreFreq / flipAngle arguments (`nargin < 18` in a 14-argument
    function)."""

    _kind = 'semilaser_shaped'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaSemiLaserShaped', 'semi-LASER shaped'
        self.modes = ['Standard', 'Phase cycled']
        self.current_mode = 'Standard'
        self.file_selection = ['Path to Pulse']
        # open GOIA-WURST (4.5 ms, 10 kHz) until a vendor file is picked
        self.mandatory_params = _shaped_params({'Path to Pulse': 'standard:goia-wurst', 'RefTp': 4.5},
                                               'slaser')
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        p = str(protocol).lower()
        return 'sLASER' if ('slaser' in p or 'semi' in p) else None

    def parseREMY(self, MRSinMRS):
        mandatory, optional = super().parseREMY(MRSinMRS)
        pulse = siemens_refocusing(MRSinMRS.get('RFPulseNames'))
        if pulse:                             # header names a hyperbolic-secant AFP
            mandatory['Path to Pulse'], mandatory['RefTp'] = pulse
        return mandatory, optional

    def _stage_pulse(self, params):
        pulse_src = params.get('Path to Pulse')
        if not pulse_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' is required (AFP waveform, "
                f"e.g. a GOIA pulse).")
        return self._make_relative(self._stage_into_workdir(pulse_src))

    def active_kind(self):
        # 'Phase cycled': FID-A's 4-step refocusing phase cycle
        # (run_simSemiLASERShaped_phCyc.m) - 4x the simulations.
        return ('semilaser_shaped_phcyc' if self.current_mode == 'Phase cycled'
                else 'semilaser_shaped')

    def _build_args(self, params, metab):
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(params['TE']),
            self._stage_pulse(params),
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'thkY')),
            float(self._given(params, 'fovX')),
            float(self._given(params, 'fovY')),
            int(float(self._given(params, 'nX'))),
            int(float(self._given(params, 'nY'))),
            float(params.get('Flip Angle') or 180.0),
            float(self._given(params, 'Sim Centre (ppm)')),
            self._pulse_points(params),
        ]


class FidaSteamShaped(FidaBackend):
    """sim_steam_shaped: STEAM with shaped 90° pulses + spatial grid."""

    _kind = 'steam_shaped'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaSteamShaped', 'STEAM shaped'
        self.file_selection = ['Path to Pulse']
        # open sinc excitation (2 ms) until a vendor file is picked
        self.mandatory_params = _shaped_params({'TM': FIDA_SCRIPTS['steam']['tm'],
                                                'Path to Pulse': 'standard:sinc-exc',
                                                'RefTp': 2.0}, 'steam')
        # STEAM pulses are 90° excitations, not 180° refocusers
        self.mandatory_params['Flip Angle'] = 90.0
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        return 'STEAM' if 'steam' in str(protocol).lower() else None

    def _build_args(self, params, metab):
        pulse_src = params.get('Path to Pulse')
        if not pulse_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' is required (excitation waveform).")
        pulse_path = self._make_relative(self._stage_into_workdir(pulse_src))
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(params['TE']),
            self._required(params, 'TM'),
            pulse_path,
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'thkY')),
            float(self._given(params, 'fovX')),
            float(self._given(params, 'fovY')),
            int(float(self._given(params, 'nX'))),
            int(float(self._given(params, 'nY'))),
            float(params.get('Flip Angle') or 90.0),
            float(self._given(params, 'Sim Centre (ppm)')),
            self._pulse_points(params),
        ]


class FidaSpinEchoShaped(FidaBackend):
    """sim_spinecho_shaped: 1-D shaped refocusing with a subtractive
    [0°, 90°] phase cycle (per FID-A's run_simSpinEchoShaped)."""

    _kind = 'spinecho_shaped'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaSpinEchoShaped', 'Spin Echo shaped'
        self.file_selection = ['Path to Pulse']
        self.mandatory_params = _shaped_params({'Path to Pulse': 'standard:sinc-ref'}, 'spinecho')
        # sim_spinecho_shaped fixes its centre at 4.65 ppm itself: no field for it (23 Dec 2026)
        for k in ('thkY', 'fovY', 'nY', 'Flip Angle', 'Sim Centre (ppm)'):
            self.mandatory_params.pop(k, None)
        self._refresh_metab_list()

    def _build_args(self, params, metab):
        pulse_src = params.get('Path to Pulse')
        if not pulse_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' is required (refocusing waveform).")
        pulse_path = self._make_relative(self._stage_into_workdir(pulse_src))
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(params['TE']),
            pulse_path,
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'fovX')),
            int(float(self._given(params, 'nX'))),
            self._pulse_points(params),
        ]


class FidaMegaPressShaped(FidaBackend):
    """MEGA-PRESS with real editing and/or refocusing waveforms; each
    metabolite yields '(ON)', '(OFF)', '(DIFF)' entries. Modes: edit-only
    shaped (sim_megapress_shapedEdit, ideal refocusing), fully shaped
    (sim_megapress_shaped's pulse chain with coherence-order filters in place
    of its phase cycle, both waveforms on a spatial grid), and
    refocusing-only shaped (sim_megapress_shapedRefoc, ideal editing).
    """

    _kind = 'megapress_shapededit'

    # run_simMegaPressShapedEdit.m timing at TE = 68 ms:
    # excite – t1 – 180 – t2 – edit – t3 – 180 – t4 – edit – t5 – ADC
    _TE68_TAUS = (5.0, 17.0, 17.0, 17.0, 12.0)

    def mega_taus(self, te, tau1=None):
        """The five spacings [ms] for echo time ``te``: first echo ``tau1`` (blank: FID-A's run
        scripts' 10 ms at TE 68, scaled to TE), editing pulses TE/4 either side of the second
        refocusing pulse."""
        te = float(te)
        te1 = (round(FIDA_SCRIPTS['mega']['te1'] * te / 68.0, 3) if tau1 in (None, '')
               else float(tau1))
        if not 0 < te1 < te / 2:
            raise ValueError(f"{self.name}: 'Tau 1' (first echo, {te1:g} ms) must be below TE/2 "
                             f"({te / 2:g} ms): the second editing pulse comes TE/4 after the "
                             f"second refocusing pulse.")
        return [te1 / 2, te / 4, te / 4, te / 4, te / 4 - te1 / 2]

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaMegaPressShaped', 'MEGA-PRESS shaped'
        self.modes = ['Edit-only shaped (ideal refoc)',
                      'Full shaped (refoc + edit)',
                      'Refoc-only shaped (ideal edit)']
        self.current_mode = 'Edit-only shaped (ideal refoc)'
        self.file_selection = ['Edit Pulse Path', 'Path to Pulse']
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            # FID-A's run scripts' values (the edit-only one for the default mode; the sheet
            # recommends the other modes' own, sequence_setup.recommended)
            'Linewidth': FIDA_SCRIPTS['mega']['lw'],  'TE': None,   # 68 ms is the standard
            'Tau 1':     None,                      # ms, first echo; blank: 10 ms at TE 68
            'Edit Pulse Path': 'standard:sincgauss-edit-20ms',   # open pulses until vendor
            'Edit Tp':         FIDA_SCRIPTS['mega_edit']['tp'],  # files are picked
            'Edit On':         FIDA_SCRIPTS['mega_edit']['on'],  # ppm (GABA); 4.56 for GSH
            'Edit Off':        FIDA_SCRIPTS['mega_edit']['off'],
            'Edit Bandwidth (ppm)': _FIDA_EDIT_BAND,   # ideal-edit modes only
            'Sim Centre (ppm)': FIDA_SCRIPTS['mega']['centre'],
            # shaped-refocusing modes only (spatial grid kept small: the
            # fully shaped mode runs 32 simulations per grid point)
            'Path to Pulse': 'standard:sinc-ref',
            'RefTp':         5.0,
            'thkX': _THK, 'thkY': _THK,
            'fovX': script_fov('mega', _THK), 'fovY': script_fov('mega', _THK),
            'nX': FIDA_SCRIPTS['mega']['n'], 'nY': FIDA_SCRIPTS['mega']['n'],
            'Points per Pulse': _FIDA_POINTS,       # refocusing pulse (FID-A: edit never)
            'Metabolites': [],
        }
        self._refresh_metab_list()

    _MODE_KINDS = {
        'Edit-only shaped (ideal refoc)': 'megapress_shapededit',
        'Full shaped (refoc + edit)':     'megapress_shaped',
        'Refoc-only shaped (ideal edit)': 'megapress_shapedrefoc',
    }
    _GRID_KEYS = ('Path to Pulse', 'RefTp', 'thkX', 'thkY', 'fovX', 'fovY',
                  'nX', 'nY', 'Points per Pulse')

    def active_kind(self):
        return self._MODE_KINDS[self.current_mode]

    def get_params_for_mode(self, mode=None):
        mode = mode or self.current_mode
        params = dict(self.mandatory_params)
        if mode == 'Edit-only shaped (ideal refoc)':
            for k in self._GRID_KEYS + ('Edit Bandwidth (ppm)',):
                params.pop(k, None)
        elif mode == 'Full shaped (refoc + edit)':
            params.pop('Edit Bandwidth (ppm)', None)
            # sim_megapress_shaped simulates in a fixed 3 ppm frame
            # (fida_run.m re-references the result) — no centre to choose
            params.pop('Sim Centre (ppm)', None)
        else:  # ideal editing: no editing waveform
            for k in ('Edit Pulse Path', 'Edit Tp', 'Edit Off', 'Sim Centre (ppm)'):
                params.pop(k, None)
        return params

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        return 'MEGA-PRESS' if 'mega' in str(protocol).lower() else None

    def _staged(self, params, key, what):
        src = params.get(key)
        if not src:
            raise ValueError(f"{self.name}: '{key}' is required ({what}).")
        return self._make_relative(self._stage_into_workdir(src))

    def _grid_args(self, params):
        return [
            self._staged(params, 'Path to Pulse', 'refocusing waveform'),
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'thkY')),
            float(self._given(params, 'fovX')),
            float(self._given(params, 'fovY')),
            int(float(self._given(params, 'nX'))),
            int(float(self._given(params, 'nY'))),
        ]

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        if self.octave is None:
            print("Initializing Octave runtime...")
            self.initialize_octave()
        self.setup_octave_paths()
        self.ensure_workdir()

        taus = self.mega_taus(params['TE'], params.get('Tau 1'))
        head = [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            *taus,
        ]
        mode = self.current_mode
        if mode == 'Edit-only shaped (ideal refoc)':
            base_args = head + [
                self._staged(params, 'Edit Pulse Path', 'editing waveform'),
                self._required(params, 'Edit Tp'),
                float(self._given(params, 'Edit On')),
                float(self._given(params, 'Edit Off')),
                float(self._given(params, 'Sim Centre (ppm)')),
            ]
        elif mode == 'Full shaped (refoc + edit)':
            base_args = head + [
                self._staged(params, 'Edit Pulse Path', 'editing waveform'),
                self._required(params, 'Edit Tp'),
                float(self._given(params, 'Edit On')),
                float(self._given(params, 'Edit Off')),
                *self._grid_args(params),
                4.65,   # ignored by fida_run.m: sim_megapress_shaped uses a 3 ppm frame
                self._pulse_points(params),
            ]
        else:  # 'Refoc-only shaped (ideal edit)'
            base_args = head + [
                float(self._given(params, 'Edit On')),
                float(self._given(params, 'Edit Bandwidth (ppm)')),
                *self._grid_args(params),
                self._pulse_points(params),
            ]
        return self._run_on_off_subspectra(params, base_args,
                                           progress_callback, stop_event)


class FidaMegaSpecialShaped(FidaBackend):
    """sim_megaspecial_shaped: 1-D-localized MEGA-SPECIAL with a shaped,
    frequency-shifted editing pulse and one shaped refocusing pulse.
    Each metabolite yields '(ON)', '(OFF)', '(DIFF)' entries."""

    _kind = 'megaspecial_shaped'

    # run_simMegaSpecialShaped.m timing at TE = 68 ms:
    # excite – t1 – edit – t2 – 180 – t3 – edit – t4 – ADC
    _TE68_TAUS = (17.0, 17.0, 17.0, 17.0)

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaMegaSpecialShaped', 'MEGA-SPECIAL shaped'
        self.file_selection = ['Path to Pulse', 'Edit Pulse Path']
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            # run_simMegaSpecialShaped.m's values (its grid: 12 positions over 4.4 cm, 3 cm slab)
            'Linewidth': FIDA_SCRIPTS['megaspecial']['lw'],  'TE': None,   # 68 ms standard
            'Path to Pulse':   'standard:sinc-ref',   # refocusing; open pulses until
            'RefTp':           5.0,                   # vendor files are picked
            'Edit Pulse Path': 'standard:sincgauss-edit',
            'Edit Tp':         FIDA_SCRIPTS['megaspecial']['tp'],
            'Edit On':         FIDA_SCRIPTS['megaspecial']['on'],   # ppm (GABA); 4.56 for GSH
            'Edit Off':        FIDA_SCRIPTS['megaspecial']['off'],
            'thkX': _THK, 'fovX': script_fov('megaspecial', _THK),
            'nX': FIDA_SCRIPTS['megaspecial']['n'],
            'Points per Pulse': _FIDA_POINTS,       # refocusing pulse (FID-A: edit never)
            'Metabolites': [],
        }
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        p = str(protocol).lower()
        return 'MEGA-SPECIAL' if ('mega' in p and 'special' in p) else None

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        if self.octave is None:
            print("Initializing Octave runtime...")
            self.initialize_octave()
        self.setup_octave_paths()
        self.ensure_workdir()

        refoc_src = params.get('Path to Pulse')
        edit_src = params.get('Edit Pulse Path')
        if not refoc_src or not edit_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' (refocusing) and "
                f"'Edit Pulse Path' (editing) waveforms are both required.")
        refoc_path = self._make_relative(self._stage_into_workdir(refoc_src))
        edit_path = self._make_relative(self._stage_into_workdir(edit_src))

        te = float(params['TE'])
        scale = te / 68.0
        taus = [t * scale for t in self._TE68_TAUS]
        base_args = [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            *taus,
            edit_path,
            self._required(params, 'Edit Tp'),
            float(self._given(params, 'Edit On')),
            float(self._given(params, 'Edit Off')),
            refoc_path,
            self._required(params, 'RefTp'),
            float(self._given(params, 'thkX')),
            float(self._given(params, 'fovX')),
            int(float(self._given(params, 'nX'))),
            4.65,   # ignored by fida_run.m: sim_megaspecial_shaped uses a 3 ppm frame
            self._pulse_points(params),
        ]
        return self._run_on_off_subspectra(params, base_args,
                                           progress_callback, stop_event)


class FidaLaser(FidaBackend):
    """sim_laser: ideal-AFP LASER with six equally spaced echoes."""

    _kind = 'laser'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaLaser', 'LASER (ideal AFP)'
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            'Linewidth': FIDA_SCRIPTS['ideal']['lw'],  'TE': None,
            'Metabolites': [],
        }
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        return 'LASER' if 'laser' in str(protocol).lower() else None

    def _build_args(self, params, metab):
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(params['TE']),
        ]


class FidaMegaPressIdeal(FidaBackend):
    """sim_megapress: MEGA-PRESS with instantaneous localization and editing.

    The ideal editing pulse inverts every spin within the editing band around
    'Edit On'; the OFF sub-spectrum applies no editing. Each metabolite yields
    three basis entries: '<metab> (ON)', '<metab> (OFF)', '<metab> (DIFF)'
    (DIFF = ON − OFF, the edited difference basis).
    """

    _kind = 'megapress_ideal'

    # FID-A's Siemens MEGA-PRESS timing (editing pulses at TE/4 and 3TE/4):
    # 90 – t1 – 180 – t2 – edit – t3 – 180 – t4 – edit – t5 – ADC.
    # FID-A documents the set for "TE = 68" but it sums to 69.0 ms (FID-A's
    # own out.te = sum(taus)); the requested TE scales the spacings so that
    # the simulated echo time is exactly TE.
    _SIEMENS_TAUS = (4.545, 12.7025, 21.7975, 12.7025, 17.2526)

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaMegaPressIdeal', 'MEGA-PRESS ideal'
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            'Linewidth': FIDA_SCRIPTS['mega']['lw'],  'TE': None,   # 68 ms is the standard
            'Edit On':   FIDA_SCRIPTS['mega']['on'],        # ppm (GABA); 4.56 for GSH
            'Edit Bandwidth (ppm)': _FIDA_EDIT_BAND,
            'Metabolites': [],
        }
        self._refresh_metab_list()

    def parseProtocol(self, protocol):
        if protocol is None:
            return None
        return 'MEGA-PRESS' if 'mega' in str(protocol).lower() else None

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        if self.octave is None:
            print("Initializing Octave runtime...")
            self.initialize_octave()
        self.setup_octave_paths()
        self.ensure_workdir()

        te = float(params['TE'])
        scale = te / sum(self._SIEMENS_TAUS)
        taus = [t * scale for t in self._SIEMENS_TAUS]
        base_args = [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            *taus,
            float(self._given(params, 'Edit On')),
            float(self._given(params, 'Edit Bandwidth (ppm)')),
        ]
        return self._run_on_off_subspectra(params, base_args,
                                           progress_callback, stop_event)


class FidaSpinEchoXN(FidaBackend):
    """sim_spinecho_xN: multi-echo spin-echo train (CPMG-style)."""

    _kind = 'spinecho_xn'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaSpinEchoXN', 'Spin Echo (multi-echo)'
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            'Linewidth': 1.0,  'Tau':       15.0, 'Nechoes': 2,
            'Metabolites': [],
        }
        self._refresh_metab_list()

    def _build_args(self, params, metab):
        return [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
            float(params.get('Tau') or 15.0),
            int(float(params.get('Nechoes') or 2)),
        ]


class FidaOnePulse(FidaBackend):
    """Pulse-acquire FID. Modes: Ideal (sim_onepulse), Shaped
    (sim_onepulse_shaped, frequency-selective excitation waveform), Delay
    (sim_onepulse_delay, ADC onset delay) and Arbitrary phase
    (sim_onepulse_arbPh)."""

    _kind = 'onepulse'

    def __init__(self):
        super().__init__()
        self.name, self.display_name = 'FidaOnePulse', 'One pulse (FID only)'
        self.modes = ['Ideal', 'Shaped', 'Delay', 'Arbitrary phase']
        self.current_mode = 'Ideal'
        self.file_selection = ['Path to Pulse']
        self.mandatory_params = {
            'Samples':   None, 'Bandwidth': None, 'Bfield': None,
            'Linewidth': 1.0,
            'Flip Angle': 90.0,       # Shaped only
            'Path to Pulse': 'standard:sinc-exc',  # Shaped only; open pulse
            'RefTp': 2.0,             # Shaped only: pulse duration [ms]
            'Delay': 0.5,             # Delay only: ADC onset delay [ms]
            'Pulse Phase': 0.0,       # Arbitrary phase only [deg]
            'Metabolites': [],
        }
        self._refresh_metab_list()

    _MODE_KINDS = {
        'Ideal':           'onepulse',
        'Shaped':          'onepulse_shaped',
        'Delay':           'onepulse_delay',
        'Arbitrary phase': 'onepulse_arbph',
    }
    _MODE_KEYS = {
        'Ideal':           (),
        'Shaped':          ('Flip Angle', 'Path to Pulse', 'RefTp'),
        'Delay':           ('Delay',),
        'Arbitrary phase': ('Pulse Phase',),
    }

    def active_kind(self):
        return self._MODE_KINDS[self.current_mode]

    def get_params_for_mode(self, mode=None):
        mode = mode or self.current_mode
        keep = set(self._MODE_KEYS[mode])
        all_mode_keys = {k for keys in self._MODE_KEYS.values() for k in keys}
        return {k: v for k, v in self.mandatory_params.items()
                if k not in all_mode_keys or k in keep}

    def _build_args(self, params, metab):
        head = [
            float(params['Samples']),
            float(params['Bandwidth']),
            float(params['Bfield']),
            float(self._given(params, 'Linewidth')),
        ]
        mode = self.current_mode
        if mode == 'Ideal':
            return head
        if mode == 'Delay':
            return head + [float(params.get('Delay') or 0.0)]
        if mode == 'Arbitrary phase':
            return head + [float(params.get('Pulse Phase') or 0.0)]
        pulse_src = params.get('Path to Pulse')
        if not pulse_src:
            raise ValueError(
                f"{self.name}: 'Path to Pulse' is required (excitation waveform).")
        return head + [
            self._make_relative(self._stage_into_workdir(pulse_src)),
            self._required(params, 'RefTp'),
            float(params.get('Flip Angle') or 90.0),
        ]


# =================================================================== registry
# GUI dropdown order: Ideal first (most-used), then shaped variants, then
# the niche / debug entries.
FIDA_BACKENDS = [
    FidaIdeal,
    FidaPressShaped,
    FidaSemiLaserShaped,
    FidaSteamShaped,
    FidaSpinEchoShaped,
    FidaMegaPressShaped,
    FidaMegaSpecialShaped,
    FidaLaser,
    FidaMegaPressIdeal,
    FidaSpinEchoXN,
    FidaOnePulse,
]

