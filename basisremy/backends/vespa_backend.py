####################################################################################################
#                                        vespa_backend.py                                          #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 27/08/26                                                                                #
#                                                                                                  #
# Purpose: Vespa (PyGAMMA) backend for basis-set simulation. The parameter interface, REMY         #
#          parsing, and sequence mapping are live; the density-matrix simulation itself requires   #
#          PyGAMMA, which only publishes wheels for Python <= 3.9 (x86_64). The planned runtime    #
#          is a Docker image (analogous to the Octave one) so it works on any Python/platform.     #
#                                                                                                  #
####################################################################################################

import re

from basisremy.backends.base import Backend


# BasisREMY's metabolite names -> the entries of Vespa's own metabolite database
# (basisremy/vendor/vespa/metabolites.xml) that make up the molecule; several entries are
# parts of one molecule and are summed. Vespa has no ascorbate, and glucose only as its two
# anomers (separate molecules, not summed), so neither is offered. NAAG is Vespa's
# 'NAAG-truncated': its acetyl singlet only (one proton).
_VESPA_NAMES = {
    'Ala': ['alanine'], 'Asp': ['aspartate'], 'Cr': ['creatine'], 'GABA': ['gaba'],
    'GPC': ['GPC-gp', 'GPC-pcholine1', 'GPC-pcholine2'],
    'GSH': ['glutathione-glutamate', 'glutathione-glycine-cysteine'],
    'Gln': ['glutamine'], 'Glu': ['glutamate'], 'Gly': ['glycine'], 'Ins': ['myo-inositol'],
    'Lac': ['lactate'], 'NAA': ['n-acetylaspartate'], 'NAAG': ['NAAG-truncated'],
    'PCh': ['phosphorylcholine-notrimethyl', 'phosphorylcholine-trimethyl'],
    'PCr': ['phosphocreatine'], 'PE': ['phosphorylethanolamine'], 'Scyllo': ['scyllo-inositol'],
    'Tau': ['taurine'],
}
_DEFAULT_METABS = list(_VESPA_NAMES)

# Vespa's apodize() shapes (common/util/generic_spectral.py), as its export dialog offers them
_LINESHAPES = ('Gaussian', 'Lorentzian', 'None')
_VESPA_LW = 3.0          # Hz, Vespa's DEFAULT_LINEWIDTH (common/constants.py)


class VespaBackend(Backend):
    """Vespa-Simulation (PyGAMMA density-matrix) backend — experimental."""

    def __init__(self):
        super().__init__()
        self.name = 'Vespa'
        self.display_name = 'Vespa (PyGAMMA)'
        self.category = 'Vespa'
        self.requires_octave = False

        self.metabs = {m: True for m in _DEFAULT_METABS}

        # 'PRESS shaped' replaces both ideal 180s with a real refocusing
        # waveform (Vespa's 'PRESS with real 180 pulses'), on-resonance,
        # single voxel position - no spatial grid.
        self.dropdown = {
            'Sequence': ['PRESS', 'PRESS shaped', 'STEAM', 'Spin Echo'],
            'Lineshape': list(_LINESHAPES),
        }
        self.file_selection = ['Path to Pulse']
        # Scan-physics values have NO defaults — they must come from REMY or
        # the user, never masquerade as file metadata.
        self.mandatory_params = {
            'Sequence':    None,
            'Samples':     None,
            'Bandwidth':   None,
            'Bfield':      None,
            'TE':          None,
            'Tau 1':       None,        # PRESS / PRESS shaped echo split (Vespa's TE1 / TE2);
            'Tau 2':       None,        #   blank: TE/2
            'TM':          10,          # STEAM only — hidden otherwise
            'Path to Pulse': 'standard:sinc-ref',  # PRESS shaped only (open pulse)
            'RefTp':       5.0,         # PRESS shaped only — pulse duration [ms]
            'Nucleus':     '1H',
            'Center Freq': None,        # MHz
            # Vespa broadens only when it shows / exports a simulation: 3 Hz Gaussian by
            # default (DEFAULT_LINEWIDTH, export dialog 'gaussian'); Julian, 22 Dec 2026
            'Linewidth':   _VESPA_LW,
            'Lineshape':   _LINESHAPES[0],
            'Metabolites': [m for m, v in self.metabs.items() if v],
        }
        self.optional_params = {
            'TR': None,
        }
        # TM is only shown for STEAM — rebuild the panel on Sequence changes.
        self.schema_affecting_keys = {'Sequence'}

    def get_params_for_mode(self, mode=None):
        params = dict(self.mandatory_params)
        if params.get('Sequence') != 'STEAM':
            params.pop('TM', None)
        if params.get('Sequence') not in ('PRESS', 'PRESS shaped'):
            params.pop('Tau 1', None)
            params.pop('Tau 2', None)
        if params.get('Sequence') != 'PRESS shaped':
            params.pop('Path to Pulse', None)
            params.pop('RefTp', None)
        return params

    # -------------------------------------------------- sequence mapping
    def map_sequence_in(self, seq: str) -> 'str | None':
        if not seq:
            return None
        s = seq.strip().lower()
        for opt in self.dropdown['Sequence']:
            if opt.lower() == s:
                return opt
        if 'mega' in s or 'hermes' in s or 'hercules' in s:
            return None   # edited sequences not supported (yet)
        if 'steam' in s:
            return 'STEAM'
        if re.search(r'(?<!sup)press', s):        # not 'unsuppressed'
            return 'PRESS'
        if 'laser' in s:
            return None   # LASER/sLASER not supported (yet); 'laser' contains 'se'
        # 'se' as a word (se_30, csi_se), not the letters inside another one (pulse-acquire)
        if 'spin' in s or re.search(r'(^|[^a-z])se([^a-z]|$)', s):
            return 'Spin Echo'
        return None

    def parseProtocol(self, protocol):
        return self.map_sequence_in(str(protocol)) if protocol else None

    # -------------------------------------------------- REMY
    def parseREMY(self, MRSinMRS):
        def first(*keys, default=None):
            for k in keys:
                if k in MRSinMRS and MRSinMRS[k] not in (None, ''):
                    return MRSinMRS[k]
            return default

        def num(v):
            try:
                return float(v)
            except (TypeError, ValueError):
                return None

        mandatory = {
            'Samples':   num(first('NumberOfDatapoints', 'Samples')),
            'Bandwidth': num(first('SpectralWidth', 'Bandwidth')),
            'Bfield':    num(first('B0', 'Bfield')),
            'TE':        num(first('TE')),
            'Nucleus':   first('Nucleus'),
            'Sequence':  self.parseProtocol(first('Protocol')),
        }
        cf = num(first('Center Freq'))  # MHz everywhere in BasisREMY
        if cf is None and mandatory['Bfield'] is not None:
            cf = 42.577 * mandatory['Bfield']
        mandatory['Center Freq'] = cf

        optional = {
            'TR': num(first('TR')),
        }
        return mandatory, optional

    # -------------------------------------------------- simulation
    @staticmethod
    def pygamma_available() -> bool:
        from basisremy.core import pygamma_manager
        return pygamma_manager.is_available()

    @staticmethod
    def _load_spin_systems():
        """Vespa's own metabolite database (vendor/vespa/metabolites.xml, as Vespa-Simulation
        ships it): {name: [entry, ...]} with each entry {'shifts_ppm', 'j_hz', 'iso', 'scale'},
        the J couplings in Vespa's order (spin pairs (0,1), (0,2), ..., (1,2), ...). A name
        made of several Vespa entries (parts of one molecule) is their sum."""
        import os
        import xml.etree.ElementTree as ET
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            '..', 'vendor', 'vespa', 'metabolites.xml')
        entries = {}
        for m in ET.parse(path).getroot().iter('metabolite'):
            spins = m.findall('spin')
            n = len(spins)
            js = [float(j.text) for j in m.findall('j_coupling')]
            jm = [[0.0] * n for _ in range(n)]
            pairs = [(i, k) for i in range(n) for k in range(i + 1, n)]
            if len(js) != len(pairs):
                raise ValueError(f"Vespa metabolite {m.findtext('name')!r}: {len(js)} J "
                                 f"couplings for {n} spins.")
            for (i, k), j in zip(pairs, js):
                jm[i][k] = j
            entries[m.findtext('name')] = {
                'shifts_ppm': [float(sp.findtext('chemical_shift')) for sp in spins],
                'j_hz': jm,
                'iso': [sp.findtext('isotope') for sp in spins],
                'scale': 1.0}
        return {name: [entries[e] for e in parts] for name, parts in _VESPA_NAMES.items()}

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        from basisremy.core import pygamma_manager
        import numpy as np

        sequence = params.get('Sequence')
        if sequence not in self.dropdown['Sequence']:
            raise ValueError(
                f"Vespa: unsupported Sequence {sequence!r} — choose one of "
                f"{self.dropdown['Sequence']}.")
        # blank: Vespa's own default (3 Hz Gaussian)
        shape = params.get('Lineshape') or _LINESHAPES[0]
        if shape not in _LINESHAPES:
            raise ValueError(f"Vespa: 'Lineshape' must be one of {', '.join(_LINESHAPES)}.")
        lw = params.get('Linewidth')
        lw = _VESPA_LW if lw in (None, '') else float(lw)
        if sequence == 'STEAM' and params.get('TM') in (None, ''):
            raise ValueError("Vespa: STEAM needs a mixing time 'TM' (ms).")
        pulse = None
        if sequence == 'PRESS shaped':
            path = params.get('Path to Pulse')
            if not path:
                raise ValueError("Vespa: 'PRESS shaped' needs a refocusing "
                                 "waveform ('Path to Pulse').")
            if params.get('RefTp') in (None, ''):
                raise ValueError("Vespa: 'PRESS shaped' needs the pulse "
                                 "duration 'RefTp' (ms).")
            from basisremy.core.rf_pulses import load_pulse
            from basisremy.core.pulse_library import resolve_pulse
            path = resolve_pulse(str(path), self.ensure_workdir())
            pulse = load_pulse(str(path), float(params['RefTp']), 'ref')
            print(f"  RF pulse '{pulse['name']}': {len(pulse['amp_hz'])} "
                  f"steps, w1max {max(pulse['amp_hz']) / 42.577:.2f} µT")

        runtime = pygamma_manager.preferred_runtime()
        if runtime == 'docker':
            pygamma_manager.ensure_docker_image()
        else:
            pygamma_manager.ensure_env(create=True)
        print(f"Vespa (PyGAMMA) runtime: {runtime}")
        library = self._load_spin_systems()

        cf = float(params['Center Freq'])
        base_job = {
            'sequence': sequence,
            'te_ms': float(params['TE']),
            'samples': int(float(params['Samples'])),
            'bandwidth': float(params['Bandwidth']),
            'cf_mhz': cf,
            # 4.65 ppm, not Vespa's 0 ppm (its absolute-shift frame, pulses without offset):
            # ideal pulses do not care, a shaped refocusing pulse stays centred on water as on a
            # scanner (at 0 ppm a 5 ms sinc misses Cr / Ins / Tau at 7 T; Julian, 22 Dec 2026)
            'centre_ppm': 4.65,
            'linewidth': lw,
            'lineshape': shape,
        }
        if sequence == 'STEAM':
            base_job['tm_ms'] = float(params['TM'])
        if sequence in ('PRESS', 'PRESS shaped'):
            base_job['te1_ms'] = self.press_split(params['TE'], params.get('Tau 1'),
                                                  params.get('Tau 2'), 'Vespa')[0]
        if pulse is not None:
            base_job['pulse'] = pulse

        metabs = params.get('Metabolites') or []
        self.last_failures = {}   # metab -> reason, surfaced by the GUI
        basis = {}
        for i, metab in enumerate(metabs):
            if stop_event and stop_event.is_set():
                print(f"  ⏹  Stopped before simulating {metab}.")
                break
            if metab not in library:
                print(f"  ⚠️  No Vespa spin system for '{metab}', skipping")
                self.last_failures[metab] = 'no spin system'
                continue
            job = dict(base_job)
            job['metabolites'] = {metab: library[metab]}
            try:
                # no time limit: Vespa's own GPC (nine methyl protons + 14N) runs for many
                # minutes; Stop ends the worker mid-run
                result = pygamma_manager.run_worker(job, runtime=runtime, stop_event=stop_event)
                entry = result[metab]
                basis[metab] = (np.asarray(entry['re'], dtype=float)
                                + 1j * np.asarray(entry['im'], dtype=float))
                print(f"  ✓ {metab} simulated (PyGAMMA)")
            except Exception as exc:  # noqa: BLE001
                if stop_event and stop_event.is_set():
                    print(f"  ⏹  Stopped while simulating {metab}.")
                    break
                print(f"  ✗ {metab}: {exc}")
                self.last_failures[metab] = str(exc)
            if progress_callback:
                progress_callback(i + 1, len(metabs))
        return basis
