####################################################################################################
#                                         spant_backend.py                                         #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 28/08/26                                                                                #
#                                                                                                  #
# Purpose: spant backend — density-matrix simulation with the spant R package (Wilson, MRM 2021)   #
#          through core/spant_manager (Docker image or the user's own R, one Rscript worker).      #
#          Sequences: spant's ideal PRESS / STEAM (three variants) / sLASER / spin echo /          #
#          pulse-acquire, MEGA-PRESS with a Gaussian editing pulse (ON / OFF / DIFF entries)       #
#          and PRESS with a shaped refocusing pulse (frequency-offset sub-simulations, no spatial  #
#          grid). Metabolites come from spant's own spin-system library under spant's names.       #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import re

import numpy as np

from basisremy.backends.base import Backend


class SpantBackend(Backend):

    # spant molecule names (get_mol_names(), 1H entries). Standard brain set on.
    _METABS_DEFAULT = {
        'naa': True, 'naag': True, 'cr': True, 'pcr': True, 'gpc': True,
        'pch': True, 'ins': True, 'sins': True, 'glu': True, 'gln': True,
        'gaba': True, 'gsh': True, 'lac': True, 'tau': True, 'asp': True,
        'ala': True, 'asc': True, 'gly': True, 'glc': True, 'peth': True,
        # available, off by default
        'cho': False, 'h2o': False, 'a_glc': False, 'b_glc': False,
        'bhb': False, 'glyc': False, 'lys': False, '2hg': False, 'cit': False,
        'val': False, 'ace': False, 'pyr': False, 'suc': False, 'thr': False,
        'msm': False,
        # spant's parameterised lipid / macromolecule components
        'lip09': False, 'lip13a': False, 'lip13b': False, 'lip20': False,
        'mm09': False, 'mm12': False, 'mm14': False, 'mm17': False,
        'mm20': False, 'mm_3t': False,
        # alternative parameterisations
        'naa2': False, 'naa_rt': False, 'gaba_rt': False, 'gaba_jn': False,
        'glu_rt': False, 'lac_rt': False, 'ins_rt': False,
        'cr_ch2_rt': False, 'cr_ch3_rt': False, 'naag_ch3': False,
        'm_cr_ch2': False,
    }
    # spant's 31P molecules (get_mol_names(), *_31p; PCr at 0 ppm): the list for a 31P scan
    _METABS_31P = {
        'atp_31p': True, 'pcr_31p': True, 'pi_31p': True, 'gpc_31p': True, 'gpe_31p': True,
        'pch_31p': True, 'pe_31p': True, 'nadh_31p': True, 'nadp_31p': True,
    }
    # spant's sequences that take a nucleus (seq_pulse_acquire, seq_spin_echo_ideal: nuc);
    # every other one excites and detects 1H
    nuclei = ('1H', '31P')
    _X_SEQUENCES = ('Pulse-acquire', 'Spin Echo')

    _SEQ_KEY = {
        'PRESS':         'press',
        'STEAM':         'steam',
        'sLASER':        'slaser',
        'Spin Echo':     'spin_echo',
        'MEGA-PRESS':    'mega_press',
        'PRESS shaped':  'press_shaped',
        'Pulse-acquire': 'pulse_acquire',
    }
    _STEAM_VARIANTS = {
        'Standard':           'ideal',
        'Coherence filter':   'cof',    # seq_steam_ideal_cof
        'z-rotation (Young)': 'young',  # seq_steam_ideal_young
    }
    # spant's default timing splits, scaled to the requested TE
    _SLASER_SPLIT_MS = (8.0, 11.0, 9.0)    # seq_slaser_ideal TE1 / TE2 / TE3
    _MEGA_SPLIT_MS = (15.0, 53.0)          # seq_mega_press_ideal TE1 / TE2 (TE 68)
    _PRESS_TE1_MS = 10.0                   # seq_press_ideal TE1 (TE2 = TE - TE1)
    # spant gives each molecule its own linewidth (get_mol_paras: NAA, NAAG, Ins 0.5 Hz, msm
    # 1 Hz, most others 2 Hz; Lorentzian); a number on the sheet sets every metabolite
    _OWN_LW = 'per molecule'

    def __init__(self):
        super().__init__()
        self.name = 'Spant'
        self.display_name = 'Spant'
        self.category = 'Spant'
        self.requires_octave = False
        self.metabs = dict(self._METABS_DEFAULT)
        self.dropdown = {
            'Sequence':      list(self._SEQ_KEY),
            'STEAM Variant': list(self._STEAM_VARIANTS),
            'Nucleus':       list(self.nuclei),
        }
        self.file_selection = ['Path to Pulse']
        # Scan-physics values have NO defaults — they come from REMY or the user.
        self.mandatory_params = {
            'Sequence':      None,
            'Samples':       None,
            'Bandwidth':     None,
            'Bfield':        None,
            'Center Freq':   None,        # MHz (γ·B0 when blank)
            'Nucleus':       '1H',        # 31P: spant's 31P molecules (a header's own wins)
            'TE':            None,
            'Tau 1':         None,        # PRESS: TE1, both blank → spant's 10 ms
            'Tau 2':         None,        # PRESS: TE2, both blank → TE − 10 ms
            'sLASER TE1':    None,        # sLASER: seq_slaser_ideal TE1/TE2/TE3 [ms],
            'sLASER TE2':    None,        #   TE = TE1 + TE2 + TE3; all blank → spant's
            'sLASER TE3':    None,        #   8 : 11 : 9 split scaled to TE
            'TM':            20.0,        # STEAM only (seq_steam_ideal)
            'STEAM Variant': 'Standard',  # STEAM only
            'Edit On':       1.89,        # MEGA-PRESS only (ppm, seq_mega_press_ideal)
            'Edit Off':      7.5,
            'Edit Bandwidth (Hz)': 110.0,
            'Path to Pulse': 'standard:sinc-ref',  # PRESS shaped only (open pulse)
            'RefTp':         5.0,         # PRESS shaped only [ms]
            'Flip Angle':    180.0,       # PRESS shaped only
            'Pulse Step':    self._PULSE_STEP_US,     # PRESS shaped only, advanced [us]
            'Carrier Positions': self._CARRIERS,   # PRESS shaped only, advanced
            'Linewidth':     self._OWN_LW,   # each molecule's own width, as spant has it
            'Metabolites':   [m for m, v in self.metabs.items() if v],
        }
        self.optional_params = {'TR': None}
        self.words = {'Linewidth': self._OWN_LW}
        self.schema_affecting_keys = {'Sequence', 'Nucleus'}

    def set_nucleus(self, nucleus):
        """spant's molecules of the scan's nucleus: its 31P library for a 31P scan, its 1H one
        otherwise. A change of nucleus starts from that library's own selection."""
        from basisremy.core.field import nucleus_of
        is_31p = nucleus_of({'Nucleus': nucleus}) == '31P'
        want = self._METABS_31P if is_31p else self._METABS_DEFAULT
        if set(self.metabs) == set(want):
            return
        self.metabs = dict(want)
        self._default_metabs = dict(want)
        self.mandatory_params['Metabolites'] = [m for m, v in want.items() if v]

    # ------------------------------------------------------------ schema
    _PRESS_KEYS = ('Tau 1', 'Tau 2')
    _SLASER_KEYS = ('sLASER TE1', 'sLASER TE2', 'sLASER TE3')
    _STEAM_KEYS = ('TM', 'STEAM Variant')
    _MEGA_KEYS = ('Edit On', 'Edit Off', 'Edit Bandwidth (Hz)')
    _SHAPED_KEYS = ('Path to Pulse', 'RefTp', 'Flip Angle', 'Pulse Step', 'Carrier Positions')

    def get_params_for_mode(self, mode=None):
        params = dict(self.mandatory_params)
        seq = params.get('Sequence')
        show = set()
        if seq in ('PRESS', 'PRESS shaped'):
            show |= set(self._PRESS_KEYS)
        if seq == 'PRESS shaped':
            show |= set(self._SHAPED_KEYS)
        if seq == 'sLASER':
            show |= set(self._SLASER_KEYS)
        if seq == 'STEAM':
            show |= set(self._STEAM_KEYS)
        if seq == 'MEGA-PRESS':
            show |= set(self._MEGA_KEYS)
        for k in (self._PRESS_KEYS + self._SLASER_KEYS + self._STEAM_KEYS
                  + self._MEGA_KEYS + self._SHAPED_KEYS):
            if k not in show:
                params.pop(k, None)
        if seq == 'Pulse-acquire':
            params.pop('TE', None)
        return params

    # ------------------------------------------------------------ sequence mapping
    def map_sequence_in(self, seq: str) -> 'str | None':
        if not seq:
            return None
        s = seq.strip().lower()
        for opt in self.dropdown['Sequence']:
            if opt.lower() == s:
                return opt
        if 'hermes' in s or 'hercules' in s:
            return None          # spant has no HERMES / HERCULES sequence
        if 'mega' in s and any(w in s for w in ('slaser', 'semi', 'special', 'steam')):
            return None          # spant's only edited sequence is MEGA-PRESS
        if 'mega' in s:
            return 'MEGA-PRESS'
        if 'steam' in s:
            return 'STEAM'
        if ('slaser' in s or 'semi' in s) and 'special' not in s:   # not semi-adiabatic SPECIAL
            return 'sLASER'
        if 'laser' in s:
            return None          # no full LASER in spant; 'laser' contains 'se'
        if re.search(r'(?<!sup)press', s):        # not 'unsuppressed'
            return 'PRESS'
        if 'pulse-acquire' in s or 'pulse acquire' in s:
            return 'Pulse-acquire'
        # 'se' as a word (se_30, csi_se), not the letters inside another one
        if 'spin' in s or re.search(r'(^|[^a-z])se([^a-z]|$)', s):
            return 'Spin Echo'
        return None

    def parseProtocol(self, protocol):
        return self.map_sequence_in(str(protocol)) if protocol else None

    # ------------------------------------------------------------ REMY
    def parseREMY(self, MRSinMRS):
        def first(*keys):
            for k in keys:
                if k in MRSinMRS and MRSinMRS[k] not in (None, ''):
                    return MRSinMRS[k]
            return None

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
            'Sequence':  self.parseProtocol(first('Protocol')),
            'Nucleus':   first('Nucleus'),
        }
        cf = num(first('Center Freq'))   # MHz everywhere in BasisREMY
        if cf is None and mandatory['Bfield'] is not None:
            from basisremy.core.field import gamma_mhz_per_t, nucleus_of
            cf = gamma_mhz_per_t(nucleus_of(MRSinMRS)) * mandatory['Bfield']
        mandatory['Center Freq'] = cf
        optional = {'TR': num(first('TR'))}
        return mandatory, optional

    # ------------------------------------------------------------ job
    @staticmethod
    def _num(params, key, what=None):
        try:
            return float(params.get(key))
        except (TypeError, ValueError):
            raise ValueError(
                f"spant: '{key}' ({what or key}) must be set before simulating.") from None

    @staticmethod
    def _blank(v):
        return v is None or (isinstance(v, str) and not v.strip())

    def _build_job(self, params, metab):
        """The spant_worker.R job for one metabolite (validates the inputs)."""
        seq = params.get('Sequence')
        key = self._SEQ_KEY.get(seq)
        if key is None:
            raise ValueError(
                f"spant: Sequence must be one of {list(self._SEQ_KEY)} (got {seq!r}).")
        from basisremy.core.field import centre_ppm, gamma_mhz_per_t, nucleus_of
        nucleus = nucleus_of(params)
        if nucleus not in self.nuclei:
            self.require_nucleus(params)
        if nucleus != '1H' and seq not in self._X_SEQUENCES:
            raise ValueError(f"spant: {nucleus} runs with {' or '.join(self._X_SEQUENCES)} only "
                             f"(spant's sequences that take a nucleus), not {seq}.")
        if (metab.lower().endswith('_31p')) != (nucleus == '31P'):
            raise ValueError(f"spant: {metab} is not a {nucleus} molecule; pick the scan's "
                             f"nucleus' molecules.")
        samples = int(self._num(params, 'Samples', 'points'))
        bandwidth = self._num(params, 'Bandwidth', 'spectral width in Hz')
        if not self._blank(params.get('Center Freq')):
            ft_hz = self._num(params, 'Center Freq', 'MHz') * 1e6
        else:
            ft_hz = (gamma_mhz_per_t(nucleus) * 1e6
                     * self._num(params, 'Bfield', 'field strength in T'))
        job = {
            'sequence': key,
            'ft_hz': ft_hz,
            'fs_hz': bandwidth,
            'n': samples,
            'ref_ppm': centre_ppm(nucleus),      # 0 Hz at 4.65 for 1H, at PCr (0) for 31P
            'linewidth_hz': None if str(params.get('Linewidth')).strip().lower() == self._OWN_LW
                            else self._num(params, 'Linewidth', f"Hz, or '{self._OWN_LW}'"),
            'metabolites': [metab],
        }
        if nucleus != '1H':
            job['nuc'] = nucleus
        if key == 'pulse_acquire':
            return job
        te = self._num(params, 'TE', 'echo time in ms')
        if key in ('press', 'press_shaped'):
            tau1, tau2 = params.get('Tau 1'), params.get('Tau 2')
            if self._blank(tau1) and self._blank(tau2):
                tau1 = self._PRESS_TE1_MS
            tau1, tau2 = self.press_split(te, tau1, tau2, 'spant')
            job.update(te1_s=tau1 / 1e3, te2_s=tau2 / 1e3)
        if key == 'press_shaped':
            pulse = params.get('Path to Pulse')
            if not self._blank(pulse):
                from basisremy.core.pulse_library import resolve_pulse
                pulse = resolve_pulse(str(pulse), self.ensure_workdir())
            if self._blank(pulse) or not os.path.isfile(str(pulse)):
                raise ValueError(
                    "spant: 'Path to Pulse' (refocusing waveform: .pta, Bruker "
                    "or two-column ASCII) is required for PRESS shaped.")
            ext = os.path.splitext(str(pulse))[1].lower()
            fmt = 'pta' if ext == '.pta' else 'bruker' if ext in ('.exc', '.inv', '.rfc') else 'ascii'
            dur_s = self._num(params, 'RefTp', 'pulse duration in ms') / 1e3
            given = {'Pulse Step': self._PULSE_STEP_US, 'Carrier Positions': self._CARRIERS,
                     **params}
            step_us = self._num(given, 'Pulse Step', 'pulse sampling in us')
            carriers = self._num(given, 'Carrier Positions', 'carrier positions over -4..10 ppm')
            if step_us <= 0 or carriers < 1 or carriers != int(carriers):
                raise ValueError("spant: 'Pulse Step' must be above 0 and 'Carrier Positions' a "
                                 "whole number above 0.")
            job.update(pulse_file=os.path.abspath(str(pulse)), pulse_format=fmt,
                       pulse_dur_s=dur_s,
                       refoc_flip_deg=float(params.get('Flip Angle') or 180.0),
                       xy_n=int(carriers), fs_resamp_s=step_us / 1e6)
        elif key == 'steam':
            job.update(te_s=te / 1e3,
                       tm_s=self._num(params, 'TM', 'mixing time in ms') / 1e3,
                       steam_variant=self._STEAM_VARIANTS.get(
                           params.get('STEAM Variant') or 'Standard', 'ideal'))
        elif key == 'slaser':
            given = [params.get(k) for k in self._SLASER_KEYS]
            if all(self._blank(v) for v in given):
                total = sum(self._SLASER_SPLIT_MS)
                te1, te2, te3 = (te * s / total for s in self._SLASER_SPLIT_MS)
            elif any(self._blank(v) for v in given):
                raise ValueError("spant: give all three of sLASER TE1 / TE2 / TE3 (ms) or none.")
            else:
                te1, te2, te3 = (float(v) for v in given)
                if abs(te1 + te2 + te3 - te) > 1e-6:
                    raise ValueError(f"spant: sLASER TE1 + TE2 + TE3 = {te1 + te2 + te3:g} ms "
                                     f"must equal TE = {te:g} ms.")
            job.update(te1_s=te1 / 1e3, te2_s=te2 / 1e3, te3_s=te3 / 1e3)
        elif key == 'spin_echo':
            job.update(te_s=te / 1e3)
        elif key == 'mega_press':
            total = sum(self._MEGA_SPLIT_MS)
            te1, te2 = (te * s / total for s in self._MEGA_SPLIT_MS)
            job.update(te1_s=te1 / 1e3, te2_s=te2 / 1e3,
                       edit_on_ppm=self._num(params, 'Edit On', 'ppm'),
                       edit_off_ppm=self._num(params, 'Edit Off', 'ppm'),
                       edit_bw_hz=self._num(params, 'Edit Bandwidth (Hz)', 'Hz'))
        return job

    # ------------------------------------------------------------ simulation
    # spant's seq_press_2d_shaped plays each refocusing pulse at carrier positions xy_pulse_ppm
    # and returns the plain mean. Its own default, kept: 10 from -4 to 10 ppm, the same for every
    # molecule; the user may set more over that range. Universal PRESS, 3 T, TE 35, levels / Cr
    # (FID-A 1): 10 positions NAA 0.968 PCh 1.012 Glu 0.943 GABA 0.928, 40 positions NAA 1.009
    # PCh 1.006 Glu 0.983 GABA 0.942. Spanning each molecule's own shifts +- the bandwidth (21-23
    # Dec 2026) made each level follow its range: PCh 0.759 (23 Dec 2026)
    _CARRIERS = 10
    # spant resamples the pulse to fs_resamp (its own 100 us: 70 points for a 7 ms universal-ref,
    # singlets 1.6-2.5 % above FID-A; 10 us within 0.8 % at 2.3 x the time, 1 us exact at 14 x;
    # full panel 24 / 56 / 329 s; 21 Dec 2026). The default is spant's own, as published; the
    # user may set a finer 'Pulse Step' [us] on the sheet
    _PULSE_STEP_US = 100.0

    @staticmethod
    def _fid(entry):
        # spant's signals rotate in the opposite sense to FID-A's (and to the
        # fft + "4.65 + f/f0" axis the GUI and exporters assume): taken as-is,
        # NAA showed up mirrored at 7.3 ppm. The complex conjugate puts every
        # resonance at its own shift.
        return np.conj(np.asarray(entry['re'], dtype=float)
                       + 1j * np.asarray(entry['im'], dtype=float))

    def run_simulation(self, params, progress_callback=None, stop_event=None):
        from basisremy.core import spant_manager
        metabs = list(params.get('Metabolites') or [])
        if not metabs:
            raise ValueError("spant: no metabolites selected.")
        self._build_job(params, metabs[0])   # validate the inputs before any work

        runtime = spant_manager.preferred_runtime()
        where = spant_manager.ensure_runtime(runtime)
        print(f"spant runtime: {where}")

        self.last_failures = {}   # metab -> reason, surfaced by the GUI
        basis = {}
        for i, metab in enumerate(metabs):
            if stop_event and stop_event.is_set():
                print(f"  ⏹  Stopped before simulating {metab}.")
                break
            try:
                job = self._build_job(params, metab)
                result = spant_manager.run_worker(job, runtime=runtime)
                entry = result['basis'][metab]
                if job['sequence'] == 'mega_press':
                    on, off = self._fid(entry['on']), self._fid(entry['off'])
                    basis[f'{metab} (ON)'] = on
                    basis[f'{metab} (OFF)'] = off
                    basis[f'{metab} (DIFF)'] = on - off
                else:
                    basis[metab] = self._fid(entry)
                print(f"  ✓ {metab} simulated (spant {result.get('spant_version', '')})")
            except Exception as exc:  # noqa: BLE001
                print(f"  ✗ {metab}: {exc}")
                self.last_failures[metab] = str(exc)
            if progress_callback:
                progress_callback(i + 1, len(metabs))
        return basis
