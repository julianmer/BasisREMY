####################################################################################################
#                                          test_spant.py                                           #
####################################################################################################
#                                                                                                  #
# Purpose: spant backend — parameter schema, REMY parsing, the job handed to spant_worker.R,       #
#          runtime discovery, and live simulations when a local R with spant is available.         #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))

from basisremy.backends.spant_backend import SpantBackend
from basisremy.core import spant_manager


def _rscript_with_spant():
    r = spant_manager.find_rscript()
    return r if r and spant_manager.spant_version(r) else None


def _spant_runtime():
    """'local' (an R with spant), else 'docker' (the image the backend builds on first use), or
    None: the live tests run on whichever the machine has."""
    if _rscript_with_spant():
        return 'local'
    from basisremy.core.octave_manager import docker_disabled
    return 'docker' if not docker_disabled() and spant_manager.docker_available() else None


_BASE = {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0, 'TE': 35,
         'Linewidth': 1.0, 'Metabolites': ['naa']}
# a 31P scan at 7 T (spant's 31P shifts span -16.2 .. 6.8 ppm = 2.8 kHz)
_P31 = {'Samples': 4096, 'Bandwidth': 5000, 'Bfield': 7.0, 'TE': 10, 'Nucleus': '31P',
        'Linewidth': 'per molecule', 'Metabolites': ['pcr_31p']}


# ============================================================ schema
class TestSchema:

    @pytest.fixture
    def backend(self):
        return SpantBackend()

    def test_registered(self):
        from basisremy.core.basisremy import BasisREMY
        br = BasisREMY()
        assert 'Spant' in br.backends
        assert br.backends['Spant'].category == 'Spant'
        assert 'Spant' in br.categories and br.categories['Spant'] == ['Spant']

    def test_physics_blank_by_default(self, backend):
        for k in ('Samples', 'Bandwidth', 'Bfield', 'TE', 'Sequence'):
            assert backend.mandatory_params[k] is None

    @pytest.mark.parametrize("seq,shown,hidden", [
        ('PRESS', {'Tau 1', 'Tau 2'}, {'TM', 'Edit On', 'Path to Pulse'}),
        ('PRESS shaped', {'Tau 1', 'Path to Pulse', 'RefTp', 'Flip Angle'}, {'TM', 'Edit On'}),
        ('STEAM', {'TM', 'STEAM Variant'}, {'Tau 1', 'Edit On', 'Path to Pulse'}),
        ('sLASER', set(), {'Tau 1', 'TM', 'Edit On', 'Path to Pulse'}),
        ('MEGA-PRESS', {'Edit On', 'Edit Off', 'Edit Bandwidth (Hz)'}, {'Tau 1', 'TM'}),
        ('Pulse-acquire', set(), {'TE', 'Tau 1', 'TM', 'Edit On'}),
    ])
    def test_params_per_sequence(self, backend, seq, shown, hidden):
        backend.mandatory_params['Sequence'] = seq
        params = backend.get_params_for_mode()
        assert shown | {'Nucleus'} <= set(params)       # the sheet shows the Nucleus dropdown
        assert not (hidden & set(params))

    @pytest.mark.parametrize("protocol,expected", [
        ('PRESS_35', 'PRESS'), ('svs_se_30', 'Spin Echo'), ('STEAM_TE20', 'STEAM'),
        ('semi_LASER_TE30', 'sLASER'), ('MEGA_PRESS_GABA', 'MEGA-PRESS'),
        ('UnEdited', None), ('HERMES', None), ('LASER_TE30', None),   # UnEdited: no localisation
        ('Bruker:CSI (Pulse-acquire)', 'Pulse-acquire'), ('fid_13C', None),
        ('MEGA-sLASER', None), ('eja_svs_mslaser (MEGA-sLASER)', None), ('mega_special', None),
        ('mega_steam', None), ('STEAM_unsuppressed', 'STEAM'), ('unsuppressed_water_ref', None),
        ('IR_Semi_adi_SPECIAL_trigger', None),                       # semi-adiabatic SPECIAL
    ])
    def test_map_sequence_in(self, backend, protocol, expected):
        assert backend.map_sequence_in(protocol) == expected

    def test_parse_remy(self, backend):
        m, o = backend.parseREMY({'NumberOfDatapoints': 4096, 'SpectralWidth': 4000,
                                  'B0': 2.89, 'TE': 35, 'Protocol': 'PRESS_35'})
        assert m['Samples'] == 4096 and m['Bandwidth'] == 4000 and m['TE'] == 35
        assert m['Bfield'] == 2.89 and m['Sequence'] == 'PRESS'
        assert m['Center Freq'] == pytest.approx(42.577 * 2.89)
        m, _ = backend.parseREMY({'B0': 7.0, 'Nucleus': '31P'})
        assert m['Nucleus'] == '31P' and m['Center Freq'] == pytest.approx(17.235 * 7.0)
        m, _ = backend.parseREMY({'TE': 35})
        assert m['Bfield'] is None and m['Center Freq'] is None

    def test_spant_names_get_tooltips(self):
        from basisremy.core.parameter_registry import metabolite_full_name
        assert metabolite_full_name('naa') == 'N-Acetylaspartate'
        assert metabolite_full_name('sins') == 'scyllo-Inositol'


# ============================================================ job building
class TestJob:

    @pytest.fixture
    def backend(self):
        return SpantBackend()

    def test_press_defaults_to_spants_echoes(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'PRESS'}, 'naa')
        assert job['sequence'] == 'press'                    # seq_press_ideal: TE1 10 ms
        assert job['te1_s'] == pytest.approx(0.010) and job['te2_s'] == pytest.approx(0.025)
        job = backend._build_job({**_BASE, 'Sequence': 'PRESS', 'Tau 2': 17.5}, 'naa')
        assert job['te1_s'] == pytest.approx(0.0175)         # one given: the other is the rest
        assert job['ft_hz'] == pytest.approx(42.577e6 * 3.0)
        assert job['fs_hz'] == 2000 and job['n'] == 2048 and job['metabolites'] == ['naa']

    def test_press_explicit_taus_and_center_freq(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'PRESS', 'Tau 1': 10, 'Tau 2': 25,
                                  'Center Freq': 123.2}, 'cr')
        assert job['te1_s'] == pytest.approx(0.010) and job['te2_s'] == pytest.approx(0.025)
        assert job['ft_hz'] == pytest.approx(123.2e6)

    def test_slaser_scales_spant_split(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'sLASER', 'TE': 56}, 'naa')
        assert (job['te1_s'], job['te2_s'], job['te3_s']) == \
            pytest.approx((0.016, 0.022, 0.018))

    def test_slaser_user_split(self, backend):
        p = {**_BASE, 'Sequence': 'sLASER', 'TE': 56, 'sLASER TE1': 14, 'sLASER TE2': 28, 'sLASER TE3': 14}
        job = backend._build_job(p, 'naa')
        assert (job['te1_s'], job['te2_s'], job['te3_s']) == pytest.approx((0.014, 0.028, 0.014))
        with pytest.raises(ValueError, match='must equal TE'):
            backend._build_job({**p, 'sLASER TE3': 15}, 'naa')
        with pytest.raises(ValueError, match='all three'):
            backend._build_job({**p, 'sLASER TE3': None}, 'naa')

    def test_slaser_keys_shown_only_for_slaser(self, backend):
        backend.mandatory_params['Sequence'] = 'sLASER'
        assert 'sLASER TE1' in backend.get_params_for_mode()
        backend.mandatory_params['Sequence'] = 'PRESS'
        assert 'sLASER TE1' not in backend.get_params_for_mode()

    def test_mega_press(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'MEGA-PRESS', 'TE': 68,
                                  'Edit On': 1.9, 'Edit Off': 7.5,
                                  'Edit Bandwidth (Hz)': 110}, 'gaba')
        assert job['sequence'] == 'mega_press'
        assert job['te1_s'] == pytest.approx(0.015) and job['te2_s'] == pytest.approx(0.053)
        assert job['edit_on_ppm'] == 1.9 and job['edit_off_ppm'] == 7.5
        assert job['edit_bw_hz'] == 110

    @pytest.mark.parametrize("variant,key", [('Standard', 'ideal'),
                                             ('Coherence filter', 'cof'),
                                             ('z-rotation (Young)', 'young')])
    def test_steam_variants(self, backend, variant, key):
        job = backend._build_job({**_BASE, 'Sequence': 'STEAM', 'TE': 20, 'TM': 10,
                                  'STEAM Variant': variant}, 'naa')
        assert job['te_s'] == pytest.approx(0.020) and job['tm_s'] == pytest.approx(0.010)
        assert job['steam_variant'] == key

    def test_press_shaped_needs_pulse(self, backend, tmp_path):
        with pytest.raises(ValueError, match='Path to Pulse'):
            backend._build_job({**_BASE, 'Sequence': 'PRESS shaped'}, 'naa')
        from basisremy.core.pulse_library import resolve_pulse
        pulse = resolve_pulse('standard:sinc-ref', str(tmp_path))   # read for its bandwidth
        job = backend._build_job({**_BASE, 'Sequence': 'PRESS shaped',
                                  'Path to Pulse': str(pulse), 'RefTp': 5.0,
                                  'Flip Angle': 180}, 'naa')
        assert job['pulse_format'] == 'pta' and job['pulse_dur_s'] == pytest.approx(0.005)
        assert job['fs_resamp_s'] == 1e-4        # spant's own 100 us, as published

    def test_press_shaped_sampling_is_the_users(self, backend, tmp_path):
        from basisremy.core.pulse_library import resolve_pulse
        assert {'Pulse Step', 'Carrier Positions'} <= set(
            {**backend.mandatory_params, 'Sequence': 'PRESS shaped'})
        p = {**_BASE, 'Sequence': 'PRESS shaped', 'RefTp': 5.0, 'Flip Angle': 180,
             'Path to Pulse': str(resolve_pulse('standard:sinc-ref', str(tmp_path)))}
        job = backend._build_job({**p, 'Pulse Step': '2', 'Carrier Positions': '40'}, 'naa')
        assert job['fs_resamp_s'] == pytest.approx(2e-6)
        assert job['xy_n'] == 40
        for key in ('Pulse Step', 'Carrier Positions'):
            with pytest.raises(ValueError, match=key):          # blank: no silent default
                backend._build_job({**p, key: ''}, 'naa')
            with pytest.raises(ValueError, match='above 0'):
                backend._build_job({**p, key: 0}, 'naa')
        with pytest.raises(ValueError, match='whole number'):
            backend._build_job({**p, 'Carrier Positions': 2.5}, 'naa')

    def test_press_shaped_keeps_spants_level(self, backend, tmp_path, monkeypatch):
        """spant returns the mean over its carrier positions, and that is what BasisREMY gives
        (engines as published, 21 Dec 2026; it was rescaled to the mean over the slab). The
        positions are spant's own, 10 over -4..10 ppm for every molecule (23 Dec 2026)."""
        from basisremy.core.pulse_library import resolve_pulse
        jobs = []
        monkeypatch.setattr(spant_manager, 'preferred_runtime', lambda: 'local')
        monkeypatch.setattr(spant_manager, 'ensure_runtime', lambda runtime: 'stub')
        monkeypatch.setattr(spant_manager, 'run_worker', lambda job, runtime=None: jobs.append(job) or {
            'basis': {m: {'re': [1.0, 0.0], 'im': [0.0, 0.0]} for m in job['metabolites']},
            'xy_pulse_ppm': np.linspace(-7.5, 12.0, 61).tolist()})
        params = {**_BASE, 'Sequence': 'PRESS shaped', 'RefTp': 5.0, 'Flip Angle': 180,
                  'Path to Pulse': resolve_pulse('standard:sinc-ref', str(tmp_path))}
        fid = backend.run_simulation(params)['naa']
        assert jobs[-1]['xy_n'] == 10
        assert fid[0].real == 1.0

    def test_linewidth_per_molecule_is_spants_own(self, backend):
        """'per molecule': each molecule keeps its own width from get_mol_paras (the worker gets
        null); a value sets every metabolite; blank stays missing (23 Dec 2026)."""
        assert backend.mandatory_params['Linewidth'] == 'per molecule'
        assert backend.words == {'Linewidth': 'per molecule'}
        press = {**_BASE, 'Sequence': 'PRESS'}
        assert backend._build_job({**press, 'Linewidth': 'Per molecule'},
                                  'naa')['linewidth_hz'] is None
        assert backend._build_job({**press, 'Linewidth': '2'}, 'naa')['linewidth_hz'] == 2.0
        for blank in (None, '', 'abc'):
            with pytest.raises(ValueError, match='Linewidth'):
                backend._build_job({**press, 'Linewidth': blank}, 'naa')

    def test_per_molecule_is_not_carried_to_other_engines(self, backend):
        from basisremy.backends.fida_backends import FidaIdeal
        fida = FidaIdeal()
        own = fida.mandatory_params['Linewidth']
        fida.update_from_backend(backend)                 # spant -> FID-A: FID-A keeps its own
        assert fida.mandatory_params['Linewidth'] == own
        backend.mandatory_params['Linewidth'] = 1.5      # a number still moves across
        fida.update_from_backend(backend)
        assert fida.mandatory_params['Linewidth'] == 1.5

    def test_level_is_spants_own(self, backend, monkeypatch):
        """spant's signals as spant gives them: half those of FID-A, FSL-MRS and Vespa (ideal
        PRESS, Cr peak: 842 against 1691, 19 Dec 2026) and STEAM doubled by spant itself. They
        were doubled to the other engines' level until 21 Dec 2026 (engines as published)."""
        one = {'re': [1.0, 0.0], 'im': [0.0, 0.0]}
        monkeypatch.setattr(spant_manager, 'preferred_runtime', lambda: 'local')
        monkeypatch.setattr(spant_manager, 'ensure_runtime', lambda runtime: 'stub')
        monkeypatch.setattr(spant_manager, 'run_worker', lambda job, runtime=None: {
            'basis': {m: {'on': one, 'off': one} if job['sequence'] == 'mega_press' else one
                      for m in job['metabolites']}})
        for seq in ('PRESS', 'Spin Echo', 'sLASER', 'Pulse-acquire'):
            assert backend.run_simulation({**_BASE, 'Sequence': seq})['naa'][0].real == 1.0, seq
        mega = backend.run_simulation({**_BASE, 'Sequence': 'MEGA-PRESS', 'TE': 68, 'Edit On': 1.9,
                                       'Edit Off': 7.5, 'Edit Bandwidth (Hz)': 110})
        assert mega['naa (ON)'][0].real == 1.0 and mega['naa (OFF)'][0].real == 1.0
        for variant in SpantBackend._STEAM_VARIANTS:
            steam = backend.run_simulation({**_BASE, 'Sequence': 'STEAM', 'TM': 10,
                                            'STEAM Variant': variant})
            assert steam['naa'][0].real == 1.0, variant

    def test_pulse_acquire_needs_no_te(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'Pulse-acquire', 'TE': None}, 'naa')
        assert job['sequence'] == 'pulse_acquire' and 'te_s' not in job

    @pytest.mark.parametrize("missing", ['Samples', 'Bandwidth', 'Bfield', 'TE'])
    def test_missing_inputs_raise(self, backend, missing):
        with pytest.raises(ValueError, match=missing):
            backend._build_job({**_BASE, 'Sequence': 'PRESS', missing: None}, 'naa')

    def test_unknown_sequence_raises(self, backend):
        with pytest.raises(ValueError, match='Sequence'):
            backend._build_job({**_BASE, 'Sequence': 'HERMES'}, 'naa')

    def test_1h_job_names_no_nucleus(self, backend):
        job = backend._build_job({**_BASE, 'Sequence': 'PRESS'}, 'naa')
        assert 'nuc' not in job and job['ref_ppm'] == 4.65
        assert job['ft_hz'] == pytest.approx(42.577e6 * 3.0)

    @pytest.mark.parametrize("seq", ['Pulse-acquire', 'Spin Echo'])
    def test_31p_job(self, backend, seq):
        """31P: spant's nuc, 0 Hz at PCr (0 ppm), the 31P frequency from the field."""
        job = backend._build_job({**_P31, 'Sequence': seq}, 'pcr_31p')
        assert job['nuc'] == '31P' and job['ref_ppm'] == 0.0
        assert job['ft_hz'] == pytest.approx(17.235e6 * 7.0)
        assert ('te_s' in job) == (seq == 'Spin Echo')

    @pytest.mark.parametrize("seq", ['PRESS', 'STEAM', 'sLASER', 'MEGA-PRESS', 'PRESS shaped'])
    def test_31p_only_with_spants_nucleus_sequences(self, backend, seq):
        with pytest.raises(ValueError, match='31P runs with Pulse-acquire or Spin Echo only'):
            backend._build_job({**_P31, 'Sequence': seq}, 'pcr_31p')

    def test_molecules_must_be_of_the_scans_nucleus(self, backend):
        with pytest.raises(ValueError, match='naa is not a 31P molecule'):
            backend._build_job({**_P31, 'Sequence': 'Pulse-acquire'}, 'naa')
        with pytest.raises(ValueError, match='pcr_31p is not a 1H molecule'):
            backend._build_job({**_BASE, 'Sequence': 'Pulse-acquire'}, 'pcr_31p')

    def test_other_nuclei_raise(self, backend):
        with pytest.raises(ValueError, match='13C'):
            backend._build_job({**_P31, 'Nucleus': '13C', 'Sequence': 'Pulse-acquire'}, 'pcr_31p')

    def test_set_nucleus_swaps_the_library(self, backend):
        assert backend.dropdown['Nucleus'] == ['1H', '31P']
        backend.set_nucleus('31P')
        assert set(backend.metabs) == set(SpantBackend._METABS_31P)
        assert backend.mandatory_params['Metabolites'] == list(SpantBackend._METABS_31P)
        backend.metabs['gpe_31p'] = False          # a user's choice stays while the nucleus does
        backend.set_nucleus('31p')
        assert backend.metabs['gpe_31p'] is False
        backend.set_nucleus(None)
        assert set(backend.metabs) == set(SpantBackend._METABS_DEFAULT)
        assert 'naa' in backend.mandatory_params['Metabolites']


# ============================================================ runtime discovery
class TestManager:

    def test_env_override_for_rscript(self, monkeypatch, tmp_path):
        fake = tmp_path / 'Rscript'
        fake.write_text('#!/bin/sh\n')
        monkeypatch.setenv('BASISREMY_RSCRIPT', str(fake))
        assert spant_manager.find_rscript() == str(fake)

    def test_env_override_for_runtime(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_SPANT_RUNTIME', 'local')
        assert spant_manager.preferred_runtime() == 'local'
        monkeypatch.setenv('BASISREMY_SPANT_RUNTIME', 'docker')
        assert spant_manager.preferred_runtime() == 'docker'

    def test_installed_r_then_docker_then_local(self, monkeypatch):
        monkeypatch.delenv('BASISREMY_SPANT_RUNTIME', raising=False)
        monkeypatch.setattr(spant_manager, 'docker_available', lambda: True)
        monkeypatch.setattr(spant_manager, 'find_rscript', lambda: '/usr/bin/Rscript')
        monkeypatch.setattr(spant_manager, 'spant_version', lambda r: spant_manager.SPANT_VERSION)
        assert spant_manager.preferred_runtime() == 'local'
        monkeypatch.setattr(spant_manager, 'spant_version', lambda r: None)
        assert spant_manager.preferred_runtime() == 'docker'
        monkeypatch.setattr(spant_manager, 'docker_available', lambda: False)
        assert spant_manager.preferred_runtime() == 'local'
        monkeypatch.setattr(spant_manager, 'find_rscript', lambda: None)
        with pytest.raises(spant_manager.SpantUnavailable, match='Docker'):
            spant_manager.preferred_runtime()

    def test_worker_script_ships(self):
        assert spant_manager._WORKER.is_file()

    def test_spant_release_is_pinned(self):
        """Docker and the local R run the same spant release; the image tag carries it, so a new
        pin builds a new image (4.5.0: identical signals to 3.6.0 on every sequence, 23 Dec 2026)."""
        v = spant_manager.SPANT_VERSION
        assert v == '4.5.0'
        assert spant_manager._DOCKER_IMAGE == f'basisremy-spant:{v}'
        assert f'version = "{v}"' in spant_manager._DOCKERFILE
        assert f'packageVersion("spant") == "{v}"' in spant_manager._DOCKERFILE

    def test_local_r_gets_the_pinned_release(self, monkeypatch):
        """Another installed spant version is replaced by the pinned one; the pinned one is kept."""
        versions, calls = iter(['3.6.0', spant_manager.SPANT_VERSION]), []
        monkeypatch.setattr(spant_manager, 'spant_version', lambda r: next(versions))
        monkeypatch.setattr(spant_manager.subprocess, 'run',
                            lambda cmd, **kw: calls.append(cmd) or spant_manager.subprocess.CompletedProcess(cmd, 0, "", ""))
        assert spant_manager.ensure_spant('Rscript', log=lambda m: None) == spant_manager.SPANT_VERSION
        assert len(calls) == 1 and 'install_version("spant", version = "4.5.0"' in calls[0][-1]
        monkeypatch.setattr(spant_manager, 'spant_version', lambda r: spant_manager.SPANT_VERSION)
        assert spant_manager.ensure_spant('Rscript', log=lambda m: None) == '4.5.0'
        assert len(calls) == 1                                    # nothing installed

    def test_docker_image_is_downloaded_before_it_is_built(self, monkeypatch):
        """The published image is fetched and tagged; a build runs only where that fails, and
        nothing is fetched where the image is here."""
        run = spant_manager.subprocess.CompletedProcess
        local, published = spant_manager._DOCKER_IMAGE, spant_manager._PREBUILT_IMAGE
        assert published == f'ghcr.io/julianmer/basisremy-spant:{spant_manager.SPANT_VERSION}'

        def docker(fails):
            calls = []
            monkeypatch.setattr(
                spant_manager.subprocess, 'run',
                lambda cmd, **kw: calls.append(cmd[1:]) or run(cmd, int(cmd[1] in fails), "", ""))
            assert spant_manager.ensure_docker_image(log=lambda m: None) == local
            return calls

        assert docker({'image'}) == [['image', 'inspect', local], ['pull', published],
                                     ['tag', published, local]]
        assert docker({'image', 'pull'})[-1] == ['build', '-t', local, '-']     # offline
        assert docker(set()) == [['image', 'inspect', local]]


# ============================================================ live (local R or Docker spant)
_RUNTIME = _spant_runtime()


@pytest.mark.backend
@pytest.mark.slow
@pytest.mark.skipif(_RUNTIME is None,
                    reason="no spant runtime: no local R with spant (BASISREMY_RSCRIPT) and no Docker")
class TestSpantLive:

    @pytest.fixture(autouse=True)
    def runtime(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_SPANT_RUNTIME', _RUNTIME)

    @staticmethod
    def _peak_ppm(fid, bw, bfield):
        spec = np.abs(np.fft.fftshift(np.fft.fft(fid)))
        ppm = np.linspace(-bw / 2, bw / 2, fid.size) / (42.577 * bfield) + 4.65
        return ppm[np.argmax(spec)]

    def test_press_naa_cr(self):
        b = SpantBackend()
        result = b.run_simulation({**_BASE, 'Sequence': 'PRESS',
                                   'Metabolites': ['naa', 'cr']})
        assert set(result) == {'naa', 'cr'} and not b.last_failures
        for m in ('naa', 'cr'):
            fid = result[m]
            assert fid.dtype.kind == 'c' and fid.size == 2048
            assert np.max(np.abs(fid)) > 0
        # NAA singlet at 2.01 ppm, Cr methyl at 3.03 ppm on the GUI's axis
        assert abs(self._peak_ppm(result['naa'], 2000, 3.0) - 2.01) < 0.05
        assert abs(self._peak_ppm(result['cr'], 2000, 3.0) - 3.03) < 0.05

    def test_mega_press_subspectra(self):
        b = SpantBackend()
        result = b.run_simulation({**_BASE, 'Sequence': 'MEGA-PRESS', 'TE': 68,
                                   'Edit On': 1.9, 'Edit Off': 7.5,
                                   'Edit Bandwidth (Hz)': 110,
                                   'Metabolites': ['gaba']})
        assert {'gaba (ON)', 'gaba (OFF)', 'gaba (DIFF)'} <= set(result)
        assert np.allclose(result['gaba (DIFF)'], result['gaba (ON)'] - result['gaba (OFF)'])
        # editing must change the GABA signal
        assert np.max(np.abs(result['gaba (DIFF)'])) > 1e-3 * np.max(np.abs(result['gaba (OFF)']))

    def test_matches_fida_ideal_press(self):
        """Same acquisition through FID-A's ideal PRESS (Docker or local
        Octave): the singlet-dominated metabolites must agree closely."""
        from basisremy.core.basisremy import BasisREMY
        from basisremy.core.octave_manager import OctaveManager
        om = OctaveManager()
        if not (om.check_docker_availability() or om.check_local_octave_availability()):
            pytest.skip("no Octave runtime for the FID-A reference")
        spant = SpantBackend().run_simulation(
            {**_BASE, 'Sequence': 'PRESS', 'Tau 1': 17.5, 'Tau 2': 17.5,
             'Metabolites': ['naa', 'cr', 'lac', 'glu']})
        br = BasisREMY()
        br.set_backend('FidaIdeal')
        br.backend.initialize_octave(prefer_docker=True)
        fida = br.backend.run_simulation(
            {'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0,
             'Linewidth': 1.0, 'TE': 35, 'TE2': 0, 'Metabolites': ['NAA', 'Cr', 'Lac', 'Glu']})
        ppm = np.linspace(-1000, 1000, 2048) / (42.577 * 3.0) + 4.65
        win = (ppm > 0.5) & (ppm < 4.2)
        # Glu (strongly coupled) only agrees because FidaIdeal's PRESS is a
        # symmetric TE/2 + TE/2 as given to spant here — it guards that echo split
        for a, b in (('naa', 'NAA'), ('cr', 'Cr'), ('lac', 'Lac'), ('glu', 'Glu')):
            s1 = np.abs(np.fft.fftshift(np.fft.fft(spant[a])))
            s2 = np.abs(np.fft.fftshift(np.fft.fft(fida[b])))
            r = np.corrcoef(s1[win], s2[win])[0, 1]
            assert r > 0.99, f"{a}: r = {r:.3f} against FID-A"
            if a in ('naa', 'cr'):                 # singlets: spant's level is half FID-A's
                assert 2 * s1[win].max() == pytest.approx(s2[win].max(), rel=0.02), a
        # STEAM: spant doubles its own, so it is level with FID-A's as it comes
        steam = {'Sequence': 'STEAM', 'TE': 20, 'TM': 10}
        s1 = SpantBackend().run_simulation({**_BASE, **steam, 'Metabolites': ['cr']})['cr']
        s2 = br.backend.run_simulation(
            {**steam, 'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0, 'Linewidth': 1.0,
             'Metabolites': ['Cr']})['Cr']
        assert np.abs(np.fft.fft(s1)).max() == pytest.approx(np.abs(np.fft.fft(s2)).max(), rel=0.02)

    def test_docker_runtime_matches_local(self, monkeypatch):
        """The Docker image and the local R give the same numbers (image
        built on first use elsewhere; here only if it already exists)."""
        import subprocess
        from basisremy.core.octave_manager import docker_disabled
        if _RUNTIME != 'local':
            pytest.skip("no local R with spant to compare the Docker image with")
        if docker_disabled():
            pytest.skip('Docker disabled by BASISREMY_NO_DOCKER')
        try:
            have = subprocess.run(['docker', 'image', 'inspect', spant_manager._DOCKER_IMAGE],
                                  capture_output=True)
        except FileNotFoundError:
            pytest.skip('no docker binary')
        have = subprocess.run(['docker', 'image', 'inspect', spant_manager._DOCKER_IMAGE],
                              capture_output=True)
        if have.returncode != 0:
            pytest.skip("spant Docker image not built on this machine")
        local = SpantBackend().run_simulation({**_BASE, 'Sequence': 'PRESS'})
        monkeypatch.setenv('BASISREMY_SPANT_RUNTIME', 'docker')
        docker = SpantBackend().run_simulation({**_BASE, 'Sequence': 'PRESS'})
        assert np.max(np.abs(docker['naa'] - local['naa'])) < 1e-9

    def test_linewidth_per_molecule_is_spants_own(self):
        """'per molecule': spant's own widths, NAA 0.5 Hz and Cr 2 Hz (get_mol_paras)."""
        own = SpantBackend().run_simulation({**_BASE, 'Sequence': 'PRESS',
                                             'Linewidth': 'per molecule',
                                             'Metabolites': ['naa', 'cr']})
        for m, lw in (('naa', 0.5), ('cr', 2.0)):
            set_ = SpantBackend().run_simulation({**_BASE, 'Sequence': 'PRESS', 'Linewidth': lw,
                                                  'Metabolites': [m]})[m]
            assert np.max(np.abs(own[m] - set_)) < 1e-9 * np.max(np.abs(set_))
        one = SpantBackend().run_simulation({**_BASE, 'Sequence': 'PRESS', 'Metabolites': ['cr']})
        assert np.max(np.abs(own['cr'] - one['cr'])) > 0.01 * np.max(np.abs(one['cr']))

    def test_press_shaped_carriers_are_spants_own(self, tmp_path):
        """Default carrier positions are seq_press_2d_shaped's own: 10 over -4..10 ppm."""
        from basisremy.core.pulse_library import resolve_pulse
        b = SpantBackend()
        p = {**b.mandatory_params, **_BASE, 'Sequence': 'PRESS shaped', 'RefTp': 5.0,
             'Path to Pulse': str(resolve_pulse('standard:sinc-ref', str(tmp_path)))}
        for n in (10, 12):
            out = spant_manager.run_worker(b._build_job({**p, 'Carrier Positions': n}, 'naa'),
                                           runtime=_RUNTIME)
            assert out['ok'] and np.allclose(out['xy_pulse_ppm'], np.linspace(-4, 10, n))

    @pytest.mark.parametrize("seq,extra", [
        ('STEAM', {'TE': 20, 'TM': 10, 'STEAM Variant': 'Coherence filter'}),
        ('sLASER', {'TE': 30}),
        ('Spin Echo', {'TE': 30}),
        ('Pulse-acquire', {}),
    ])
    def test_other_sequences_run(self, seq, extra):
        b = SpantBackend()
        result = b.run_simulation({**_BASE, 'Sequence': seq, **extra})
        assert 'naa' in result and np.max(np.abs(result['naa'])) > 0
        assert abs(self._peak_ppm(result['naa'], 2000, 3.0) - 2.01) < 0.05

    # ---- 31P (spant's 31P library, seq_pulse_acquire / seq_spin_echo_ideal with nuc)
    @staticmethod
    def _peak_ppm_31p(fid, bw=5000, bfield=7.0):
        spec = np.abs(np.fft.fftshift(np.fft.fft(fid)))
        ppm = np.linspace(-bw / 2, bw / 2, fid.size) / (17.235 * bfield)     # 0 Hz at PCr
        return ppm[np.argmax(spec)]

    def test_31p_pulse_acquire_lines_at_spants_shifts(self):
        b = SpantBackend()
        out = b.run_simulation({**_P31, 'Sequence': 'Pulse-acquire',
                                'Metabolites': ['pcr_31p', 'pi_31p', 'gpc_31p', 'pch_31p']})
        assert not b.last_failures
        for m, ppm in (('pcr_31p', 0.0), ('pi_31p', 4.84), ('gpc_31p', 2.94), ('pch_31p', 6.23)):
            assert abs(self._peak_ppm_31p(out[m]) - ppm) < 0.02, m

    def test_31p_spin_echo_atp(self):
        """ATP's three groups (gamma -2.53, alpha -7.56, beta -16.18 ppm), J-coupled."""
        b = SpantBackend()
        fid = b.run_simulation({**_P31, 'Sequence': 'Spin Echo',
                                'Metabolites': ['atp_31p']})['atp_31p']
        spec = np.abs(np.fft.fftshift(np.fft.fft(fid)))
        ppm = np.linspace(-2500, 2500, fid.size) / (17.235 * 7.0)
        for shift in (-2.53, -7.56, -16.18):
            near = np.abs(ppm - shift) < 0.3
            assert spec[near].max() > 0.2 * spec.max(), shift

    @pytest.mark.parametrize("seq,call", [
        ('Pulse-acquire', 'seq_pulse_acquire'),
        ('Spin Echo', 'seq_spin_echo_ideal, TE = 0.01'),
    ])
    def test_31p_matches_spant_alone(self, tmp_path, seq, call):
        """BasisREMY's 31P basis is spant's own: sim_basis called by hand as spant documents it
        (nuc = "31P", 0 Hz at 0 ppm), conjugated as every spant signal is (_fid)."""
        import subprocess
        ft = 17.235e6 * 7.0
        out = '/data/out.csv' if _RUNTIME == 'docker' else (tmp_path / 'out.csv').as_posix()
        (tmp_path / 'alone.R').write_text(
            'suppressPackageStartupMessages(library(spant))\n'
            f'acq <- def_acq_paras(ft = {ft!r}, fs = 5000, N = 4096, ref = 0, nuc = "31P")\n'
            f'b <- sim_basis(list(get_mol_paras("pi_31p")), {call.split(",")[0]}, acq, '
            f'nuc = "31P"{"," + call.split(",", 1)[1] if "," in call else ""})\n'
            'm <- basis2mrs_data(b); if (is_fd(m)) m <- fd2td(m)\n'
            f'd <- as.vector(m$data); write.csv(data.frame(re = Re(d), im = Im(d)), "{out}")\n')
        if _RUNTIME == 'docker':
            cmd = ['docker', 'run', '--rm', '-v', f'{tmp_path}:/data', spant_manager._DOCKER_IMAGE,
                   'Rscript', '/data/alone.R']
        else:
            cmd = [spant_manager.find_rscript(), str(tmp_path / 'alone.R')]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        assert proc.returncode == 0, proc.stderr[-800:]
        ref = np.loadtxt(tmp_path / 'out.csv', delimiter=',', skiprows=1, usecols=(1, 2))
        alone = ref[:, 0] + 1j * ref[:, 1]
        ours = SpantBackend().run_simulation({**_P31, 'Sequence': seq,
                                              'Metabolites': ['pi_31p']})['pi_31p']
        assert np.max(np.abs(alone)) > 0
        assert np.max(np.abs(np.conj(alone) - ours)) < 1e-9 * np.max(np.abs(alone))
