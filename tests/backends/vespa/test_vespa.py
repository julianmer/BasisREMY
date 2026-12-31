####################################################################################################
#                                        test_vespa.py                                             #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 27/08/26                                                                                #
#                                                                                                  #
# Purpose: Test the Vespa (PyGAMMA) backend scaffold: registry integration, parameter schema,      #
#          REMY parsing, sequence mapping, and the availability guidance at simulation time.       #
#                                                                                                  #
####################################################################################################


#*************#
#   imports   #
#*************#
import sys, os
import pytest
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))

from basisremy.core.basisremy import BasisREMY
from basisremy.backends.vespa_backend import VespaBackend


class TestVespaBackend:

    def test_registered_with_own_category(self):
        br = BasisREMY()
        assert 'Vespa' in br.backends
        assert 'Vespa' in br.categories
        assert br.categories['Vespa'] == ['Vespa']

    def test_switch_to_vespa(self):
        br = BasisREMY()
        br.set_backend('Vespa')
        assert br.backend.name == 'Vespa'
        assert br.get_current_category() == 'Vespa'

    def test_no_scan_physics_defaults(self):
        b = VespaBackend()
        # Scan physics must come from REMY or the user — never fake defaults
        for key in ('Sequence', 'Samples', 'Bandwidth', 'Bfield', 'TE',
                    'Center Freq'):
            assert b.mandatory_params[key] is None, key
        assert b.mandatory_params['Nucleus'] == '1H'
        assert b.mandatory_params['Metabolites']

    def test_tm_hidden_unless_steam(self):
        b = VespaBackend()
        b.mandatory_params['Sequence'] = 'PRESS'
        assert 'TM' not in b.get_params_for_mode()
        b.mandatory_params['Sequence'] = 'STEAM'
        assert 'TM' in b.get_params_for_mode()

    def test_vespa_own_spin_systems(self):
        lib = VespaBackend._load_spin_systems()
        assert set(lib) == set(VespaBackend().metabs)
        assert 'Asc' not in lib and 'Glc' not in lib          # not in Vespa's database
        # several Vespa entries make up one molecule
        assert len(lib['GSH']) == 2 and len(lib['PCh']) == 2 and len(lib['GPC']) == 3
        pe = lib['PE'][0]
        assert pe['iso'] == ['1H'] * 4 + ['14N', '31P']        # real nuclei, not 100 / 40 ppm protons
        assert lib['NAAG'][0]['shifts_ppm'] == [2.042]         # Vespa's 'NAAG-truncated'
        gaba = lib['GABA'][0]
        assert gaba['shifts_ppm'] == [2.284, 2.284, 1.889, 1.889, 3.0128, 3.0128]
        assert gaba['j_hz'][0][1] == -10.744 and gaba['j_hz'][0][2] == 7.755   # pairs (0,1), (0,2)

    def test_vespa_line_defaults(self):
        # Vespa's export default: 3 Hz Gaussian; Lorentzian / None selectable
        b = VespaBackend()
        assert b.mandatory_params['Linewidth'] == 3.0
        assert b.mandatory_params['Lineshape'] == 'Gaussian'
        assert b.dropdown['Lineshape'] == ['Gaussian', 'Lorentzian', 'None']
        with pytest.raises(ValueError, match='Lineshape'):
            b.run_simulation({**b.mandatory_params, 'Sequence': 'PRESS', 'Lineshape': 'Voigt'})

    def test_tau_only_for_press(self):
        b = VespaBackend()
        for seq in ('PRESS', 'PRESS shaped'):
            b.mandatory_params['Sequence'] = seq
            assert {'Tau 1', 'Tau 2'} <= set(b.get_params_for_mode())
        for seq in ('STEAM', 'Spin Echo'):
            b.mandatory_params['Sequence'] = seq
            assert 'Tau 1' not in b.get_params_for_mode()

    def test_pulse_params_only_for_press_shaped(self):
        b = VespaBackend()
        b.mandatory_params['Sequence'] = 'PRESS'
        assert 'Path to Pulse' not in b.get_params_for_mode()
        assert 'RefTp' not in b.get_params_for_mode()
        b.mandatory_params['Sequence'] = 'PRESS shaped'
        assert 'Path to Pulse' in b.get_params_for_mode()
        assert 'RefTp' in b.get_params_for_mode()
        assert b.file_selection == ['Path to Pulse']

    def test_press_shaped_requires_pulse(self):
        b = VespaBackend()
        params = dict(b.mandatory_params)
        params.update({'Sequence': 'PRESS shaped', 'Path to Pulse': None})
        with pytest.raises(ValueError, match='Path to Pulse'):
            b.run_simulation(params)

    def test_parse_remy_mapping(self):
        b = VespaBackend()
        mandatory, optional = b.parseREMY({
            'NumberOfDatapoints': 4096, 'SpectralWidth': 4000,
            'B0': 2.89, 'TE': 30, 'Protocol': 'svs_se_30',
            'Center Freq': 123.25, 'TR': 2000,
        })
        assert mandatory['Samples'] == 4096
        assert mandatory['Bandwidth'] == 4000
        assert mandatory['Bfield'] == pytest.approx(2.89)
        assert mandatory['Sequence'] == 'Spin Echo'
        assert mandatory['Center Freq'] == pytest.approx(123.25)
        assert optional['TR'] == 2000

    def test_center_freq_derived_from_bfield(self):
        b = VespaBackend()
        mandatory, _ = b.parseREMY({'B0': 3.0})
        assert mandatory['Center Freq'] == pytest.approx(42.577 * 3.0)

    def test_sequence_synonyms(self):
        b = VespaBackend()
        assert b.map_sequence_in('UnEdited') is None     # MRSCloud's 'no editing': names no localisation
        assert b.map_sequence_in('unsuppressed_water_ref') is None
        assert b.map_sequence_in('steam_te11') == 'STEAM'
        assert b.map_sequence_in('MEGA-PRESS') is None  # not supported (yet)
        assert b.map_sequence_in('Bruker:CSI (Pulse-acquire)') is None   # 'se' inside a word
        assert b.map_sequence_in('csi_se_30') == 'Spin Echo'

    def test_unsupported_sequence_raises(self):
        b = VespaBackend()
        params = dict(b.mandatory_params)
        params['Sequence'] = 'LASER'
        with pytest.raises(ValueError, match='unsupported Sequence'):
            b.run_simulation(params)

    def test_steam_requires_tm(self):
        b = VespaBackend()
        params = dict(b.mandatory_params)
        params.update({'Sequence': 'STEAM', 'TM': None})
        with pytest.raises(ValueError, match='TM'):
            b.run_simulation(params)


class TestPyGammaManager:
    """Worker plumbing, tested with a fake worker (no PyGAMMA needed)."""

    def _fake_worker(self, tmp_path, body):
        w = tmp_path / 'fake_worker.py'
        w.write_text(body)
        return w

    def test_run_worker_roundtrip(self, tmp_path):
        import sys as _sys
        from basisremy.core.pygamma_manager import run_worker
        worker = self._fake_worker(tmp_path, (
            "import json, sys\n"
            "job = json.load(open(sys.argv[1]))\n"
            "out = {'ok': True, 'basis': {m: {'re': [1.0], 'im': [0.0]}\n"
            "       for m in job['metabolites']}}\n"
            "json.dump(out, open(sys.argv[2], 'w'))\n"
        ))
        basis = run_worker({'metabolites': {'NAA': []}},
                           python=_sys.executable, worker=worker)
        assert basis['NAA']['re'] == [1.0]

    def test_run_worker_error_surfaces(self, tmp_path):
        import sys as _sys
        from basisremy.core.pygamma_manager import run_worker
        worker = self._fake_worker(tmp_path, (
            "import json, sys\n"
            "json.dump({'ok': False, 'error': 'boom'}, open(sys.argv[2], 'w'))\n"
        ))
        with pytest.raises(RuntimeError, match='boom'):
            run_worker({'metabolites': {}}, python=_sys.executable, worker=worker)

    def test_run_worker_timeout(self, tmp_path):
        import sys as _sys
        from basisremy.core.pygamma_manager import run_worker
        worker = self._fake_worker(tmp_path, "import time\ntime.sleep(30)\n")
        with pytest.raises(RuntimeError, match='timed out'):
            run_worker({'metabolites': {}}, timeout=1.0,
                       python=_sys.executable, worker=worker)

    def test_run_worker_stops_mid_run(self, tmp_path):
        # no time limit by default (Vespa's GPC runs for many minutes); Stop ends the worker
        import sys as _sys, threading, time
        from basisremy.core.pygamma_manager import run_worker
        worker = self._fake_worker(tmp_path, "import time\ntime.sleep(30)\n")
        stop = threading.Event()
        threading.Timer(1.0, stop.set).start()
        t = time.time()
        with pytest.raises(RuntimeError, match='stopped'):
            run_worker({'metabolites': {}}, python=_sys.executable, worker=worker, stop_event=stop)
        assert time.time() - t < 10

    def test_pygamma_release_is_pinned(self):
        """The environment and the Docker image install the same PyGAMMA release; the image tag
        carries it, so a new pin gets a new image."""
        from basisremy.core import pygamma_manager as m
        v = m.PYGAMMA_VERSION
        assert f'pygamma=={v}' in m._PACKAGES and f"'pygamma=={v}'" in m._DOCKERFILE
        assert m._DOCKER_IMAGE == f'basisremy-pygamma:{v}'
        assert m._PREBUILT_IMAGE == f'ghcr.io/julianmer/basisremy-pygamma:{v}'

    def test_docker_image_is_downloaded_before_it_is_built(self, monkeypatch):
        """The published image is fetched (the Intel one, on every machine) and tagged; a build
        runs only where that fails, and nothing is fetched where the image is here."""
        from basisremy.core import pygamma_manager as m
        local, published = m._DOCKER_IMAGE, m._PREBUILT_IMAGE

        def docker(fails):
            calls = []
            monkeypatch.setattr(
                m.subprocess, 'run',
                lambda cmd, **kw: calls.append(cmd[1:])
                or m.subprocess.CompletedProcess(cmd, int(cmd[1] in fails), "", ""))
            assert m.ensure_docker_image(log=lambda msg: None) == local
            return calls

        assert docker({'image'}) == [['image', 'inspect', local],
                                     ['pull', '--platform', 'linux/amd64', published],
                                     ['tag', published, local]]
        built = docker({'image', 'pull'})                                    # offline
        assert built[-1] == ['build', '--platform', 'linux/amd64', '-t', local, '-']
        assert docker(set()) == [['image', 'inspect', local]]


@pytest.mark.backend
@pytest.mark.slow
class TestVespaLive:
    """Live PyGAMMA simulation through the real backend (side-environment or Docker)."""

    def test_press_naa_cr(self):
        import numpy as np
        from basisremy.core import pygamma_manager
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        br = BasisREMY()
        br.set_backend('Vespa')
        basis = br.backend.run_simulation({
            'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 2000,
            'Bfield': 3.0, 'TE': 35, 'Nucleus': '1H',
            'Center Freq': 127.732, 'Metabolites': ['NAA', 'Cr'],
        })
        assert not br.backend.last_failures
        ppm = np.linspace(-1000, 1000, 2048) / 127.732 + 4.65
        for metab, expected in (('NAA', 2.01), ('Cr', 3.03)):
            spec = np.abs(np.fft.fftshift(np.fft.fft(basis[metab])))
            peak = ppm[np.argmax(spec)]
            assert abs(peak - expected) < 0.05, \
                f"{metab} peak at {peak:.2f}, expected {expected}"

    def test_steam_naa_cr_half_amplitude(self):
        """STEAM peaks land where PRESS's do; for the uncoupled NAA CH3
        singlet the stimulated echo is half the spin-echo amplitude."""
        import numpy as np
        from basisremy.core import pygamma_manager
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        br = BasisREMY()
        br.set_backend('Vespa')
        common = {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0,
                  'TE': 20, 'Nucleus': '1H', 'Center Freq': 127.732,
                  'Metabolites': ['NAA', 'Cr']}
        steam = br.backend.run_simulation({**common, 'Sequence': 'STEAM', 'TM': 10})
        assert not br.backend.last_failures
        press = br.backend.run_simulation({**common, 'Sequence': 'PRESS'})
        ppm = np.linspace(-1000, 1000, 2048) / 127.732 + 4.65
        for metab, expected in (('NAA', 2.01), ('Cr', 3.03)):
            spec = np.abs(np.fft.fftshift(np.fft.fft(steam[metab])))
            peak = ppm[np.argmax(spec)]
            assert abs(peak - expected) < 0.05, \
                f"{metab} STEAM peak at {peak:.2f}, expected {expected}"
        s_naa = np.abs(np.fft.fftshift(np.fft.fft(steam['NAA'])))
        p_naa = np.abs(np.fft.fftshift(np.fft.fft(press['NAA'])))
        sel = np.abs(ppm - 2.01) < 0.1
        ratio = s_naa[sel].max() / p_naa[sel].max()
        assert abs(ratio - 0.5) < 0.05, f"STEAM/PRESS NAA singlet ratio {ratio:.3f}, expected 0.5"

    def test_lineshape_is_vespas_apodize(self):
        """Same lines, broadened as Vespa's apodize(): Gaussian exp(-(0.6 pi lw t)^2),
        Lorentzian exp(-pi lw t), None bare."""
        import numpy as np
        from basisremy.core import pygamma_manager
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        b = VespaBackend()
        common = {'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0,
                  'TE': 35, 'Nucleus': '1H', 'Center Freq': 127.732, 'Metabolites': ['Cr'],
                  'Linewidth': 3.0}
        bare = b.run_simulation({**common, 'Lineshape': 'None'})['Cr']
        t = np.arange(2048) / 2000.0
        for shape, env in (('Gaussian', np.exp(-(3.0 * np.pi * 0.6 * t) ** 2)),
                           ('Lorentzian', np.exp(-3.0 * np.pi * t))):
            fid = b.run_simulation({**common, 'Lineshape': shape})['Cr']
            assert np.allclose(fid, bare * env, atol=1e-9 * np.abs(bare).max()), shape

    def test_pe_has_no_aliased_heteronucleus_line(self):
        """FID-A's systems put 14N / 31P in as protons at 100 / 40 ppm, which aliased into the
        spectrum (PE's largest peak at 6.06 ppm); Vespa's own PE has real nuclei."""
        import numpy as np
        from basisremy.core import pygamma_manager
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        b = VespaBackend()
        fid = b.run_simulation({'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 2000,
                                'Bfield': 3.0, 'TE': 35, 'Nucleus': '1H', 'Center Freq': 127.732,
                                'Metabolites': ['PE']})['PE']
        assert not b.last_failures
        ppm = np.linspace(-1000, 1000, 2048) / 127.732 + 4.65
        spec = np.abs(np.fft.fftshift(np.fft.fft(fid)))
        assert 3.1 < ppm[np.argmax(spec)] < 4.1
        # where the alias was the largest peak (dispersion wings of the 3 Hz Gaussian: ~2 %)
        assert spec[(ppm > 5.8) & (ppm < 6.3)].max() < 0.05 * spec.max()

    def test_press_split_matches_fida_ideal(self):
        """Vespa's PRESS Ideal timing (TE1/2, (TE1+TE2)/2, TE2/2) at an asymmetric split
        gives FID-A's sim_press spectrum for strongly coupled Glu, and differs from the
        symmetric one."""
        import numpy as np
        from basisremy.core import pygamma_manager
        from basisremy.backends.fida_backends import FidaIdeal
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        common = {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0, 'TE': 35,
                  'Nucleus': '1H', 'Center Freq': 127.732, 'Metabolites': ['Glu'],
                  'Sequence': 'PRESS', 'Linewidth': 1.0, 'Lineshape': 'Lorentzian'}
        b = VespaBackend()
        split = b.run_simulation({**common, 'Tau 1': 11.0, 'Tau 2': 24.0})['Glu']
        sym = b.run_simulation(dict(common))['Glu']
        fa = FidaIdeal().run_simulation({**common, 'TE2': 24.0})['Glu']
        spec = [np.abs(np.fft.fftshift(np.fft.fft(x))) for x in (split, sym, fa)]
        r_split = np.corrcoef(spec[0], spec[2])[0, 1]
        r_sym = np.corrcoef(spec[1], spec[2])[0, 1]
        assert r_split > 0.99 and r_sym < r_split - 0.02, (r_split, r_sym)

    def test_press_shaped_matches_ideal_on_resonance(self, project_root_dir):
        """A good refocusing pulse on resonance reproduces the ideal PRESS
        singlets (same ppm, amplitude within a few %)."""
        import numpy as np
        from basisremy.core import pygamma_manager
        if pygamma_manager.preferred_runtime() == 'env' \
                and not pygamma_manager.is_available():
            pytest.skip("no PyGAMMA runtime available")
        pulse = os.path.join(project_root_dir, 'externals', 'fidA',
                             'rfPulseTools', 'rfPulses', 'sampleRefocPulse.pta')
        if not os.path.exists(pulse):
            pytest.skip("sampleRefocPulse.pta not available")
        br = BasisREMY()
        br.set_backend('Vespa')
        common = {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0,
                  'TE': 35, 'Nucleus': '1H', 'Center Freq': 127.732,
                  'Metabolites': ['NAA', 'Cr']}
        ideal = br.backend.run_simulation({**common, 'Sequence': 'PRESS'})
        shaped = br.backend.run_simulation({**common, 'Sequence': 'PRESS shaped',
                                            'Path to Pulse': pulse, 'RefTp': 5.0})
        assert not br.backend.last_failures
        ppm = np.linspace(-1000, 1000, 2048) / 127.732 + 4.65
        for metab, expected in (('NAA', 2.01), ('Cr', 3.03)):
            si = np.abs(np.fft.fftshift(np.fft.fft(ideal[metab])))
            ss = np.abs(np.fft.fftshift(np.fft.fft(shaped[metab])))
            assert abs(ppm[np.argmax(ss)] - expected) < 0.05
            sel = np.abs(ppm - expected) < 0.1
            ratio = ss[sel].max() / si[sel].max()
            assert 0.85 < ratio < 1.05, f"{metab} shaped/ideal = {ratio:.3f}"


def test_docker_serves_vespa_without_uv(monkeypatch, tmp_path):
    """A pip install without uv and no side-env yet: Vespa failed ('needs the uv tool') even
    with Docker running, which runs PyGAMMA too."""
    from basisremy.core import pygamma_manager as pm
    monkeypatch.delenv('BASISREMY_PYGAMMA_RUNTIME', raising=False)
    monkeypatch.setattr(pm, 'env_dir', lambda: tmp_path / 'pygamma-env')
    monkeypatch.setattr(pm, '_python_key', lambda: 'cpython-3.9')
    monkeypatch.setattr(pm.shutil, 'which', lambda name: None)
    monkeypatch.setattr(pm, 'docker_available', lambda: True)
    assert pm.preferred_runtime() == 'docker'
    monkeypatch.setattr(pm, 'docker_available', lambda: False)
    assert pm.preferred_runtime() == 'env'          # no Docker: the env path says what is missing
