####################################################################################################
#                                      test_mrscloud.py                                            #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 24/04/26                                                                                #
#                                                                                                  #
# Purpose: Test MRSCloudBackend (rewritten 24/04/26 to drive the real MRSCloud workflow            #
#          through `adapters/backends/mrscloud_run_metab.m` instead of FID-A's                     #
#          `sim_lcmrawbasis`).                                                                     #
#                                                                                                  #
#          Tests are split into:                                                                   #
#            - Pure-Python checks (always run): metabolite list, REMY parsing, params              #
#              structure, no-Output-Path leakage.                                                  #
#            - Live Octave checks (skipped if no Octave / Docker available):                       #
#              one parametrize per (sequence × localization) combo. These require                  #
#              a working MRSCloud + FID-A install.                                                 #
#                                                                                                  #
#          TODO: get vendor-specific testing data for HERMES / HERCULES / MEGA-sLASER and          #
#          extend the integration suite to cover them with real REMY-extracted parameters.         #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import sys
import tempfile

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))

from basisremy.core.basisremy import BasisREMY
from basisremy.backends.mrscloud_backend import MRSCloudBackend


# ----------------------------------------------------------------- helpers
def _octave_available() -> bool:
    """True if either a Docker-based Octave or a local oct2py-compatible Octave works."""
    try:
        from basisremy.core.octave_manager import OctaveManager
        m = OctaveManager()
        if m.check_docker_availability():
            return True
        # Local Octave is only usable when oct2py is also installed
        if m.check_local_octave_availability():
            try:
                import oct2py  # noqa: F401
                return True
            except ImportError:
                return False
        return False
    except Exception:
        return False


_OCTAVE = pytest.mark.skipif(
    not _octave_available(),
    reason="Octave (local or Docker) not available — skipping live MRSCloud simulations.",
)


# =================================================================== pure
class TestMRSCloudParameters:
    """Pure-Python checks that never require Octave."""

    @pytest.fixture
    def backend(self):
        return MRSCloudBackend()

    def test_initialization(self, backend):
        assert backend.name == 'MRSCloud'
        assert backend.requires_octave is True
        assert backend.octave is None  # lazy

    def test_in_basisremy_registry(self):
        br = BasisREMY()
        assert 'MRSCloud' in br.available_backends

    # ---- export-related leakage --------------------------------------
    def test_no_output_path_in_params(self, backend):
        """Output Path / Format / Make .raw / Add Ref. must NOT be exposed any more."""
        for forbidden in ('Output Path', 'Output Format', 'Make .raw', 'Add Ref.'):
            assert forbidden not in backend.mandatory_params, \
                f"{forbidden!r} leaked back into mandatory_params"
            assert forbidden not in backend.dropdown, \
                f"{forbidden!r} leaked back into dropdown"
            assert forbidden not in backend.optional_params, \
                f"{forbidden!r} leaked back into optional_params"

    # ---- mandatory params --------------------------------------------
    # NOTE: Center Freq, Linewidth, TE2 are not exposed — MRSCloud derives /
    # hard-codes them (see externals/mrscloud/functions/load_parameters.m).
    # Bfield is the acquisition's field strength, uniform with the other
    # backends; the adapter applies it on top of MRSCloud's per-vendor value.
    # Editing fields (Edit On / Off / Tp) are spliced in by
    # get_params_for_mode() for MEGA only, so they are NOT in the default
    # mandatory_params either.
    @pytest.mark.parametrize("key", [
        'System', 'Sequence', 'Localization', 'Bfield',
        'Samples', 'Bandwidth', 'TE',
        'Spatial Points', 'Metabolites',
    ])
    def test_mandatory_keys_present(self, backend, key):
        assert key in backend.mandatory_params

    @pytest.mark.parametrize("forbidden_key", [
        'Center Freq', 'Linewidth', 'TE2', 'Field Strength', 'Edit Target',
    ])
    def test_removed_keys_absent(self, backend, forbidden_key):
        """These were dropped in the 24/04/26 refactor — make sure they don't sneak back."""
        assert forbidden_key not in backend.mandatory_params, \
            f"{forbidden_key!r} is no longer used by MRSCloud and must not be in mandatory_params"

    # ---- dropdowns ----------------------------------------------------
    def test_dropdown_options(self, backend):
        assert 'Philips' in backend.dropdown['System']
        assert 'GE' in backend.dropdown['System']
        assert set(backend.dropdown['Sequence']) >= {'UnEdited', 'MEGA', 'HERMES', 'HERCULES'}
        assert set(backend.dropdown['Localization']) >= {'PRESS', 'sLASER', 'STEAM_7T'}
        assert 'Field Strength' not in backend.dropdown

    # ---- metabolite library ------------------------------------------
    def test_metabolites_match_mrscloud_readme(self, backend):
        """Default list must include every common metabolite from MRSCloud's README."""
        common_healthy = {
            'Asc','Asp','Cr','GABA','GPC','GSH','Gln','Glu','Gly',
            'Lac','mI','NAA','NAAG','PCh','PCr','PE','sI','Tau',
        }
        for m in common_healthy:
            assert m in backend.metabs, f"missing common-brain metabolite {m!r}"
        # Specific-interest list must also be available (off by default is OK)
        for m in ['Ala','Cit','Tyros','Phenyl','bHB','bHG','EtOH']:
            assert m in backend.metabs, f"missing specific-interest metabolite {m!r}"

    def test_default_selection_nonempty(self, backend):
        defaults = [k for k, v in backend.metabs.items() if v]
        assert len(defaults) > 10
        for must_have in ('NAA', 'Cr', 'Glu', 'GABA'):
            assert must_have in defaults

    # ---- REMY parsing -------------------------------------------------
    def test_parse_remy_basic(self, backend):
        remy = {
            'NumberOfDatapoints': 4096,
            'SpectralWidth':      4000,
            'B0':                 3.0,
            'TE':                 35,
            'Protocol':           'PRESS_35',
            'Manufacturer':       'Philips',
        }
        m, _o = backend.parseREMY(remy)
        assert m['Samples']        == 4096
        assert m['Bandwidth']      == 4000
        assert m['TE']             == 35
        assert m['Sequence']       == 'UnEdited'
        assert m['Localization']   == 'PRESS'
        assert m['System']         == 'Philips'
        assert m['Bfield']         == 3.0
        # Center Freq is not emitted — MRSCloud derives it from Bfield.
        assert 'Center Freq' not in m

    def test_dual_lobe_pulses_only_near_3t(self, backend):
        """HERMES / HERCULES with MRSCloud's own (3 T) dual-lobe pulses is refused elsewhere."""
        backend._check_dual_lobe_field('HERMES', 2.89, False)
        backend._check_dual_lobe_field('HERMES', 7.0, True)       # a design builds its own
        backend._check_dual_lobe_field('MEGA', 7.0, False)        # single-lobe: re-centred
        with pytest.raises(ValueError, match='3 T'):
            backend._check_dual_lobe_field('HERCULES', 7.0, False)

    def test_parse_remy_without_b0_stays_blank(self, backend):
        m, _o = backend.parseREMY({'NumberOfDatapoints': 2048, 'TE': 35})
        assert m['Bfield'] is None

    @pytest.mark.parametrize("protocol,seq,loc", [
        ('PRESS_35',          'UnEdited', 'PRESS'),
        ('STEAM_7T_11ms',     'UnEdited', 'STEAM_7T'),
        ('semi_LASER_TE30',   'UnEdited', 'sLASER'),
        ('MEGA_PRESS_GABA',   'MEGA',     'PRESS'),
        ('HERMES_GABA_GSH',   'HERMES',   None),          # names no localisation: user picks
        ('HERCULES_TE80',     'HERCULES', None),
        ('HERC_ACC (HERCULES)', 'HERCULES', None),
        ('gaba (MEGA-PRESS)', 'MEGA',     'PRESS'),
        ('svs_edit_GABA',     'MEGA',     'PRESS'),         # Siemens product MEGA-PRESS
        ('unedited (Spin Echo)', 'UnEdited', None),
        ('mega_sLASER_GABA',  'MEGA',     'sLASER'),
        ('LASER_TE72',        None,       None),          # plain LASER: not an MRSCloud sequence
        ('mega_steam',        None,       'STEAM_7T'),    # no edited STEAM
        ('unsuppressed_ref',  None,       None),          # 'suppressed' names no PRESS
    ])
    def test_parse_protocol_table(self, backend, protocol, seq, loc):
        assert backend.parseProtocol(protocol)     == seq
        assert backend.parseLocalization(protocol) == loc

    @pytest.mark.parametrize("seq,expected", [
        ('PRESS', 'UnEdited'), ('sLASER', 'UnEdited'), ('STEAM', 'UnEdited'),
        ('MEGA-PRESS', 'MEGA'), ('HERMES', 'HERMES'),
        ('Spin Echo', None), ('LASER', None), ('SPECIAL', None), ('MEGA-SPECIAL', None),
        ('ISIS', None), ('Pulse-acquire', None),
    ])
    def test_map_sequence_in_leaves_what_it_cannot_run_blank(self, backend, seq, expected):
        assert backend.map_sequence_in(seq) == expected

    @pytest.mark.parametrize("vendor_in,expected", [
        ('Philips Achieva',     'Philips'),
        ('SIEMENS',             'Siemens'),
        ('Universal_Philips',   'Universal_Philips'),
        ('Universal_Siemens',   'Universal_Siemens'),
        ('GE Healthcare',       'GE'),
        ('Bruker',              None),   # unsupported
    ])
    def test_parse_system(self, backend, vendor_in, expected):
        assert backend.parseSystem(vendor_in) == expected

    @pytest.mark.parametrize("b0,expected", [
        (1.5,  '1.5T'),
        (2.89, '3T'),
        (3.0,  '3T'),
        (7.0,  '3T'),   # the 7 T field is applied by the adapter, not a preset
    ])
    def test_parameter_set_for_b0(self, b0, expected):
        assert MRSCloudBackend._parameter_set(b0) == expected

    def test_missing_inputs_raise(self, backend):
        base = {'System': 'Philips', 'Sequence': 'UnEdited',
                'Localization': 'PRESS', 'Bfield': 3.0, 'Samples': 2048,
                'Bandwidth': 2000, 'TE': 35, 'Metabolites': ['NAA']}
        backend.octave = object()          # never reached: validation first
        backend.setup_octave_paths = lambda: None
        for missing in ('Bfield', 'TE', 'Sequence', 'Localization'):
            with pytest.raises(ValueError, match=missing):
                backend.run_simulation({**base, missing: None})
        # STEAM_7T is unfinished in the public MRSCloud (no mixing time,
        # tm used as a flip angle) — refused with the reason, never run
        with pytest.raises(ValueError, match='STEAM_7T'):
            backend.run_simulation({**base, 'Localization': 'STEAM_7T'})

    # ---- workdir behaviour -------------------------------------------
    def test_workdir_lazy(self, backend):
        assert backend._workdir is None
        wd = backend.ensure_workdir()
        assert os.path.isdir(wd)
        assert backend.ensure_workdir() == wd
        backend.cleanup_workdir()
        assert backend._workdir is None


# ============================================================ live Octave
@pytest.mark.slow
@_OCTAVE
class TestMRSCloudLive:
    """Per-(sequence, localization) live runs against real MRSCloud Octave code.

    These need:
      - Octave (Docker or local) installed.
      - externals/mrscloud submodule populated.
      - externals/mrscloud/functions/FID-A populated.

    NB: MRSCloud's README states "Product sequence and rf waveform are not
    shared in the GitHub repo." That means the *only* combo with fully-bundled
    pulses is `Universal_Philips + PRESS + UnEdited` (uses
    `pulses_universal/univ_eddenrefo.pta`). All other vendor / localization
    combinations are marked `xfail` with a TODO until the user installs the
    matching pulse waveform locally (see `MRSCloudBackend.required_pulse_files`).
    """

    @pytest.fixture(scope="class")
    def backend(self):
        return MRSCloudBackend()

    _COMMON = {
        'System':         'Universal_Philips',   # only fully-bundled vendor
        'Bfield':         2.89,                  # not MRSCloud's 3 T: exercises the B0 override
        'Samples':        2048,
        'Bandwidth':      2000,
        'TE':             35,
        'Spatial Points': 41,        # use the cheaper grid in tests
        'Metabolites':    ['NAA'],
    }

    _TE = {'MEGA': 68, 'HERMES': 80, 'HERCULES': 80}   # MRSCloud's own timings

    def test_hermes_design_plays_its_editing_duration(self, tmp_path):
        """MRSCloud's loader fixes HERMES / HERCULES editing pulses at 20 ms: a design's own
        duration was ignored and its waveform stretched to 20 ms. Sub-spectrum A (single-lobe,
        the same waveform file at either duration) must change with the duration: Lac's 4.10 ppm
        protons sit ~59 Hz from the 4.56 ppm target, where 15 and 20 ms pulses differ."""
        from basisremy.core import sequence_design as sd
        sheet = {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0}
        out = {}
        for tp in (15.0, 20.0):
            br = BasisREMY()
            d = sd.recommend('HERMES', 80.0, sheet)
            d.pulses['edit']['dur'] = tp
            path = sd.write_seq(d, str(tmp_path / f'h{tp:g}.seq'))
            assert sd.apply(br, sd.read_design(path), path, 'MRSCloud').status == 'ok'
            b = br.backend
            out[tp] = b.run_simulation({**b.optional_params, **b.mandatory_params,
                                        'System': 'Siemens', 'Bfield': 3.0, 'Samples': 2048,
                                        'Bandwidth': 2000, 'TE': 80, 'Spatial Points': 5,
                                        'Metabolites': ['Lac']})
        a = [k for k in out[15.0] if k.endswith('(A)')]
        assert a, list(out[15.0])
        assert not np.allclose(out[15.0][a[0]], out[20.0][a[0]], rtol=1e-3, atol=1e-6)

    def test_matches_mrscloud_as_published(self, backend):
        """A basis function must be what MRSCloud's own runner and basis builder make (its
        simMRS.json carrier, 3.0 ppm; its defaults Cr, NAA, H2O, CrCH2 in every set; the set
        divided by its largest point), moved to BasisREMY's 4.65 ppm frame. It simulated at 4.65
        ppm and returned the simulator's level (21 Dec 2026)."""
        if backend.octave is None:
            backend.initialize_octave(prefer_docker=True)
        work = os.path.relpath(backend.ensure_workdir())
        backend._stage_pulse_shims(work)     # the excitation file it loads (unused in PRESS)
        backend.setup_octave_paths()
        backend.octave.addpath(os.path.relpath(os.path.dirname(__file__)))
        ref_dir = tempfile.mkdtemp(prefix='published_', dir=work)
        re, im, sw, hz_per_ppm, centre = backend.octave.feval(
            'mrscloud_published', 'Lac', 'Universal_Philips', 35.0, 9.0, os.path.relpath(ref_dir),
            nout=5)
        published = np.ravel(re) + 1j * np.ravel(im)
        ours = backend.run_simulation({
            **self._COMMON, 'Bfield': 3.0, 'Samples': 8192, 'Bandwidth': 4000,   # MRSCloud's own
            'Spatial Points': 9, 'Sequence': 'UnEdited', 'Localization': 'PRESS',
            'Metabolites': ['Lac']})
        assert set(ours) == {'Lac'}                    # its defaults set the level, not the output
        t = np.arange(ours['Lac'].size) / float(sw)
        back = ours['Lac'] * np.exp(2j * np.pi * (4.65 - float(centre)) * float(hz_per_ppm) * t)
        assert np.linalg.norm(published) > 0
        assert np.linalg.norm(back - published) / np.linalg.norm(published) < 1e-9

    @pytest.mark.parametrize("sequence,localization", [
        # runnable from the public MRSCloud repo (bundled universal waveforms)
        ('UnEdited', 'PRESS'),
        ('MEGA',     'PRESS'),
        ('HERMES',   'PRESS'),
        # need vendor-confidential waveforms (GOIA-WURST, HERCULES dual-lobe
        # pulses) — the pre-flight skips unless the user supplied them
        ('UnEdited', 'sLASER'),
        ('MEGA',     'sLASER'),
        ('HERCULES', 'PRESS'),
    ])
    def test_run_one_metab(self, backend, sequence, localization):
        # Pre-flight: skip cleanly if MRSCloud needs a pulse file that isn't bundled.
        missing = backend.missing_pulse_files(self._COMMON['System'], sequence, localization)
        if missing:
            pytest.skip(f"MRSCloud pulse files not available locally: {missing}")

        params = {**self._COMMON,
                  'Sequence': sequence,
                  'Localization': localization,
                  'TE': self._TE.get(sequence, self._COMMON['TE'])}
        result = backend.run_simulation(params)
        assert isinstance(result, dict)
        if sequence == 'MEGA':
            # ON / OFF / DIFF like the FID-A edited backends
            assert {'NAA (ON)', 'NAA (OFF)', 'NAA (DIFF)'} <= set(result)
            assert np.allclose(result['NAA (DIFF)'],
                               result['NAA (ON)'] - result['NAA (OFF)'])
            fid = result['NAA (OFF)']   # the 1.9 ppm ON pulse acts on the 2.01 singlet
        elif sequence in ('HERMES', 'HERCULES'):
            # Hadamard schemes: the four sub-experiments, their sum and the
            # GABA (DIFF1) / GSH (DIFF2) difference spectra
            assert ({f'NAA ({t})' for t in 'ABCD'}
                    | {'NAA (SUM)', 'NAA (DIFF1)', 'NAA (DIFF2)'}) <= set(result)
            assert np.allclose(result['NAA (SUM)'],
                               sum(result[f'NAA ({t})'] for t in 'ABCD'))
            # a sub-experiment whose pulse stays clear of 2.01 ppm
            fid = result['NAA (D)'] if sequence == 'HERMES' else result['NAA (A)']
        else:
            assert 'NAA' in result
            fid = result['NAA']
        assert isinstance(fid, np.ndarray)
        assert fid.dtype.kind == 'c'
        assert fid.size > 0
        assert np.max(np.abs(fid)) > 0, "FID is identically zero"
        # NAA's singlet must land at 2.01 ppm on the 4.65-centred axis the
        # GUI plots — guards the rotating-frame convention and the B0
        # override (the run is at 2.89 T, not MRSCloud's hard-coded 3 T)
        cf_mhz = 42.577 * self._COMMON['Bfield']
        bw = self._COMMON['Bandwidth']
        ppm = np.linspace(-bw / 2, bw / 2, fid.size) / cf_mhz + 4.65
        peak = ppm[np.argmax(np.abs(np.fft.fftshift(np.fft.fft(fid))))]
        assert abs(peak - 2.01) < 0.05, f"NAA peak at {peak:.2f} ppm"

    def test_run_multiple_metabs(self, backend):
        # Only run the fully-bundled combo here.
        missing = backend.missing_pulse_files('Universal_Philips', 'UnEdited', 'PRESS')
        if missing:
            pytest.skip(f"MRSCloud pulse files not available locally: {missing}")

        params = {**self._COMMON,
                  'Sequence': 'UnEdited',
                  'Localization': 'PRESS',
                  'Metabolites': ['NAA', 'Cr', 'Glu']}
        result = backend.run_simulation(params)
        assert set(result.keys()) >= {'NAA', 'Cr', 'Glu'}
        for m in ('NAA', 'Cr', 'Glu'):
            assert np.max(np.abs(result[m])) > 0


# ============================================================ integration
@_OCTAVE
@pytest.mark.skipif(
    not os.path.exists('./example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SPAR'),
    reason="Example data not available",
)
@pytest.mark.slow
class TestMRSCloudIntegration:
    """End-to-end: REMY-extracted params → MRSCloud simulation → exporter."""

    def test_full_press(self, tmp_path):
        br = BasisREMY()
        params = br.runREMY(
            import_fpath='./example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SPAR'
        )
        br.set_backend('MRSCloud')
        m, _o = br.backend.parseREMY(params)

        # Force the only vendor preset whose pulses ship with the MRSCloud repo
        # (per README: "Product sequence and rf waveform are not shared").
        sim_params = {
            **br.backend.mandatory_params,
            **{k: v for k, v in m.items() if v is not None},
            'System':         'Universal_Philips',
            'Localization':   'PRESS',
            'Sequence':       'UnEdited',
            'Spatial Points': 41,
            'Metabolites':    ['NAA', 'Cr'],
        }

        missing = br.backend.missing_pulse_files(
            sim_params['System'], sim_params['Sequence'], sim_params['Localization'])
        if missing:
            pytest.skip(f"MRSCloud pulse files not available locally: {missing}")

        result = br.backend.run_simulation(sim_params)
        assert {'NAA', 'Cr'}.issubset(result)
        for k in ('NAA', 'Cr'):
            assert np.max(np.abs(result[k])) > 0

        # Round-trip through the unified exporter
        from basisremy.core.exporters import export
        out = export(result, str(tmp_path / 'mrscloud.basis'),
                     'lcmodel_basis', sim_params)
        assert os.path.exists(out)


if __name__ == '__main__':
    pytest.main([__file__, '-v'])




def test_design_stand_ins_do_not_serve_a_later_run(tmp_path):
    """A design run stages its pulses under MRSCloud's vendor file names in the work folder; a
    later run without the design took them for the vendor's (Octave finds them on its path)."""
    from basisremy.core.pulse_library import make_standard
    b = MRSCloudBackend()
    edit = make_standard('sincgauss-edit-20ms').to_pta(str(tmp_path / 'edit.pta'))
    work = tmp_path / 'work'
    work.mkdir()
    b._stage_design_placeholders(str(work), 'Siemens', 'HERCULES', 'PRESS', {'edit_file': edit})
    staged = sorted(os.listdir(work))
    if not staged:
        pytest.skip('the MRSCloud checkout holds these waveforms')
    b._drop_design_placeholders()
    assert os.listdir(work) == []


@pytest.mark.parametrize("seq,loc,te,says", [
    ('MEGA', 'sLASER', 68, "fixed 80 ms timing; simulating at TE = 80 ms, not your 68 ms"),
    ('HERMES', 'sLASER', 68, "fixed 80 ms timing; simulating at TE = 80 ms, not your 68 ms"),
    ('HERMES', 'PRESS', 68, "simulating at your TE = 68 ms"),
    ('MEGA', 'sLASER', 80, None),
])
def test_te_note_says_what_mrscloud_simulates(monkeypatch, capsys, seq, loc, te, says):
    """MRSCloud's edited sLASER steps through fixed 80 ms timing whatever the TE: the note said
    the run was at the user's TE there (21 Dec 2026)."""
    from types import SimpleNamespace
    b = MRSCloudBackend()
    b.octave = SimpleNamespace(feval=lambda *a, **k: 1.0)
    monkeypatch.setattr(b, 'setup_octave_paths', lambda *a, **k: None)
    monkeypatch.setattr(b, '_stage_pulse_shims', lambda *a, **k: None)
    monkeypatch.setattr(b, '_stage_user_pulse', lambda *a, **k: None)
    monkeypatch.setattr(b, 'simulate_in_parallel',
                        lambda metabs, *a, **k: {m: {m: np.ones(4)} for m in metabs})
    b.run_simulation({**b.optional_params, **b.mandatory_params, 'System': 'Siemens',
                      'Sequence': seq, 'Localization': loc, 'TE': te, 'Bfield': 3.0,
                      'Samples': 2048, 'Bandwidth': 2000, 'Metabolites': ['NAA']})
    out = capsys.readouterr().out
    if says:
        assert says in out
    else:
        assert 'Note:' not in out


def test_set_is_scaled_as_mrscloud_builds_it(monkeypatch):
    """MRSCloud's runner always simulates Cr, NAA, H2O and CrCH2 and its basis builder divides the
    set by its largest point: the backend simulates them too (not returned unless selected) and
    divides by what MRSCloud's builder computes; a failed default leaves the level unknown."""
    from types import SimpleNamespace
    b = MRSCloudBackend()
    calls = []
    b.octave = SimpleNamespace(feval=lambda name, *a, **k: calls.append((name, a)) or 4.0)
    monkeypatch.setattr(b, 'setup_octave_paths', lambda *a, **k: None)
    monkeypatch.setattr(b, '_stage_pulse_shims', lambda *a, **k: None)
    monkeypatch.setattr(b, '_stage_user_pulse', lambda *a, **k: None)
    ran = []
    monkeypatch.setattr(b, 'simulate_in_parallel', lambda metabs, *a, **k: ran.extend(metabs) or
                        {m: {m: np.full(4, 8.0)} for m in metabs})
    params = {**b.optional_params, **b.mandatory_params, 'System': 'Siemens', 'Sequence': 'UnEdited',
              'Localization': 'PRESS', 'TE': 35, 'Bfield': 3.0, 'Samples': 2048,
              'Bandwidth': 2000, 'Metabolites': ['Lac', 'NAA']}
    out = b.run_simulation(params)
    assert sorted(ran) == ['Cr', 'CrCH2', 'H2O', 'Lac', 'NAA']
    assert set(out) == {'Lac', 'NAA'} and np.allclose(out['Lac'], 2.0)
    assert calls[-1][0] == 'mrscloud_basis_scale' and calls[-1][1][1:] == ('UnEdited', 35.0,
                                                                           'PRESS', b._mrscloud_vendor('Siemens'))
    monkeypatch.setattr(b, 'simulate_in_parallel', lambda metabs, *a, **k:
                        {m: ({} if m == 'H2O' else {m: np.ones(4)}) for m in metabs})
    with pytest.raises(RuntimeError, match='H2O'):
        b.run_simulation(params)
