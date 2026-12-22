####################################################################################################
#                                      test_fslmrs.py                                              #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 18/02/26                                                                                #
#                                                                                                  #
# Purpose: Test FSL-MRS backend for basis set simulation.                                          #
#                                                                                                  #
####################################################################################################


#*************#
#   imports   #
#*************#
import sys, os
import pytest
import numpy as np
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))

from basisremy.core.basisremy import BasisREMY


class TestFSLMRSBackend:
    """Test suite for FSL-MRS backend"""

    @pytest.fixture
    def basisremy(self):
        """Initialize BasisREMY with FSL-MRS backend"""
        br = BasisREMY()
        br.set_backend('FSL-MRS')
        return br

    # ------------------------------------------------------------------
    #  Initialization
    # ------------------------------------------------------------------
    def test_backend_initialization(self, basisremy):
        """Test that FSL-MRS backend initializes correctly"""
        assert basisremy.backend.name == 'FSL-MRS'
        assert basisremy.backend.requires_octave == False
        assert 'PRESS' in basisremy.backend.supported_sequences
        assert 'STEAM' in basisremy.backend.supported_sequences
        assert 'sLASER' in basisremy.backend.supported_sequences
        assert 'Custom' in basisremy.backend.supported_sequences

    def test_backend_in_available_list(self):
        """Test that FSL-MRS backend is available"""
        br = BasisREMY()
        assert 'FSL-MRS' in br.available_backends

    # ------------------------------------------------------------------
    #  Mode system
    # ------------------------------------------------------------------
    def test_modes(self, basisremy):
        """Test mode system"""
        b = basisremy.backend
        assert b.modes == ['Simple', 'Template', 'Custom']
        assert b.current_mode == 'Simple'

    def test_mode_switching(self, basisremy):
        """Test switching modes changes displayed parameters"""
        b = basisremy.backend

        b.set_mode('Simple')
        p = b.get_params_for_mode()
        assert 'Sequence' in p
        assert 'TE' in p
        assert 'Bfield' in p
        assert 'Custom Sequence' not in p

        b.set_mode('Template')
        p = b.get_params_for_mode()
        assert 'Template File' in p
        assert 'Sequence' not in p
        assert 'TE' not in p

        b.set_mode('Custom')
        p = b.get_params_for_mode()
        assert 'Custom Sequence' in p
        assert 'Sequence' not in p

    def test_invalid_mode(self, basisremy):
        """Test that invalid modes are rejected"""
        with pytest.raises(ValueError):
            basisremy.backend.set_mode('InvalidMode')

    # ------------------------------------------------------------------
    #  REMY parsing
    # ------------------------------------------------------------------
    def test_parse_remy_basic(self, basisremy):
        """Test basic REMY parameter parsing"""
        remy_params = {
            'NumberOfDatapoints': 2048,
            'SpectralWidth': 2000,
            'B0': 3.0,
            'TE': 35,
            'Nucleus': '1H',
            'Protocol': 'PRESS',
        }
        parsed, opt = basisremy.backend.parseREMY(remy_params)
        assert parsed['Samples'] == 2048
        assert parsed['Bandwidth'] == 2000
        assert parsed['Bfield'] == 3.0
        assert parsed['TE'] == 35
        assert parsed['Sequence'] == 'PRESS'

    def test_parse_remy_calculates_center_freq(self, basisremy):
        """Test center frequency calculation from B0"""
        parsed, _ = basisremy.backend.parseREMY({'B0': 3.0, 'TE': 35})
        assert abs(parsed['Center Freq'] - 42.577 * 3.0) < 0.01

    def test_parse_remy_keeps_blank_required_values(self, basisremy):
        """Blank REMY values mean the user must supply the missing parameter."""
        parsed, _ = basisremy.backend.parseREMY({
            'NumberOfDatapoints': '',
            'SpectralWidth': '',
            'B0': '',
            'TE': '',
            'Nucleus': '',
            'Center Freq': '',
            'Protocol': '',
        })

        assert parsed['Samples'] == ''
        assert parsed['Bandwidth'] == ''
        assert parsed['Bfield'] == ''
        assert parsed['TE'] == ''
        assert parsed['Nucleus'] == ''
        assert parsed['Center Freq'] == ''

    def test_parse_protocol(self, basisremy):
        """Test protocol string parsing"""
        b = basisremy.backend
        assert b.parseProtocol('PRESS_35ms') == 'PRESS'
        assert b.parseProtocol('steam') == 'STEAM'
        assert b.parseProtocol('sLASER_test') == 'sLASER'
        assert b.parseProtocol('MEGA_PRESS') == 'MEGA-PRESS'
        assert b.parseProtocol('MEGA_sLASER') == 'MEGA-sLASER'
        assert b.parseProtocol('HERMES') == 'HERMES'
        assert b.parseProtocol('HERCULES') == 'HERCULES'
        assert b.parseProtocol('unknown') is None
        # a different sequence is not substituted: these stay blank
        assert b.parseProtocol('csi_se_30 (Spin Echo)') is None      # a spin echo is not PRESS
        assert b.parseProtocol('hermes_slaser') is None              # HERMES here is PRESS-timed
        assert b.parseProtocol('mega_steam') is None
        assert b.parseProtocol('unsuppressed_water_ref') is None

    def test_gating_params_are_rendered(self, basisremy):
        """Required FSL-MRS fields should be editable in each mode."""
        for mode in basisremy.backend.modes:
            params = basisremy.backend.get_params_for_mode(mode)
            assert 'Nucleus' in params
            assert 'Center Freq' in params

    # ------------------------------------------------------------------
    #  denmatsim import
    # ------------------------------------------------------------------
    def test_denmatsim_importable(self):
        """Test that the vendored denmatsim can be imported"""
        from basisremy.vendor.fsl_denmatsim import simseq, utils as simutils  # noqa: F401
        spins = simutils.readBuiltInSpins()
        assert len(spins) > 20  # should have 30+ metabolites

    # ------------------------------------------------------------------
    #  Sequence JSON generation
    # ------------------------------------------------------------------
    @pytest.mark.parametrize("params", [
        {'Sequence': None}, {'Sequence': 'SPECIAL'},     # no such ideal sequence
        {'Sequence': 'STEAM'},                           # STEAM without TM
    ])
    def test_no_sequence_is_made_up(self, basisremy, params):
        """An unknown sequence or a missing TM raises instead of simulating something else."""
        with pytest.raises(ValueError):
            basisremy.backend._generate_sequence_json(
                {'TE': 35, 'Bandwidth': 2000, 'Samples': 2048, 'Bfield': 3.0, **params})

    @pytest.mark.parametrize("seq_name", [
        'PRESS', 'STEAM', 'sLASER', 'LASER',
        'MEGA-PRESS', 'HERMES', 'HERCULES', 'MEGA-sLASER',
    ])
    def test_generate_sequence_json(self, basisremy, seq_name):
        """Test that sequence JSONs are structurally valid for denmatsim"""
        params = {
            'Sequence': seq_name, 'TE': 35, 'Bandwidth': 2000,
            'Samples': 2048, 'Bfield': 3.0, 'TM': 10,
        }
        edited = seq_name in basisremy.backend._edited_sequences
        if edited:
            params['TE'] = 68   # a 14 ms editing pulse does not fit a 35 ms TE
        seq = basisremy.backend._generate_sequence_json(
            params, (1.9,) if edited else None)

        assert seq['B0'] == 3.0
        assert seq['Rx_SW'] == 2000
        assert seq['Rx_Points'] == 2048
        assert 'RF' in seq

        n_rf = len(seq['RF'])
        assert len(seq['delays']) == n_rf, \
            f"delays has {len(seq['delays'])} entries but there are {n_rf} RF pulses"
        assert len(seq['rephaseAreas']) == n_rf, \
            f"rephaseAreas has {len(seq['rephaseAreas'])} entries but there are {n_rf} RF pulses"
        assert len(seq['CoherenceFilter']) == n_rf, \
            f"CoherenceFilter has {len(seq['CoherenceFilter'])} entries but there are {n_rf} RF pulses"

    def test_editing_pulse_is_a_modulated_gaussian_180(self):
        """The editing pulse carries its frequency in the waveform phase and
        integrates to a 180 (0.5 cycles of gamma*B1)."""
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        rf = FSLMRSBackend._editing_pulse((1.9,), 14.0, 3.0, 4.65, n=400)
        amp, phase = np.array(rf['amp']), np.array(rf['phase'])
        assert rf['time'] == pytest.approx(0.014)
        assert rf['frequencyOffset'] == 0
        assert amp.sum() * rf['time'] / 400 == pytest.approx(0.5, rel=1e-6)
        assert amp[0] / amp.max() == pytest.approx(0.01, rel=0.05)
        slope_hz = np.diff(np.unwrap(phase)).mean() / (2 * np.pi * rf['time'] / 400)
        assert slope_hz == pytest.approx((1.9 - 4.65) * 3.0 * 42.577, rel=1e-3)

    def test_dual_lobe_pulse_has_both_frequencies(self):
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        rf = FSLMRSBackend._editing_pulse((4.56, 1.9), 20.0, 3.0, 4.65, n=400)
        wave = np.array(rf['amp']) * np.exp(1j * np.array(rf['phase']))
        n = 4096
        spec = np.abs(np.fft.fftshift(np.fft.fft(wave, n)))
        freqs = np.fft.fftshift(np.fft.fftfreq(n, rf['time'] / 400))
        peaks = freqs[spec > 0.5 * spec.max()]
        for ppm in (4.56, 1.9):
            f = (ppm - 4.65) * 3.0 * 42.577
            assert np.min(np.abs(peaks - f)) < 5.0

    def test_edited_json_keeps_the_order_across_editing_pulses(self, basisremy):
        params = {'Sequence': 'MEGA-PRESS', 'TE': 68, 'Bandwidth': 2000,
                  'Samples': 2048, 'Bfield': 3.0}
        seq = basisremy.backend._generate_sequence_json(params, (1.9,))
        assert seq['CoherenceFilter'] == [-1, 1, 1, -1, -1]
        assert len(seq['RF'][2]['amp']) == 400 and len(seq['RF'][4]['amp']) == 400
        params['Sequence'] = 'MEGA-sLASER'
        seq = basisremy.backend._generate_sequence_json(params, (1.9,))
        assert seq['CoherenceFilter'] == [-1, 1, 1, -1, 1, 1, -1]

    def test_edit_filter_none_as_fsl_mrs_own_sequences(self, basisremy):
        """'Edit Filter' None: no filter after the editing pulses, as WIN's MEGA sequences."""
        params = {'Sequence': 'MEGA-PRESS', 'TE': 68, 'Bandwidth': 2000,
                  'Samples': 2048, 'Bfield': 3.0, 'Edit Filter': 'None'}
        seq = basisremy.backend._generate_sequence_json(params, (1.9,))
        assert seq['CoherenceFilter'] == [-1, 1, None, -1, None]
        params['Sequence'] = 'MEGA-sLASER'
        seq = basisremy.backend._generate_sequence_json(params, (1.9,))
        assert seq['CoherenceFilter'] == [-1, 1, None, -1, 1, None, -1]
        with pytest.raises(ValueError, match='Edit Filter'):
            basisremy.backend._generate_sequence_json({**params, 'Edit Filter': 'off'}, (1.9,))
        b = basisremy.backend
        b.set_mode('Simple')
        b.mandatory_params['Sequence'] = 'MEGA-PRESS'
        assert b.get_params_for_mode()['Edit Filter'] == 'Keep order'
        b.mandatory_params['Sequence'] = 'PRESS'
        assert 'Edit Filter' not in b.get_params_for_mode()

    def test_own_sequences_are_auto_phased_as_fsl_mrs_sim_p(self, basisremy):
        """Rx_Phase 0 and fsl_mrs_sim -p -2, as FSL-MRS's own (WIN) basis sets: the phase lands
        where the fixed -pi/2 was (STEAM, whose pulses now share one phase: +pi/2)."""
        b = basisremy.backend
        wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi                  # noqa: E731
        for seq, want in (('PRESS', -np.pi / 2), ('STEAM', np.pi / 2)):
            p = {'Sequence': seq, 'TE': 30, 'TM': 10, 'Bandwidth': 2000, 'Samples': 2048,
                 'Bfield': 3.0}
            s = b._generate_sequence_json(p)
            assert s['Rx_Phase'] == 0.0
            if seq == 'STEAM':
                assert [rf['phase'][0] for rf in s['RF']] == [0, 0, 0]
            assert wrap(b._autophase(s)['Rx_Phase'] - want) == pytest.approx(0, abs=0.01), seq

    def test_simple_mode_simulates_one_point(self, basisremy):
        """Ideal pulses without gradients: one spatial point gives the result of 512."""
        from basisremy.vendor.fsl_denmatsim import simseq, utils as simutils
        s = basisremy.backend._generate_sequence_json(
            {'Sequence': 'PRESS', 'TE': 30, 'Bandwidth': 2000, 'Samples': 1024, 'Bfield': 3.0})
        assert s['resolution'] == [1, 1, 1]
        glu = simutils.readBuiltInSpins()['sysGlu']
        glu = glu[0] if isinstance(glu, list) else glu
        one = simseq.simseq(glu, s, verbose=False)[0]
        many = simseq.simseq(glu, {**s, 'resolution': [8, 8, 8]}, verbose=False)[0]
        assert np.max(np.abs(one - many)) < 1e-9 * np.max(np.abs(many))

    def test_template_keeps_its_own_linewidth(self, basisremy):
        """Template mode recommends the template's own Rx_LW (example.json: 2 Hz), not 1 Hz; a
        header holds no linewidth, so the sheet's is never marked as the file's."""
        from basisremy.core import sequence_setup as ss
        b = basisremy.backend
        tpl = b.predefined_sequences['STEAM_7T_11ms']['description']
        assert b.template_rx_lw(tpl) == 2
        b.set_mode('Template')
        b.optional_params['Template File'] = tpl
        assert ss.recommended(b, None)['Linewidth'][0] == 2
        b.set_mode('Simple')
        b.mandatory_params['Sequence'] = 'PRESS'
        assert ss.recommended(b, 'PRESS')['Linewidth'][0] == 1.0
        assert 'Linewidth' not in b.parseREMY({'TE': 30, 'B0': 3.0})[1]

    def test_edit_pulse_too_long_for_te_is_refused(self, basisremy):
        params = {'Sequence': 'MEGA-PRESS', 'TE': 20, 'Bandwidth': 2000,
                  'Samples': 2048, 'Bfield': 3.0, 'Edit Tp': 14.0}
        with pytest.raises(ValueError, match='Edit Tp'):
            basisremy.backend._generate_sequence_json(params, (1.9,))

    # ------------------------------------------------------------------
    #  Actual simulations (per sequence)
    # ------------------------------------------------------------------
    @pytest.mark.slow
    @pytest.mark.parametrize("seq_name", [
        'PRESS', 'STEAM', 'sLASER', 'LASER', 'MEGA-PRESS',
    ])
    def test_simulation_produces_signal(self, basisremy, seq_name):
        """Test that simulation produces non-zero FID for each sequence"""
        params = {
            'Sequence': seq_name, 'TE': 68 if seq_name == 'MEGA-PRESS' else 35,
            'Bandwidth': 2000, 'Samples': 2048,
            'Bfield': 3.0, 'Nucleus': '1H', 'Center Freq': 127.7, 'TM': 10,
            'Metabolites': ['NAA'],
        }
        result = basisremy.backend.run_simulation(params)

        assert isinstance(result, dict)
        key = 'NAA (ON)' if seq_name == 'MEGA-PRESS' else 'NAA'
        if seq_name == 'MEGA-PRESS':
            assert set(result) == {'NAA (ON)', 'NAA (OFF)', 'NAA (DIFF)'}
        assert key in result
        assert result[key].shape == (2048,)
        assert np.max(np.abs(result[key])) > 0, "FID should be non-zero"

    @pytest.mark.slow
    def test_simulation_multiple_metabolites(self, basisremy):
        """Test simulation with multiple metabolites"""
        params = {
            'Sequence': 'PRESS', 'TE': 35, 'Bandwidth': 2000, 'Samples': 2048,
            'Bfield': 3.0, 'Nucleus': '1H', 'Center Freq': 127.7,
            'Metabolites': ['NAA', 'Cr', 'Glu'],
        }
        result = basisremy.backend.run_simulation(params)

        assert len(result) == 3
        for metab in ['NAA', 'Cr', 'Glu']:
            assert metab in result
            assert result[metab].shape == (2048,)
            assert np.max(np.abs(result[metab])) > 0

    @pytest.mark.slow
    def test_inverted_multiplets_keep_their_sign(self, basisremy):
        """No per-metabolite phasing: lactate at TE 144 is inverted, NAA is
        upright (both phased by the sequence's receiver phase)."""
        def peak_real(metab, te):
            params = {'Sequence': 'PRESS', 'TE': te, 'Bandwidth': 2000, 'Samples': 1024,
                      'Bfield': 3.0, 'Nucleus': '1H', 'Center Freq': 127.7,
                      'Metabolites': [metab]}
            fid = basisremy.backend.run_simulation(params)[metab]
            spec = np.fft.fftshift(np.fft.fft(fid))
            k = np.argmax(np.abs(spec))
            return spec[k].real / abs(spec[k])
        assert peak_real('NAA', 30) > 0.85
        assert peak_real('Lac', 144) < -0.85

    @pytest.mark.slow
    def test_simulation_writes_intermediate_artefacts(self, basisremy):
        """Backend should allocate an internal workdir; user export is separate."""
        params = {
            'Sequence': 'PRESS', 'TE': 35, 'Bandwidth': 2000, 'Samples': 2048,
            'Bfield': 3.0, 'Nucleus': '1H', 'Center Freq': 127.7,
            'Metabolites': ['NAA'],
        }
        basisremy.backend.run_simulation(params)
        wd = basisremy.backend._workdir
        assert wd is not None and os.path.isdir(wd)
        # The PRESS sequence JSON is written into the internal workdir
        assert os.path.exists(os.path.join(wd, 'PRESS_sequence.json'))

    # ------------------------------------------------------------------
    #  Parameter structure
    # ------------------------------------------------------------------
    def test_mandatory_params(self, basisremy):
        """Test mandatory parameters are defined (export-related ones are NOT)"""
        required = ['Sequence', 'Samples', 'Bandwidth', 'Bfield', 'TE',
                     'Nucleus', 'Center Freq', 'Metabolites']
        for p in required:
            assert p in basisremy.backend.mandatory_params
        for forbidden in ('Output Path', 'Output Format', 'Make .raw', 'Add Ref.'):
            assert forbidden not in basisremy.backend.mandatory_params, \
                f"{forbidden!r} leaked back into mandatory_params"

    def test_metabolite_library(self, basisremy):
        """Test metabolite library is extensive"""
        common = ['NAA', 'Cr', 'Glu', 'Gln', 'Ins', 'GABA', 'GSH', 'Lac']
        for m in common:
            assert m in basisremy.backend.default_metabolites
        assert len(basisremy.backend.default_metabolites) > 30


@pytest.mark.skipif(
    not os.path.exists('./example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SPAR'),
    reason="Example data not available"
)
@pytest.mark.slow
class TestFSLMRSIntegration:
    """Integration tests with real data"""

    def test_full_workflow(self):
        """Test complete workflow: data → REMY → FSL-MRS simulation"""
        br = BasisREMY()
        params = br.runREMY(
            import_fpath='./example_data/BigGABA_P1P_S01/S01_PRESS_35_act.SPAR'
        )
        br.set_backend('FSL-MRS')
        parsed, opt = br.backend.parseREMY(params)

        def value_or_default(key, default):
            value = parsed.get(key, default)
            return default if value in (None, '', 'missing input', 'Select option') else value

        sim_params = {
            'Sequence': parsed.get('Sequence') or 'PRESS',
            'Samples': value_or_default('Samples', 2048),
            'Bandwidth': value_or_default('Bandwidth', 2000),
            'Bfield': value_or_default('Bfield', 3.0),
            'TE': value_or_default('TE', 35),
            'Nucleus': value_or_default('Nucleus', '1H'),
            'Center Freq': value_or_default('Center Freq', 127.7),
            'Metabolites': ['NAA', 'Cr'],
        }
        result = br.backend.run_simulation(sim_params)

        assert len(result) == 2
        for metab in ['NAA', 'Cr']:
            assert metab in result
            assert np.max(np.abs(result[metab])) > 0


if __name__ == '__main__':
    pytest.main([__file__, '-v'])


class TestFSLMRSSequenceTiming:
    """The generated ideal sequences must put the echo at the ADC with the
    requested TE (previously PRESS ran at 1.5 x TE, LASER at 7/6 x TE,
    sLASER at 5/4 x TE, and MEGA-PRESS ignored TE)."""

    def _gen(self, seq, te=40.0, **extra):
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        b = FSLMRSBackend()
        params = {'Sequence': seq, 'TE': te, 'Bandwidth': 4000, 'Samples': 2048,
                  'Bfield': 3.0, 'TM': 10, **extra}
        edit = (1.9,) if seq in b._edited_sequences else None
        return b._generate_sequence_json(params, edit)

    @staticmethod
    def _centre_spacing(seq):
        """Pulse-centre to pulse-centre (and last centre to ADC) spacings [ms]."""
        pulses = [r['time'] for r in seq['RF']]
        delays = seq['delays']
        spacing = [(pulses[i] / 2 + delays[i] + pulses[i + 1] / 2) * 1e3
                   for i in range(len(delays) - 1)]
        spacing.append((pulses[-1] / 2 + delays[-1]) * 1e3)
        return spacing

    def test_press_is_symmetric(self):
        sp = self._centre_spacing(self._gen('PRESS', te=40.0))
        assert sp == pytest.approx([10.0, 20.0, 10.0], abs=1e-6)

    def test_press_user_split(self):
        # sim_press / Vespa: Tau1/2, (Tau1+Tau2)/2, Tau2/2; one given value fixes the other
        sp = self._centre_spacing(self._gen('PRESS', te=35.0, **{'Tau 1': 11.0, 'Tau 2': 24.0}))
        assert sp == pytest.approx([5.5, 17.5, 12.0], abs=1e-6)
        assert self._centre_spacing(self._gen('PRESS', te=35.0, **{'Tau 1': 11.0})) == \
            pytest.approx([5.5, 17.5, 12.0], abs=1e-6)
        with pytest.raises(ValueError, match='must equal TE'):
            self._gen('PRESS', te=35.0, **{'Tau 1': 11.0, 'Tau 2': 20.0})

    def test_tau_shown_for_simple_press_only(self):
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        b = FSLMRSBackend()
        b.set_mode('Simple')
        b.mandatory_params['Sequence'] = 'PRESS'
        assert {'Tau 1', 'Tau 2'} <= set(b.get_params_for_mode())
        b.mandatory_params['Sequence'] = 'STEAM'
        assert 'Tau 1' not in b.get_params_for_mode()

    def test_laser_total_te_and_echo(self):
        sp = self._centre_spacing(self._gen('LASER', te=36.0))
        assert sp == pytest.approx([3.0, 6.0, 6.0, 6.0, 6.0, 6.0, 3.0], abs=1e-6)
        assert sum(sp) == pytest.approx(36.0, abs=1e-6)

    def test_slaser_total_te_and_echo(self):
        sp = self._centre_spacing(self._gen('sLASER', te=40.0))
        assert sp == pytest.approx([5.0, 10.0, 10.0, 10.0, 5.0], abs=1e-6)

    def test_slaser_user_split(self):
        # spant's 8 : 11 : 9 split at TE 28: TE1/2, TE1/2+TE2/4, TE2/2, TE2/4+TE3/2, TE3/2
        sp = self._centre_spacing(self._gen('sLASER', te=28.0, **{'sLASER TE1': 8.0, 'sLASER TE2': 11.0,
                                                                   'sLASER TE3': 9.0}))
        assert sp == pytest.approx([4.0, 6.75, 5.5, 7.25, 4.5], abs=1e-6)
        with pytest.raises(ValueError, match='must equal TE'):
            self._gen('sLASER', te=30.0, **{'sLASER TE1': 8.0, 'sLASER TE2': 11.0, 'sLASER TE3': 9.0})

    def test_steam_te_and_tm(self):
        sp = self._centre_spacing(self._gen('STEAM', te=20.0, TM=12.0))
        assert sp == pytest.approx([10.0, 12.0, 10.0], abs=1e-6)

    def test_megapress_echo_at_te_and_edits_at_quarter_points(self):
        for te in (68.0, 80.0):
            sp = self._centre_spacing(self._gen('MEGA-PRESS', te=te))
            assert sum(sp) == pytest.approx(te, abs=1e-6)          # echo at the ADC
            assert sp[0] + sp[1] == pytest.approx(te / 4, abs=0.01)  # first editing pulse
            assert sum(sp[:4]) == pytest.approx(3 * te / 4, abs=0.01)
            # FID-A's Siemens spacings, as fractions of the set's 69.0 ms sum
            assert sp[0] / te == pytest.approx(4.545 / 69.0001, rel=1e-4)

    def test_megaslaser_timing(self):
        sp = self._centre_spacing(self._gen('MEGA-sLASER', te=80.0))
        assert sp == pytest.approx([10, 10, 10, 20, 10, 10, 10], abs=1e-6)
        assert sp[0] + sp[1] == pytest.approx(20.0)      # edit 1 at TE/4
        assert sum(sp[:5]) == pytest.approx(60.0)        # edit 2 at 3TE/4

    def test_hermes_variants_use_scheme(self):
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        assert set(FSLMRSBackend._SCHEMES['HERMES']) == {'A', 'B', 'C', 'D'}
        assert FSLMRSBackend._SCHEMES['HERMES']['C'] == (4.56, 1.90)


class TestFSLMRSModeErrors:
    def _backend(self):
        from basisremy.backends.fslmrs_backend import FSLMRSBackend
        b = FSLMRSBackend()
        p = dict(b.mandatory_params)
        p.update({'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 4000,
                  'Bfield': 2.89, 'TE': 35, 'Nucleus': '1H',
                  'Center Freq': 123.25, 'Metabolites': ['Cr']})
        return b, p

    def test_template_with_other_field_strength_is_refused(self):
        b, p = self._backend()
        b.current_mode = 'Template'
        p['Template File'] = '11ms STEAM at 7T with real pulse shapes'
        with pytest.raises(ValueError, match='6.98 T'):
            b.run_simulation(p)

    def test_template_with_other_te_is_refused(self):
        b, p = self._backend()
        b.current_mode = 'Template'
        p['Template File'] = '11ms STEAM at 7T with real pulse shapes'
        p['Bfield'], p['Center Freq'] = 7.0, 298.0
        import json
        from basisremy.backends.fslmrs_backend import _DENMATSIM_DIR
        seq = json.load(open(os.path.join(_DENMATSIM_DIR, 'sequence_examples', 'example.json')))
        p['TE'] = b._template_te_ms(seq) + 10.0
        with pytest.raises(ValueError, match='fixed TE'):
            b.run_simulation(p)

    def test_template_takes_the_scans_readout(self):
        """The template's pulses with the sheet's points and width: a scan with exactly 8192
        points got the file's 4096 (compared against a stated 8192 the file does not hold)."""
        b, p = self._backend()
        info = b.predefined_sequences['STEAM_7T_11ms']
        seq = b._load_predefined(info, {**p, 'Samples': 8192, 'Bandwidth': 6000, 'TE': None})
        assert (seq['Rx_Points'], seq['Rx_SW']) == (8192, 6000.0)

    def test_simple_mode_never_substitutes_a_template(self):
        """PRESS at 7 T in Simple mode is the ideal sequence at the sheet's TE."""
        b, p = self._backend()
        assert not hasattr(b, 'sequence_to_predefined')

    def test_custom_json_at_another_field_is_refused(self):
        """A 7 T sequence JSON is not simulated for a 2.89 T sheet (and labelled 2.89 T)."""
        from basisremy.backends.fslmrs_backend import _DENMATSIM_DIR
        b, p = self._backend()
        b.current_mode = 'Custom'
        p['Custom Sequence'] = os.path.join(_DENMATSIM_DIR, 'sequence_examples', 'example.json')
        with pytest.raises(ValueError, match='T sequence'):
            b.run_simulation(p)

    def test_custom_sequence_must_be_json(self, tmp_path):
        b, p = self._backend()
        b.current_mode = 'Custom'
        pta = tmp_path / 'pulse.pta'
        pta.write_text('PULSENAME: x\n0.1 0.0 ; (0)\n')
        p['Custom Sequence'] = str(pta)
        with pytest.raises(ValueError, match='JSON'):
            b.run_simulation(p)

    @pytest.mark.parametrize('mode, key, value', [('Custom', 'Custom Sequence', '/no/such/file.seq'),
                                                  ('Template', 'Template File', None)])
    def test_a_mode_without_its_file_stops(self, mode, key, value):
        """Custom / Template without their file ran the Simple-mode ideal sequence instead."""
        b, p = self._backend()
        b.current_mode = mode
        p[key] = value
        with pytest.raises(ValueError, match=f'{mode} mode'):
            b.run_simulation(p)

    def test_template_peaks_sit_on_the_ppm_axis(self):
        """The template JSON is referenced to 0 ppm: its NAA came out at 6.66 ppm on the 4.65 ppm
        axis every plot and export uses (Simple mode: 2.01)."""
        b, p = self._backend()
        b.current_mode = 'Template'
        p.update({'Template File': '11ms STEAM at 7T with real pulse shapes', 'Sequence': 'STEAM',
                  'TE': 11.0, 'TM': 10.0, 'Bfield': 7.0, 'Center Freq': 7.0 * 42.577,
                  'Samples': 4096, 'Bandwidth': 6000, 'Linewidth': 2.0, 'Metabolites': ['NAA']})
        fid = b.run_simulation(p)['NAA']
        spec = np.abs(np.fft.fftshift(np.fft.fft(fid)))
        ppm = np.fft.fftshift(np.fft.fftfreq(fid.size, 1 / 6000)) / (7.0 * 42.577) + 4.65
        assert ppm[np.argmax(spec)] == pytest.approx(2.01, abs=0.03)

    def test_other_sub_experiment_labels_do_not_crash(self, tmp_path, monkeypatch):
        """A .seq whose editing pulses both sit below water gives sub-experiments 'ON' / 'ON1':
        the backend took any set but ON / OFF for HERMES and stopped on KeyError 'A'."""
        from basisremy.core import sequence_design as sd
        path = sd.write_seq(sd.recommend('MEGA-PRESS', 68.0, {'Samples': 1024, 'Bandwidth': 2000,
                                                              'Bfield': 3.0}), str(tmp_path / 'm.seq'))
        real = sd.fsl_sequences
        monkeypatch.setattr(sd, 'fsl_sequences', lambda p, params: dict(
            zip(('ON', 'ON1'), real(p, params).values())))
        b, p = self._backend()
        b.current_mode = 'Custom'
        p.update({'Custom Sequence': path, 'TE': 68, 'Bfield': 3.0, 'Center Freq': 127.7,
                  'Samples': 1024, 'Bandwidth': 2000, 'Metabolites': ['Cr']})
        out = b.run_simulation(p)
        assert set(out) == {'Cr (ON)', 'Cr (ON1)'}

    def test_zero_linewidth_is_refused(self):
        """Linewidth 0: every metabolite failed on 'float division by zero', one by one."""
        b, p = self._backend()
        p['Linewidth'] = 0
        with pytest.raises(ValueError, match='Linewidth'):
            b.run_simulation(p)
