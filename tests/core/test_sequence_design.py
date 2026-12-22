####################################################################################################
#                                     test_sequence_design.py                                      #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 07/10/26                                                                                #
#                                                                                                  #
# Purpose: The sequence designer's designs: written as Pulseq .seq and read back unchanged (type,  #
#          TE, timings, pulse roles and durations, editing ppm, pulse bandwidth), the FSL-MRS      #
#          translation of an ideal PRESS equals FSL-MRS's own ideal PRESS, and each engine is      #
#          told whether it runs a design (and its sheet filled with the design's values).          #
#                                                                                                  #
####################################################################################################

import numpy as np
import pytest

pytest.importorskip('pypulseq')

from basisremy.core import pulseq                           # noqa: E402
from basisremy.core import sequence_design as sd            # noqa: E402
from basisremy.core.basisremy import BasisREMY              # noqa: E402
from basisremy.core.pulse_library import bandwidth_hz, make_standard   # noqa: E402

_SHEET = {'Samples': 2048, 'Bandwidth': 4000, 'Bfield': 2.89}


@pytest.fixture(scope='module')
def br():
    return BasisREMY()


def _shaped(kind, te):
    d = sd.recommend(kind, te, _SHEET)
    d.pulses['exc'] = {'source': 'standard:sinc-exc', 'dur': 2.0}
    if 'ref' in d.pulses:
        laser = 'LASER' in kind
        d.pulses['ref'] = {'source': 'standard:hs4-ref' if laser else 'standard:sinc-ref',
                           'dur': 3.5 if laser else 5.0}
    return d


@pytest.mark.parametrize('kind', sd.DESIGNABLE)
@pytest.mark.parametrize('shaped', [False, True])
def test_round_trip(kind, shaped, tmp_path):
    edited = 'edit' in sd.roles(kind)
    te = (100.0 if shaped and edited and 'LASER' in kind else 80.0 if shaped and 'LASER' in kind
          else 80.0 if edited else 35.0)
    d = _shaped(kind, te) if shaped else sd.recommend(kind, te, _SHEET)
    d.voxel = (3.0, 2.5, 4.0)                    # not the 2 cm default: the .seq must keep it
    assert sd.problems(d) == []
    back = sd.read_design(sd.write_seq(d, str(tmp_path / 'd.seq')))
    assert back.kind == kind
    assert back.voxel == pytest.approx(d.voxel)
    assert back.te == pytest.approx(te, abs=1e-3)
    for k, v in d.timing.items():
        assert back.timing[k] == pytest.approx(v, abs=1e-3)
    for role, p in d.pulses.items():
        if p['source'] == 'ideal':
            assert back.pulses[role]['source'] == 'ideal'
        else:
            assert back.pulses[role]['source'].endswith(f'#{role}')
            assert back.pulses[role]['dur'] == pytest.approx(p['dur'], abs=1e-3)
    if kind.startswith('MEGA'):
        assert back.edit == (1.9, 7.5)
    assert back.scheme == d.scheme


def test_waveform_and_slab_survive(tmp_path):
    d = _shaped('PRESS', 35.0)
    path = sd.write_seq(d, str(tmp_path / 'p.seq'))
    ref = next(r for r in pulseq.read_seq(path).rf if r.role == 'ref')
    written = pulseq.waveform_pulse(ref, 'ref')
    assert bandwidth_hz(written, 5.0, points=8001) == pytest.approx(
        bandwidth_hz(make_standard('sinc-ref'), 5.0, points=8001), abs=10)
    assert pulseq.slab_cm(ref) == pytest.approx(2.0, abs=0.05)


def test_signed_waveform_reads_back_as_0_180(tmp_path):
    """universal-ref's 0 degree samples read back as -1e-14 degrees: they must not wrap to ~360
    (taken for phase modulation: other B1, a 5 cm slab instead of the 2 cm voxel)."""
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.pulses['ref'] = {'source': 'standard:universal-ref', 'dur': 7.0}
    ref = next(r for r in pulseq.read_seq(sd.write_seq(d, str(tmp_path / 'u.seq'))).rf if r.role == 'ref')
    assert set(np.unique(np.round(pulseq.waveform_pulse(ref, 'ref').waveform[:, 0]))) <= {0.0, 180.0}
    assert pulseq.slab_cm(ref) == pytest.approx(2.0, abs=0.05)


def test_overlap_and_sum_are_reported():
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.timing = {'TE1': 10.0, 'TE2': 20.0}
    assert any('must equal TE' in p for p in sd.problems(d))
    d = _shaped('MEGA-sLASER', 35.0)
    assert any('overlap' in p for p in sd.problems(d))


def test_fsl_translation_matches_fsl_ideal_press(tmp_path):
    from basisremy.backends.fslmrs_backend import FSLMRSBackend
    params = {'Sequence': 'PRESS', 'TE': 35, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89,
              'Linewidth': 1}
    b = FSLMRSBackend()
    own = b._generate_sequence_json(b._coerce_params(dict(params)))
    path = sd.write_seq(sd.recommend('PRESS', 35.0, _SHEET), str(tmp_path / 'i.seq'))
    tr = sd.fsl_sequences(path, params)[None]
    assert tr['CoherenceFilter'] == own['CoherenceFilter']
    # FSL-MRS's ideal pulses last 10 us, the .seq's 20 us: the gaps differ by that much
    assert tr['delays'] == pytest.approx(own['delays'], abs=2e-5)
    for a, c in zip(own['RF'], tr['RF']):
        flip = lambda r: sum(r['amp']) * r['time'] / len(r['amp'])   # noqa: E731
        assert flip(c) == pytest.approx(flip(a), rel=1e-6)
        assert c['phase'][0] == pytest.approx(a['phase'][0], abs=1e-4)


def test_fsl_translation_matches_fsl_ideal_steam(tmp_path):
    from basisremy.backends.fslmrs_backend import FSLMRSBackend
    d = sd.recommend('STEAM', 20.0, _SHEET)
    params = {'Sequence': 'STEAM', 'TE': 20, 'TM': d.timing['TM'], 'Bandwidth': 4000,
              'Samples': 2048, 'Bfield': 2.89, 'Linewidth': 1}
    b = FSLMRSBackend()
    own = b._generate_sequence_json(b._coerce_params(dict(params)))
    tr = sd.fsl_sequences(sd.write_seq(d, str(tmp_path / 's.seq')), params)[None]
    assert tr['CoherenceFilter'] == own['CoherenceFilter']
    assert tr['delays'] == pytest.approx(own['delays'], abs=2e-5)
    # the same pulse phases (all three 0, as FSL-MRS's own STEAM): fsl_mrs_sim -p -2 phases both
    for a, c in zip(own['RF'], tr['RF']):
        assert (c['phase'][0] - a['phase'][0] + np.pi) % (2 * np.pi) - np.pi == pytest.approx(0, abs=1e-4)


def test_fsl_translation_averages_pulses_to_the_sheets_points(tmp_path):
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.pulses['ref'] = {'source': 'standard:universal-ref', 'dur': 7.0}
    path = sd.write_seq(d, str(tmp_path / 'u.seq'))
    params = {'TE': 35, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89}
    lengths = lambda pts: [len(r['amp']) for r in sd.fsl_sequences(      # noqa: E731
        path, {**params, 'Points per Pulse': pts})[None]['RF']][1:]
    assert lengths(sd._FSL_POINTS) == [7000, 7000]              # every sample, as FSL-MRS plays it
    assert lengths(' All ') == [7000, 7000]
    assert lengths(500) == [500, 500]                           # 7000 samples, means of 14
    assert lengths('1000') == [1000, 1000]
    assert lengths(10**6) == [7000, 7000]                       # the waveform unchanged
    for bad in ('', 0, 'some'):
        with pytest.raises(ValueError, match='Points per Pulse'):
            sd.fsl_sequences(path, {**params, 'Points per Pulse': bad})
    # a count that does not divide the 7000 samples: all of them, over the pulse's own length
    assert lengths(600) == [600, 600]
    x = np.arange(7.0) + 1j
    assert np.allclose(sd._bin_means(x, 7), x)
    assert np.allclose(sd._bin_means(x, 2), [(0 + 1 + 2 + 0.5 * 3) / 3.5 + 1j,
                                             (0.5 * 3 + 4 + 5 + 6) / 3.5 + 1j])


def test_fsl_translation_rephases_asymmetric_excitation(tmp_path):
    import pypulseq as pp
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.pulses['exc'] = {'source': 'standard:universal-exc', 'dur': 7.2}
    path = sd.write_seq(d, str(tmp_path / 'u.seq'))
    tr = sd.fsl_sequences(path, {'TE': 35, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89})[None]
    seq = pp.Sequence()
    seq.read(path)
    ids = sorted(seq.block_durations)
    i = next(k for k, b in enumerate(ids) if seq.get_block(b).rf is not None)
    exc, nxt = seq.get_block(ids[i]), seq.get_block(ids[i + 1])
    ax = next(a for a in 'xyz' if getattr(exc, 'g' + a) is not None)
    g, reph = getattr(exc, 'g' + ax), getattr(nxt, 'g' + ax)
    # the .seq's rephaser undoes the flat part after the reference point plus the ramp down;
    # denmatsim's slab has no ramps, so its rephasing area is the .seq's less the ramp's
    want = (reph.area + g.amplitude * g.fall_time / 2) / sd.GAMMA_HZ_T * 1e3
    got = tr['rephaseAreas'][0]['xyz'.index(ax)]
    assert got == pytest.approx(want, abs=g.amplitude * 1e-5 / sd.GAMMA_HZ_T * 1e3)
    # the time middle (the old rule) is 1.8 ms off for this pulse
    half = -g.amplitude * 3.6e-3 / sd.GAMMA_HZ_T * 1e3
    assert abs(got - half) > 0.4 * abs(half)


def test_recommended_editing_pulse_is_sinc_gaussian():
    assert sd.recommend('MEGA-PRESS', 68.0, _SHEET).pulses['edit']['source'] == 'standard:sincgauss-edit'
    assert sd.recommend('HERMES', 80.0, _SHEET).pulses['edit']['source'] == 'standard:sincgauss-edit-20ms'


def test_editing_values_from_the_header_are_kept():
    # a GSH-edited scan (header ON 4.56 ppm, 20 ms) was designed as GABA editing at 1.9 ppm, 15 ms
    d = sd.recommend('MEGA-PRESS', 68.0, _SHEET, {'Edit On': 4.56, 'Edit Off': 7.5, 'Edit Tp': 20.0})
    assert d.edit == (4.56, 7.5) and d.pulses['edit']['dur'] == 20.0
    assert 'edit' not in d.rec and 'dur:edit' not in d.rec          # from the file, not recommended
    d = sd.recommend('MEGA-PRESS', 68.0, {**_SHEET, 'Edit On': 1.9, 'Edit Tp': 14.0})
    assert 'edit' in d.rec and d.pulses['edit']['dur'] == 15.0       # an engine's seed is no reading


def test_editing_pulse_from_a_waveform_file(tmp_path):
    # a picked .pta editing pulse was read with the B1 kind 'inv' instead of its role:
    # KeyError on Save ("Could not save the design: 'inv'")
    pta = make_standard('sincgauss-edit').to_pta(str(tmp_path / 'edit.pta'))
    assert sd.default_duration(pta, 'edit') == (15.0, "typical duration: the file does not hold one")
    d = sd.recommend('MEGA-PRESS', 68.0, _SHEET)
    d.pulses['edit'] = {'source': pta, 'dur': 15.0}
    path = sd.write_seq(d, str(tmp_path / 'e.seq'))
    assert sd.read_design(path).pulses['edit']['dur'] == pytest.approx(15.0)


def test_fsl_translation_mega_on_off(tmp_path):
    params = {'TE': 68, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89}
    path = sd.write_seq(sd.recommend('MEGA-PRESS', 68.0, _SHEET), str(tmp_path / 'm.seq'))
    out = sd.fsl_sequences(path, params)
    assert set(out) == {'ON', 'OFF'}
    # an editing pulse keeps the order it found (None let its own refocusing through)
    assert out['ON']['CoherenceFilter'] == [-1, 1, 1, -1, -1]
    # 'Edit Filter' None: no filter there, as FSL-MRS's own MEGA sequences
    out = sd.fsl_sequences(path, {**params, 'Edit Filter': 'None'})
    assert out['ON']['CoherenceFilter'] == [-1, 1, None, -1, None]


def test_mega_special(br, tmp_path):
    d = sd.recommend('MEGA-SPECIAL', 68.0, _SHEET)
    assert [(e['role'], e['centre']) for e in sd.events(d)] == [
        ('exc', 0.0), ('edit', 17.0), ('ref', 34.0), ('edit', 51.0)]
    params = {'TE': 68, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89}
    path = sd.write_seq(d, str(tmp_path / 's.seq'))
    out = sd.fsl_sequences(path, params)
    assert set(out) == {'ON', 'OFF'}
    assert out['ON']['CoherenceFilter'] == [1, 1, -1, -1]
    # FID-A's MEGA-SPECIAL takes a refocusing waveform; with one it runs the design as it is
    assert sd.plan(d, 'FID-A', br).status == 'no'
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    path = sd.write_seq(d, str(tmp_path / 's2.seq'))
    pl = sd.apply(br, sd.read_design(path), path, 'FID-A')
    assert pl.status == 'ok' and br.backend.name == 'FidaMegaSpecialShaped'
    p = {**br.backend.optional_params, **br.backend.mandatory_params}
    assert p['Path to Pulse'] == f'{path}#ref' and p['Edit Pulse Path'] == f'{path}#edit'
    assert (p['Edit On'], p['Edit Off']) == (1.9, 7.5)


def test_mrscloud_runs_a_design(br, tmp_path):
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    path = sd.write_seq(d, str(tmp_path / 'm.seq'))
    pl = sd.apply(br, sd.read_design(path), path, 'MRSCloud')
    b = br.backend
    assert pl.status == 'ok' and b.name == 'MRSCloud'
    assert (b.mandatory_params['Sequence'], b.mandatory_params['Localization']) == ('UnEdited', 'PRESS')
    assert b.optional_params['Sequence File'] == path
    args = b._design_args(path, 'GE')                 # no vendor file: the bundled universal set
    assert args['vendor'] == 'Universal_Siemens' and args['ref_ideal'] == 0.0
    assert args['ref_tp'] == pytest.approx(5.0) and args['te1'] == pytest.approx(17.5)
    assert args['ref_file'].endswith('.pta')
    ideal = sd.write_seq(sd.recommend('MEGA-PRESS', 68.0, _SHEET), str(tmp_path / 'i.seq'))
    args = b._design_args(ideal, 'Siemens')
    assert args['ref_ideal'] == 1.0 and args['edit_tp'] == pytest.approx(15.0)
    # MRSCloud steps through the design's own gaps (sim_signals.m patched to read them)
    assert sd.plan(sd.read_design(ideal), 'MRSCloud', br).status == 'ok'
    assert len(args['taus']) == 5 and sum(args['taus']) == pytest.approx(68.0)
    assert args['edit_on'] == [1.9, 7.5] and args['edit_dual'] == [0.0, 0.0]
    assert args['edit_files'] == [args['edit_file']] * 2 and args['te1'] == 0.0


def test_mrscloud_slaser_and_hadamard_designs(br, tmp_path):
    import os
    d = sd.recommend('sLASER', 35.0, _SHEET)
    d.pulses['ref'] = {'source': 'standard:goia-wurst', 'dur': 4.5}
    path = sd.write_seq(d, str(tmp_path / 'sl.seq'))
    back = sd.read_design(path)
    assert sd.plan(back, 'MRSCloud', br).status == 'ok'
    pl = sd.apply(br, back, path, 'MRSCloud')
    b = br.backend
    assert pl.status == 'ok' and b.mandatory_params['Localization'] == 'sLASER'
    args = b._design_args(path, 'Siemens')
    assert args['layout'] == 'sLASER' and args['ref_gm'] == 1.0 and args['ref_file'].endswith('.txt')
    assert args['te1'] == 0.0 and len(args['taus']) == 5 and sum(args['taus']) == pytest.approx(35.0)
    assert args['taus'][0] == pytest.approx(back.timing['TE1'] / 2)
    # HERMES on PRESS: four editing centres, dual-lobe waveforms for C and D
    sheet = {**_SHEET, 'Bfield': 2.89}
    h = sd.write_seq(sd.recommend('HERMES', 80.0, sheet), str(tmp_path / 'h.seq'))
    hb = sd.read_design(h)
    assert sd.plan(hb, 'MRSCloud', br).status == 'ok'
    args = b._design_args(h, 'Philips')
    assert args['vendor'] == 'Universal_Philips' and args['layout'] == 'PRESS'
    assert args['edit_on'] == pytest.approx([4.56, 1.9, (4.56 + 1.9) / 2, 7.5])
    assert args['edit_dual'] == [0.0, 0.0, 1.0, 0.0] and len(args['edit_files']) == 4   # C dual-lobe
    assert args['edit_files'][0] == args['edit_file'] and args['edit_files'][2] != args['edit_file']
    assert all(os.path.exists(f) for f in args['edit_files'])
    assert len(args['taus']) == 5 and sum(args['taus']) == pytest.approx(80.0)
    # HERMES on sLASER: MRSCloud puts the second editing pulse after the last refocusing pulse;
    # with the design's symmetric pairs (last pulse at 70 ms of 80) a 20 ms pulse does not fit
    hs = sd.write_seq(sd.recommend('HERMES (sLASER)', 80.0, sheet), str(tmp_path / 'hs.seq'))
    pl = sd.plan(sd.read_design(hs), 'MRSCloud', br)
    assert pl.status == 'no' and 'second editing pulse' in pl.notes[0]
    b.cleanup_workdir()


def test_plans(br):
    ideal = sd.recommend('PRESS', 35.0, _SHEET)
    shaped_ref = sd.recommend('PRESS', 35.0, _SHEET)
    shaped_ref.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    assert sd.plan(ideal, 'MRSCloud', br).status == 'ok'
    assert sd.plan(ideal, 'FSL-MRS', br).status == 'ok'
    assert sd.plan(ideal, 'Vespa', br).status == 'ok'
    assert sd.plan(shaped_ref, 'Vespa', br).status == 'ok'
    assert sd.plan(shaped_ref, 'FID-A', br).status == 'ok'
    # a waveform excitation: Vespa runs it ideal and says so
    shaped_ref.pulses['exc'] = {'source': 'standard:sinc-exc', 'dur': 2.0}
    pl = sd.plan(shaped_ref, 'Vespa', br)
    assert pl.status == 'approx' and 'excitation' in pl.notes[0]
    assert sd.plan(sd.recommend('sLASER', 35.0, _SHEET), 'Vespa', br).status == 'no'
    # FID-A's MEGA-PRESS takes the design's first echo (it placed the pulses its own way)
    assert sd.plan(sd.recommend('MEGA-PRESS', 68.0, _SHEET), 'FID-A', br).status == 'ok'


def test_apply_fills_the_engine_sheet(br, tmp_path):
    d = sd.recommend('PRESS', 35.0, _SHEET)
    d.timing = {'TE1': 11.0, 'TE2': 24.0}
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    path = sd.write_seq(d, str(tmp_path / 'v.seq'))
    back = sd.read_design(path)
    pl = sd.apply(br, back, path, 'Spant')
    b = br.backend
    assert pl.status == 'ok' and b.name == 'Spant'
    assert b.mandatory_params['Sequence'] == 'PRESS shaped'
    p = {**b.optional_params, **b.mandatory_params}
    assert p['Path to Pulse'] == f'{path}#ref'
    assert float(p['Tau 1']) == pytest.approx(11.0) and float(p['Tau 2']) == pytest.approx(24.0)
    pl = sd.apply(br, back, path, 'Vespa')       # Vespa's PRESS takes TE1 / TE2 too
    p = {**br.backend.optional_params, **br.backend.mandatory_params}
    assert pl.status != 'no' and not any('own way' in n or 'split' in n for n in pl.notes), pl.notes
    assert float(p['Tau 1']) == pytest.approx(11.0) and float(p['Tau 2']) == pytest.approx(24.0)
    pl = sd.apply(br, back, path, 'FSL-MRS')
    assert br.backend.current_mode == 'Custom'
    assert br.backend.optional_params['Custom Sequence'] == path


_HEADER = {'LeftRightSize': 30.0, 'AnteriorPosteriorSize': 25.0, 'CranioCaudalSize': 20.0}


def test_voxel_from_the_header_reaches_the_slabs(br, tmp_path):
    d = sd.recommend('PRESS', 35.0, _SHEET, _HEADER)
    assert d.voxel == (3.0, 2.5, 2.0) and 'voxel' not in d.rec
    assert sd.recommend('PRESS', 35.0, _SHEET).rec['voxel']          # no header: recommended
    d.pulses['exc'] = {'source': 'standard:sinc-exc', 'dur': 2.0}
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    path = sd.write_seq(d, str(tmp_path / 'v.seq'))
    rf = [r for r in pulseq.read_seq(path).rf]
    assert [round(pulseq.slab_cm(r), 1) for r in rf] == [3.0, 2.5, 2.0]
    back = sd.read_design(path)
    assert back.voxel == (3.0, 2.5, 2.0)
    sd.apply(br, back, path, 'FID-A')                 # FID-A's two slabs: the refocusing pulses
    p = {**br.backend.optional_params, **br.backend.mandatory_params}
    assert (p['thkX'], p['thkY']) == (2.5, 2.0)


@pytest.mark.parametrize('kind', ['HERMES', 'HERCULES', 'HERMES (sLASER)', 'HERCULES (sLASER)'])
def test_hadamard_designs(kind, br, tmp_path):
    sheet = {**_SHEET, 'Bfield': 2.89}
    d = sd.recommend(kind, 80.0, sheet)
    family = 'HERMES' if kind.startswith('HERMES') else 'HERCULES'
    assert d.scheme == sd.SCHEMES[family]
    # 20 ms editing pulses; between the pulses of an sLASER pair at TE 80 they get 19.96 ms
    assert d.pulses['edit']['dur'] == (19.96 if 'sLASER' in kind else 20.0)
    assert sd.problems(d) == []
    path = sd.write_seq(d, str(tmp_path / 'h.seq'))
    back = sd.read_design(path)
    assert back.kind == kind and back.scheme == sd.SCHEMES[family]
    assert back.timing == pytest.approx(d.timing, abs=1e-3)
    out = sd.fsl_sequences(path, {'TE': 80, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89})
    assert list(out) == ['A', 'B', 'C', 'D']
    assert sd.plan(back, 'FSL-MRS', br).status == 'ok'
    assert sd.plan(back, 'FID-A', br).status == 'no'
    assert sd.plan(back, 'MRSCloud', br).status == ('no' if 'sLASER' in kind else 'ok')


def test_dual_lobe_edits_both_targets(tmp_path):
    import numpy as np
    d = sd.recommend('HERMES', 80.0, {**_SHEET, 'Bfield': 2.89})
    path = sd.write_seq(d, str(tmp_path / 'h.seq'))
    out = sd.fsl_sequences(path, {'TE': 80, 'Bandwidth': 4000, 'Samples': 2048, 'Bfield': 2.89})
    edit = out['C']['RF'][2]                         # 90 - 180 - edit - 180 - edit
    assert out['C']['CoherenceFilter'][2] == out['C']['CoherenceFilter'][1]
    wave = np.asarray(edit['amp']) * np.exp(1j * np.asarray(edit['phase']))
    n = len(wave)
    spec = np.abs(np.fft.fftshift(np.fft.fft(wave, 64 * n)))
    f = np.fft.fftshift(np.fft.fftfreq(64 * n, edit['time'] / n))
    peaks = sorted(f[np.argsort(spec)[-1:]].tolist() + [f[np.argmax(spec * (np.abs(f - f[np.argmax(spec)]) > 100))]])
    want = sorted((p - 4.65) * 2.89 * 42.577 for p in (4.56, 1.90))
    assert peaks == pytest.approx(want, abs=10)
    no_b0 = {k: v for k, v in _SHEET.items() if k != 'Bfield'}
    assert any('field strength' in p for p in sd.problems(sd.recommend('HERMES', 80.0, no_b0)))


def test_asymmetric_excitation_keeps_its_timing(tmp_path):
    """An asymmetric excitation is placed by its peak (pulseq.rf_centre_s), a 180 by its middle:
    the published universal MEGA-PRESS timing (TE1 13.1 ms with 7.2 / 7.0 ms pulses) fits, the
    file reads back with the design's timing, and FSL-MRS gets pulse-end-to-start delays."""
    from basisremy.core import pulseq
    d = sd.recommend('MEGA-PRESS', 68.0, {**_SHEET, 'Bfield': 3.0})
    d.pulses['exc'] = {'source': 'standard:universal-exc', 'dur': 7.2}
    d.pulses['ref'] = {'source': 'standard:universal-ref', 'dur': 7.0}
    d.pulses['edit'] = {'source': 'standard:sincgauss-edit', 'dur': 15.0}
    assert d.timing == {'TE1': 13.1, 'TE2': 54.9} and sd.problems(d) == []
    ev = sd.events(d)
    env = make_standard('universal-exc').waveform[:, 1]
    peak_ms = pulseq.rf_centre_s(env, 7.2 / env.size, 'exc')            # its amplitude peak
    assert peak_ms > 3.6 + 1.0                                           # well after the middle
    assert ev[0]['lead'] == pytest.approx(peak_ms, abs=0.02) and ev[1]['lead'] == 3.5
    path = sd.write_seq(d, str(tmp_path / 'u.seq'))
    info = pulseq.read_seq(path)
    exc = next(r for r in info.rf if r.role == 'exc')
    assert exc.centre_ms - exc.start_ms == pytest.approx(ev[0]['lead'], abs=0.002)
    assert pulseq.echo_ms(info) == pytest.approx(68.0, abs=0.002)
    back = sd.read_design(path)
    assert back.timing['TE1'] == pytest.approx(13.1, abs=0.002)
    out = sd.fsl_sequences(path, {'TE': 68, 'Bandwidth': 2000, 'Samples': 2048, 'Bfield': 3.0})
    assert min(out['ON']['delays']) > 0
    d.timing = {'TE1': 9.0, 'TE2': 59.0}       # too short even for the peak (TE1/2 < 1.4 + 3.5 ms)
    assert any('overlap' in p for p in sd.problems(d))


def test_fsl_custom_seq_shows_field_and_linewidth(br, tmp_path):
    path = sd.write_seq(sd.recommend('PRESS', 35.0, _SHEET), str(tmp_path / 'f.seq'))
    sd.apply(br, sd.read_design(path), path, 'FSL-MRS')
    shown = br.backend.get_params_for_mode()
    assert {'TE', 'Bfield', 'Linewidth'} <= set(shown)


def test_dropping_a_design_leaves_no_hidden_blank(tmp_path):
    """Without its sequence file a shaped-only route (FID-A sLASER) runs on the engine's own
    pulse again: no value the sheet has no field for is left blank."""
    from types import SimpleNamespace
    from basisremy.gui import parameter_sheet
    br = BasisREMY('FSL-MRS')
    path = sd.write_seq(_shaped('sLASER', 35.0), str(tmp_path / 'sl.seq'))
    plan = sd.apply(br, sd.read_design(path), path, 'FID-A')
    assert plan.status != 'no'
    app = SimpleNamespace(BasisREMY=br, _plan=plan, _design=None, seq_file=path)
    parameter_sheet._drop_file(app)
    b = br.backend
    assert app.seq_file is None and b.category == 'FID-A'
    blank = [k for k in plan.values
             if {**b.optional_params, **b.mandatory_params}.get(k, 0) is None]
    assert blank == []


@pytest.mark.parametrize('dur', [4.5, 6.0])
def test_goia_slab_survives_duration_and_resave(tmp_path, dur):
    """A gradient-modulated pulse selects the voxel at any duration, and still does after the
    design was read from its file and written again (twice)."""
    d = sd.recommend('sLASER', 40.0, _SHEET)
    d.pulses['ref'] = {'source': 'standard:goia-wurst', 'dur': dur}
    path = sd.write_seq(d, str(tmp_path / 'a.seq'))
    for name in ('b.seq', 'c.seq', None):
        info = pulseq.read_seq(path)
        ref = next(r for r in info.rf if r.role == 'ref')
        assert pulseq.slab_cm(ref) == pytest.approx(d.voxel[1], abs=0.1)
        if name:
            path = sd.write_seq(sd.read_design(path), str(tmp_path / name))


@pytest.mark.parametrize('kind', ['MEGA-PRESS', 'HERMES', 'HERCULES', 'MEGA-SPECIAL'])
def test_editing_pulses_are_half_an_echo_time_apart(kind):
    """The edited coupling is refocused at the echo only when the two editing pulses are TE/2
    apart (13 % of the GABA difference signal was lost with them TE2/2 apart, 19 Nov 2026)."""
    d = sd.recommend(kind, 68.0, _SHEET)
    edits = [e['centre'] for e in sd.events(d) if e['role'] == 'edit']
    assert edits[1] - edits[0] == pytest.approx(34.0)


def test_what_a_file_does_not_state_is_marked(tmp_path):
    """A designer file states its editing frequencies and voxel; an FSL-MRS sequence JSON states
    neither, so there the 1.9 / 7.5 ppm and 2 cm are marked as assumptions, not as file values."""
    from basisremy.backends.fslmrs_backend import FSLMRSBackend
    import json
    own = sd.read_design(sd.write_seq(sd.recommend('MEGA-PRESS', 68.0, _SHEET), str(tmp_path / 'm.seq')))
    assert 'edit' not in own.rec and 'voxel' not in own.rec
    seq = FSLMRSBackend()._generate_sequence_json(
        {'Sequence': 'MEGA-PRESS', 'TE': 68, 'Bandwidth': 2000, 'Samples': 512, 'Bfield': 3.0}, (4.56,))
    path = tmp_path / 'gsh.json'
    path.write_text(json.dumps(seq))
    d = sd.read_design(str(path))
    assert d.kind == 'MEGA-PRESS' and 'edit' in d.rec and 'voxel' in d.rec


def test_grid_points_follow_the_pulse():
    """Points per axis from a 1-D Bloch check (Julian, 2 Dec 2026). At 3 T they match the
    FSL-MRS runs: sinc pulses settle by 10, universal-ref at 20, universal-exc beyond 20; at 7 T
    a sinc's resonances already differ by 7 % at 10 points (chemical shift ~ the bandwidth)."""
    g = lambda name, role, dur, b0=3.0: sd.grid_points(make_standard(name), role, dur, b0)  # noqa: E731
    assert g('sinc-ref', 'ref', 5.0) <= 10 and g('sinc-exc', 'exc', 2.0) <= 12
    assert g('universal-ref', 'ref', 7.0) in (16, 20, 24)
    assert g('universal-exc', 'exc', 7.2) >= 24
    assert g('sinc-ref', 'ref', 5.0, 7.0) >= 32
    assert g('goia-wurst', 'ref', 4.5) is None and g('hs4-ref', 'ref', 3.5) is None   # engine default
    assert g('sinc-ref', 'ref', 5.0, None) is None


def test_engines_get_the_grid_the_pulses_need(br, tmp_path):
    d = sd.recommend('PRESS', 35.0, {**_SHEET, 'Bfield': 3.0})
    d.pulses['exc'] = {'source': 'standard:universal-exc', 'dur': 7.2}
    d.pulses['ref'] = {'source': 'standard:universal-ref', 'dur': 7.0}
    path = sd.write_seq(d, str(tmp_path / 'u.seq'))
    params = {'TE': 35, 'Bandwidth': 2000, 'Samples': 2048, 'Bfield': 3.0}
    # FSL-MRS: its own (WIN) sequences' 40 per slab axis, the sheet's 'Spatial Points'
    assert sd.fsl_sequences(path, params)[None]['resolution'] == [40, 40, 40]
    assert sd.fsl_sequences(path, {**params, 'Spatial Points': 10})[None]['resolution'][1] == 10
    for bad in ('', 0, 'many'):
        with pytest.raises(ValueError, match='Spatial Points'):
            sd.fsl_sequences(path, {**params, 'Spatial Points': bad})
    # FID-A simulates the excitation ideal: its grid follows universal-ref (20), not -exc (32)
    pl = sd.apply(br, sd.read_design(path, 3.0), path, 'FID-A')          # FidaPressShaped
    b = br.backend
    n = b.mandatory_params.get('nX', b.optional_params.get('nX'))
    assert n in (16, 20, 24) and pl.rec.get('nX')                        # recommended ...
    assert 'nX' not in br.from_file.get(b.name, {})                      # ... not the file's


def test_fida_mega_follows_the_design_timing(br, tmp_path):
    """FID-A's shaped MEGA-PRESS played its own spacing (first echo 10 ms at TE 68) whatever
    the design said; it has the first echo on the sheet now."""
    d = sd.recommend('MEGA-PRESS', 68.0, {**_SHEET, 'Bfield': 3.0})
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    path = sd.write_seq(d, str(tmp_path / 'm.seq'))
    back = sd.read_design(path, 3.0)
    pl = sd.apply(br, back, path, 'FID-A')
    b = br.backend
    assert b.name == 'FidaMegaPressShaped' and not any('spacing' in n for n in pl.notes)
    te1 = float(b.mandatory_params['Tau 1'])
    assert te1 == pytest.approx(13.1, abs=1e-3)
    centres = np.cumsum(b.mega_taus(68.0, te1))
    assert centres[:4] == pytest.approx([e['centre'] for e in sd.events(back)][1:], abs=1e-3)
    assert centres[4] == pytest.approx(68.0)
    assert b.mega_taus(68.0, 10.0) == pytest.approx([5.0, 17.0, 17.0, 17.0, 12.0])   # FID-A's own
    with pytest.raises(ValueError, match='Tau 1'):
        b.mega_taus(68.0, 40.0)


def test_fsl_translation_keeps_denmatsims_level(tmp_path):
    """denmatsim returns the mean over each simulated axis (twice the slab wide), as fsl_mrs_sim
    does: no factor to the mean over the slab (engines as published, 21 Dec 2026)."""
    params = {'TE': 35, 'Bandwidth': 2000, 'Samples': 2048, 'Bfield': 3.0, 'Spatial Points': 20}
    d = sd.recommend('PRESS', 35.0, {**_SHEET, 'Bfield': 3.0})
    d.pulses['ref'] = {'source': 'standard:sinc-ref', 'dur': 5.0}
    d.pulses['exc'] = {'source': 'standard:sinc-exc', 'dur': 2.0}
    seq = sd.fsl_sequences(sd.write_seq(d, str(tmp_path / 'e.seq')), params)[None]
    assert 'slabNorm' not in seq
    assert seq['resolution'] == [20, 20, 20]
