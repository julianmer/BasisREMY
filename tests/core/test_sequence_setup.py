####################################################################################################
#                                     test_sequence_setup.py                                       #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 07/10/26                                                                                #
#                                                                                                  #
# Purpose: The engine / sequence / pulse routes land on the backends exactly as before (same       #
#          backend, mode and sheet values), ideal is preferred, impossible choices say why, and    #
#          the recommended values follow TE and never overwrite what the user or the file set.     #
#                                                                                                  #
####################################################################################################

import pytest

from basisremy.core import sequence_setup as ss
from basisremy.core.basisremy import BasisREMY


@pytest.fixture(scope='module')
def br():
    return BasisREMY()


def test_every_route_round_trips(br):
    for cat, seqs in ss.ROUTES.items():
        for seq, routes in seqs.items():
            for route in routes:
                want = {k: v for k, v in route.pulses.items() if v != ss.OWN}
                assert ss.apply(br, cat, seq, want) == route
                assert ss.current(br) == (seq, route), (cat, seq, route.backend)


def test_routes_select_the_backends_as_before(br):
    ss.apply(br, 'FID-A', 'PRESS')
    assert br.backend.name == 'FidaIdeal' and br.backend.mandatory_params['Sequence'] == 'PRESS'
    ss.apply(br, 'FID-A', 'PRESS', {'ref': ss.SHAPED})
    assert br.backend.name == 'FidaPressShaped'
    ss.apply(br, 'Vespa', 'PRESS', {'ref': ss.SHAPED})
    assert br.backend.mandatory_params['Sequence'] == 'PRESS shaped'
    ss.apply(br, 'FID-A', 'MEGA-PRESS')
    assert br.backend.current_mode == 'Edit-only shaped (ideal refoc)'
    ss.apply(br, 'FID-A', 'MEGA-PRESS', {'ref': ss.SHAPED})
    assert br.backend.current_mode == 'Full shaped (refoc + edit)'
    ss.apply(br, 'MRSCloud', 'HERMES (sLASER)')
    p = br.backend.mandatory_params
    assert (p['Sequence'], p['Localization']) == ('HERMES', 'sLASER')
    # an ideal editing pulse is never offered
    assert all(r.backend != 'FidaMegaPressIdeal' for s in ss.ROUTES.values() for rs in s.values()
               for r in rs)


def test_ideal_preferred_and_closest_kept():
    assert ss.choose('FID-A', 'STEAM').backend == 'FidaIdeal'
    assert ss.choose('FID-A', 'sLASER').backend == 'FidaSemiLaserShaped'     # no ideal sLASER
    # a wish the engine cannot meet falls back to what it has
    assert ss.choose('FSL-MRS', 'PRESS', {'ref': ss.SHAPED}).pulses['ref'] == ss.IDEAL
    assert ss.choose('Vespa', 'sLASER') is None


def test_reasons():
    assert 'never ideal' in ss.pulse_note('FID-A', 'MEGA-PRESS', 'edit', ss.IDEAL)
    note = ss.pulse_note('FSL-MRS', 'PRESS', 'ref', ss.SHAPED)
    assert 'FID-A' in note and 'Vespa' in note
    assert ss.pulse_note('FID-A', 'PRESS', 'ref', ss.SHAPED) is None
    assert 'own' in ss.pulse_note('MRSCloud', 'PRESS', 'ref', ss.IDEAL)
    assert 'FSL-MRS' in ss.why_not('Vespa', 'sLASER')
    lv = ss.levels('PRESS')
    assert 'FSL-MRS' in lv['ideal'] and 'Vespa' in lv['shaped'] and lv['own'] == ['MRSCloud']


def test_recommended_values(br):
    ss.apply(br, 'FID-A', 'PRESS', {'ref': ss.SHAPED})
    b = br.backend
    b.mandatory_params['TE'] = 30
    rec = ss.apply_recommended(b, 'PRESS', keep=set())
    assert b.mandatory_params['Tau 1'] == 15 and b.mandatory_params['Tau 2'] == 15
    assert 'Tau 1' in rec
    # the user's value stays
    b.mandatory_params['Tau 1'] = 11
    ss.apply_recommended(b, 'PRESS', keep={'Tau 1'})
    assert b.mandatory_params['Tau 1'] == 11

    ss.apply(br, 'Spant', 'sLASER')
    br.backend.mandatory_params['TE'] = 32
    ss.apply_recommended(br.backend, 'sLASER', keep=set())
    p = br.backend.mandatory_params
    # spant's own 8 : 11 : 9 split (seq_slaser_ideal), scaled to TE
    assert (p['sLASER TE1'], p['sLASER TE2'], p['sLASER TE3']) == pytest.approx(
        (32 * 8 / 28, 32 * 11 / 28, 32 * 9 / 28), abs=1e-3)
    br.backend.mandatory_params['TE'] = 37.5796          # a header TE: the rounded parts still add up
    ss.apply_recommended(br.backend, 'sLASER', keep=set())
    assert abs(p['sLASER TE1'] + p['sLASER TE2'] + p['sLASER TE3'] - 37.5796) <= 1e-6

    ss.apply(br, 'FSL-MRS', 'MEGA-PRESS')
    rec = ss.recommended(br.backend, 'MEGA-PRESS')
    assert rec['Edit Tp'][0] == 15 and rec['Edit On'][0] == 1.9 and 'Saleh' in rec['Edit Tp'][1]
    ss.apply(br, 'FSL-MRS', 'HERMES')
    assert ss.recommended(br.backend, 'HERMES')['Edit Tp'][0] == 20
    ss.apply(br, 'FSL-MRS', 'MEGA-sLASER')
    br.backend.mandatory_params['TE'] = 80
    assert ss.recommended(br.backend, 'MEGA-sLASER')['Edit Tp'][0] == 15     # fits
    br.backend.mandatory_params['TE'] = 40      # TE/4 gaps too short for 15 ms
    assert ss.recommended(br.backend, 'MEGA-sLASER')['Edit Tp'][0] == pytest.approx(9.98)
    ss.apply(br, 'MRSCloud', 'MEGA-PRESS')
    br.backend.get_params_for_mode()
    rec = ss.recommended(br.backend, 'MEGA-PRESS')                   # MRSCloud's own pulses
    assert (rec['Edit Tp'][0], rec['Edit On'][0], rec['Edit Off'][0]) == (20.0, 1.9, 7.5)
    ss.apply(br, 'Spant', 'MEGA-PRESS')                              # seq_mega_press_ideal's
    rec = ss.recommended(br.backend, 'MEGA-PRESS')
    assert rec['Edit Bandwidth (Hz)'][0] == 110.0 and rec['Edit On'][0] == 1.89


def test_engine_sampling_is_recommended_where_it_applies(br, tmp_path):
    ss.apply(br, 'Spant', 'PRESS', {'ref': ss.SHAPED})              # PRESS shaped
    rec = ss.recommended(br.backend, 'PRESS')
    assert rec['Pulse Step'][0] == 100.0 and rec['Carrier Positions'][0] == 10
    ss.apply(br, 'Spant', 'PRESS')                                  # ideal: no pulse to sample
    rec = ss.recommended(br.backend, 'PRESS')
    assert 'Pulse Step' not in rec and rec['Linewidth'][0] == 'per molecule'
    ss.apply(br, 'FSL-MRS', 'PRESS')
    assert 'Points per Pulse' not in ss.recommended(br.backend, 'PRESS')
    b = br.backend
    b.set_mode('Custom')
    b.optional_params['Custom Sequence'] = str(tmp_path / 'design.seq')   # a .seq: shown
    try:
        assert ss.recommended(b, 'PRESS')['Points per Pulse'][0] == 'all'
    finally:
        b.optional_params['Custom Sequence'] = None
        b.set_mode('Simple')


def test_value_state():
    rec = {'Tau 1': 'x'}
    assert ss.value_state(None, 'TE', None, set(), {}, rec) == 'missing'
    assert ss.value_state(None, 'TE', 30, set(), {'TE': 30}, rec) == 'file'
    assert ss.value_state(None, 'TE', 35, {'TE'}, {'TE': 30}, rec) == 'user'
    assert ss.value_state(None, 'Tau 1', 15, set(), {}, rec) == 'recommended'
    assert ss.value_state(None, 'Linewidth', 1.0, set(), {}, rec) == 'default'


def test_apply_remy_records_the_file_values(br):
    br.set_backend('Vespa')
    br.apply_remy({'TE': 30, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000,
                   'Protocol': 'PRESS'})
    got = br.from_file['Vespa']
    assert got['TE'] == 30 and got['Sequence'] == 'PRESS' and 'TM' not in got
    br._last_mrsinmrs = None


@pytest.mark.parametrize('protocol, engine, sequence', [
    ('PRESS_ACC_TE35', 'FSL-MRS', 'PRESS'),
    ('HERMES_GABA_GSH', 'FSL-MRS', 'HERMES'),
    ('IR_Semi_adi_SPECIAL_trigger', 'FID-A', 'Spin Echo'),        # FSL-MRS: SPECIAL only as a design
    ('TE74_corALF_orig_frontal', None, None),                     # names no sequence: stays blank
])
def test_best_engine_is_the_fastest_that_runs_the_file(protocol, engine, sequence):
    br = BasisREMY('FSL-MRS')
    m = {'TE': 30, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000, 'Protocol': protocol}
    br.apply_remy(m)
    assert ss.best_engine(br, m) == engine
    assert ss.current(br)[0] == sequence
    if engine is None:
        assert br.backend.name == 'FSL-MRS'
    br._last_mrsinmrs = None


@pytest.mark.parametrize('protocol, sequence', [('PRESS_TE35', 'PRESS'), ('TE74_corALF', None)])
def test_a_new_file_on_a_chosen_engine_reads_its_own_sequence(protocol, sequence):
    """FID-A sLASER implies its sequence (no Sequence field): a PRESS file loaded next showed
    sLASER as set by the user, and an unrecognised one did not leave the sequence blank."""
    br = BasisREMY('FidaIdeal')
    a = {'TE': 30, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000}
    br.apply_remy({**a, 'Protocol': 'sLASER_TE30'})
    ss.apply(br, 'FID-A', 'sLASER', {})
    assert ss.current(br)[0] == 'sLASER'
    m = {**a, 'Protocol': protocol}
    br.apply_remy(m)
    ss.keep_engine(br, m)
    assert br.backend.category == 'FID-A' and ss.current(br)[0] == sequence
    br._last_mrsinmrs = None


def test_a_new_file_resets_every_engine():
    """What the new header lacks stays blank on the engines the old file was seen on."""
    br = BasisREMY('FSL-MRS')
    a = {'TE': 30, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000, 'Protocol': 'PRESS'}
    br.apply_remy(a)
    br.set_backend('Vespa')
    assert br.backend.mandatory_params['Sequence'] == 'PRESS'
    br.set_backend('FSL-MRS')
    br.apply_remy({**a, 'Protocol': 'TE74_corALF_orig_frontal'})    # the next file names no sequence
    br.set_backend('Vespa')
    assert br.backend.mandatory_params['Sequence'] is None
    assert 'Sequence' not in br.from_file['Vespa']


def test_grid_extent_follows_the_header_slab():
    """CustomSLaser took a 4 cm slab from the header but kept a 3 cm grid: the slab's edges
    and transition bands were never simulated."""
    br = BasisREMY('CustomSLaser')
    br.apply_remy({'TE': 35, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000,
                   'Protocol': 'sLASER', 'LeftRightSize': 40.0, 'AnteriorPosteriorSize': 25.0})
    rec = ss.recommended(br.backend, 'sLASER')
    assert rec['fovX'][0] == 5.0 and rec['fovY'][0] == 3.5
    br._last_mrsinmrs = None


def test_grid_extent_follows_the_header_slab_without_the_sheet(monkeypatch):
    """Only the sheet wrote the recommended extent: a script (apply_remy or run, no sheet)
    simulated a 4 cm header slab on the default 3 cm grid."""
    header = {'TE': 35, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 4000,
              'Protocol': 'sLASER', 'LeftRightSize': 40.0, 'AnteriorPosteriorSize': 25.0}
    br = BasisREMY('CustomSLaser')
    br.apply_remy(header)
    p = br.backend.mandatory_params
    assert p['fovX'] == 5.0 and p['fovY'] == 3.5
    assert 'fovX' not in br.from_file['CustomSLaser']           # not a value of the file
    p['fovX'] = 6.0                                             # an extent that was set stays
    br.apply_remy(header, reset=False)
    assert br.backend.mandatory_params['fovX'] == 6.0

    ran = {}
    monkeypatch.setattr(br, 'runREMY', lambda *a, **k: header)
    monkeypatch.setattr(br.backend, 'run_simulation', lambda params: ran.update(params) or {})
    br.run('scan.rda', userParams={'fovY': 4.0})
    assert ran['fovX'] == 5.0 and ran['fovY'] == 4.0
    br._last_mrsinmrs = None


def test_fida_mega_first_echo_is_recommended():
    """FID-A's shaped MEGA-PRESS shows the first echo: the sheet recommends its run scripts'."""
    br = BasisREMY('FidaMegaPressShaped')
    br.backend.mandatory_params['TE'] = 68
    rec = ss.recommended(br.backend, 'MEGA-PRESS')
    assert rec['Tau 1'][0] == pytest.approx(10.0)


@pytest.mark.parametrize('te', [68.0, 80.0])
def test_fida_mega_blank_first_echo_is_the_recommended_one(te):
    """A run without the sheet (blank 'Tau 1') played FID-A's 10 ms at TE 68 while the sheet
    filled in 13.1 ms: one file, two basis sets."""
    br = BasisREMY('FidaMegaPressShaped')
    br.backend.mandatory_params['TE'] = te
    rec = ss.recommended(br.backend, 'MEGA-PRESS')['Tau 1'][0]
    assert br.backend.mega_taus(te) == br.backend.mega_taus(te, rec)
    assert br.backend.mega_taus(te, '') == br.backend.mega_taus(te, rec)



def test_each_engine_recommends_its_own_defaults():
    """FID-A (and Spinach) recommend the values of FID-A's run scripts, spant those of its own
    functions: a sheet filled in as recommended runs each engine as its authors publish it."""
    br = BasisREMY('FidaPressShaped')
    p = br.backend.mandatory_params
    assert (p['nX'], p['Sim Centre (ppm)'], p['Linewidth']) == (32, 2.3, 2.0)
    p['thkX'] = 3.0
    assert ss.recommended(br.backend, 'PRESS')['fovX'][0] == pytest.approx(3.0 * 4 / 1.66, abs=1e-3)
    br.set_backend('FidaMegaPressShaped')
    rec = ss.recommended(br.backend, 'MEGA-PRESS')                   # edit-only script
    assert (rec['Edit Tp'][0], rec['Edit Off'][0], rec['Edit On'][0]) == (20.0, 7.4, 1.88)
    br.backend.set_mode('Full shaped (refoc + edit)')
    rec = ss.recommended(br.backend, 'MEGA-PRESS')
    assert (rec['Edit Tp'][0], rec['Edit Off'][0]) == (14.0, 7.5)
    for name, sequence, tm in (('FidaIdeal', 'STEAM', 32.0), ('Spant', 'STEAM', 20.0)):
        br.set_backend(name)
        br.backend.mandatory_params['Sequence'] = sequence
        assert ss.recommended(br.backend, sequence)['TM'][0] == tm


def test_fida_and_spinach_resample_pulses_as_fida_does():
    """FID-A's shaped run scripts resample each refocusing pulse to 100 points (rf_resample);
    'all' plays every sample (0 to the adapters). Spinach follows FID-A (Julian, 22 Dec 2026)."""
    from basisremy.backends.fida_backends import pulse_points
    for name in ('FidaPressShaped', 'SpinachSemiLaserShaped', 'FidaMegaSpecialShaped'):
        br = BasisREMY(name)
        assert br.backend.mandatory_params['Points per Pulse'] == 100
        assert ss.recommended(br.backend, None)['Points per Pulse'][0] == 100
    assert 'Points per Pulse' not in BasisREMY('FidaMegaPressShaped').backend.get_params_for_mode()
    assert (pulse_points('x', 'All'), pulse_points('x', '250')) == (0, 250)
    for bad in ('', 0, 'some'):
        with pytest.raises(ValueError, match='Points per Pulse'):
            pulse_points('x', bad)
