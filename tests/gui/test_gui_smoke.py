####################################################################################################
#                                       test_gui_smoke.py                                          #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 27/08/26                                                                                #
#                                                                                                  #
# Purpose: Browser-free smoke tests of the NiceGUI app via nicegui.testing.User: the page builds,  #
#          the three-step flow navigates, backends switch, and Simulate stays locked until the     #
#          visible parameters are filled.                                                          #
#                                                                                                  #
####################################################################################################


#*************#
#   imports   #
#*************#
import sys, os
import pytest
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))

from nicegui import ui
from nicegui.testing import User

from basisremy.gui.application import build_page


@pytest.fixture(autouse=True)
def _register_page(user: User):
    # must depend on `user` so registration happens after its globals reset
    ui.page('/')(build_page)
    yield


async def _open(user: User) -> None:
    """Open the page and wait past the start-up splash."""
    await user.open('/')
    await user.should_see('Skip', retries=100)


async def test_page_builds_with_dropzone(user: User) -> None:
    await _open(user)
    await user.should_see('Drop MRS data or click to browse')
    await user.should_see('Skip')


async def test_skip_reaches_parameters(user: User) -> None:
    await _open(user)
    user.find('Skip').click()
    await user.should_see('Engine')
    await user.should_see('Sequence file')
    await user.should_see('Metabolites')
    # pulses live in the sequence designer only
    await user.should_not_see('Excitation')
    await user.should_not_see('Refocusing')


async def test_simulate_locked_when_params_blank(user: User) -> None:
    await _open(user)
    user.find('Skip').click()
    await user.should_see('Simulate basis set')
    button = user.find('Simulate basis set').elements.pop()
    assert not button.enabled, \
        "Simulate must stay locked while scan parameters are blank"


async def test_continue_disabled_without_file(user: User) -> None:
    await _open(user)
    button = user.find('Continue').elements.pop()
    assert not button.enabled


async def test_metab_buttons_all_none_default(user: User) -> None:
    await _open(user)
    user.find('Skip').click()
    await user.should_see('Metabolites')
    user.find('None').click()
    await user.should_see('Metabolites')
    user.find('All').click()
    await user.should_see('Metabolites')
    user.find('Default').click()
    await user.should_see('Metabolites')


async def _select(user, pred, kind=ui.select, tries=50):
    import asyncio
    for _ in range(tries):
        try:
            found = [s for s in user.find(kind).elements if pred(s)]
        except AssertionError:          # none of that kind on the page yet
            found = []
        if found:
            return found[0]
        await asyncio.sleep(0.05)
    raise AssertionError(f'{kind.__name__} not found')


async def _engine(user, category):
    """Switch the engine and return the rebuilt sheet's sequence picker."""
    await user.should_see('Engine')
    engine = await _select(user, lambda s: 'FID-A' in s.options and 'MRSCloud' in s.options)
    engine.value = category
    await _select(user, lambda s: 'FID-A' in s.options and s.value == category and s is not engine)
    return await _select(user, lambda s: 'Spin Echo train' in s.options)


async def test_sequence_panel_opens(user: User) -> None:
    await _open(user)
    user.find('Skip').click()
    await user.should_see('Engine')
    user.find(marker='sequence-panel').click()
    await user.should_see('Sequence designer')


async def test_unsupported_sequences_are_greyed(user: User) -> None:
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'Vespa')
    disabled = {seq._values[i] for i, o in enumerate(seq.props['options']) if o.get('disable')}
    assert 'sLASER' in disabled and 'MEGA-PRESS' in disabled
    assert 'PRESS' not in disabled and 'STEAM' not in disabled


async def test_designer_saves_and_selects_the_design(user: User, tmp_path, monkeypatch) -> None:
    # Vespa PRESS: a standard refocusing pulse in the designer, Save -> the .seq is selected in the
    # sheet's file field and Vespa runs it as 'PRESS shaped' with the pulse from the file
    monkeypatch.setenv('BASISREMY_SEQUENCES_DIR', str(tmp_path))
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'Vespa')
    seq.value = 'PRESS'
    await user.should_see(marker='param:Tau_1')   # rebuilt PRESS sheet (echo split shown)
    te = user.find(marker='param:TE').elements.pop()
    te.value = '30'
    user.find(marker='sequence-panel').click()
    await user.should_see('Sequence designer')
    refoc = await _select(user, lambda s: 'standard:sinc-ref' in s.options and s.value == 'ideal')
    refoc.value = 'standard:sinc-ref'
    await _select(user, lambda s: 'standard:sinc-ref' in s.options
                  and s.value == 'standard:sinc-ref' and s is not refoc)
    await user.should_see('Duration [ms]')
    user.find(marker='designer-save').click()
    saved = await _select(user, lambda s: any(str(k).endswith('.seq') for k in s.options)
                          and str(s.value).endswith('.seq'))
    assert str(saved.value).startswith(str(tmp_path))
    await user.should_see('Runs as given.')
    # the timings now come from the file; MRSCloud runs a PRESS design too
    assert 'readonly' in user.find(marker='param:TE').elements.pop().props
    engine = await _select(user, lambda s: 'FID-A' in s.options and 'MRSCloud' in s.options)
    assert 'cannot run' not in engine.options['MRSCloud']
    # a second design the engine cannot run (Vespa has no sLASER): the first stays selected,
    # as it stays simulated (the field went blank while the old design ran on)
    first = saved.value
    user.find(marker='sequence-panel').click()
    await user.should_see('Sequence designer')
    kind = await _select(user, lambda s: 'sLASER' in s.options and s.value == 'PRESS')
    kind.value = 'sLASER'
    await user.should_see('Duration [ms]')
    user.find(marker='designer-save').click()
    await user.should_see('pick an engine that runs it')
    kept = await _select(user, lambda s: any(str(k).endswith('.seq') for k in s.options)
                         and str(s.value).endswith('.seq'))
    assert kept.value == first


async def test_engine_sampling_under_advanced(user: User, tmp_path, monkeypatch) -> None:
    # spant runs a sinc-ref design as PRESS shaped: its pulse sampling and carrier positions sit
    # folded under 'Advanced' in Engine settings, filled with the recommended values
    monkeypatch.setenv('BASISREMY_SEQUENCES_DIR', str(tmp_path))
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'Spant')
    seq.value = 'PRESS'
    await user.should_see('TE [ms]')
    user.find(marker='param:TE').elements.pop().value = '30'
    await user.should_not_see(marker='advanced')                # ideal PRESS: nothing to sample
    user.find(marker='sequence-panel').click()
    await user.should_see('Sequence designer')
    refoc = await _select(user, lambda s: 'standard:sinc-ref' in s.options and s.value == 'ideal')
    refoc.value = 'standard:sinc-ref'
    await user.should_see('Duration [ms]')
    user.find(marker='designer-save').click()
    await user.should_see('Advanced')
    for key, value in (('Pulse_Step', '100'), ('Carrier_Positions', '10')):
        field = user.find(marker=f'param:{key}').elements.pop()
        assert field.value == value and 'br-v-rec' in field.classes
    # the reason, not "spant default": the design's file turns the sheet's other advice off
    tips = [t.text for t in user.find(ui.tooltip).elements]
    assert any(t.startswith("Recommended: spant's own 100 µs") for t in tips), tips
    assert any(t.startswith("Recommended: spant's own: 10 over") for t in tips), tips


@pytest.mark.requires_octave_runtime       # FID-A: without an Octave runtime the engine does not switch
async def test_echo_split_recommended_from_te(user: User) -> None:
    # FID-A ideal PRESS: typing TE fills the echo split (TE/2) as a recommendation
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'FID-A')
    seq.value = 'PRESS'
    await user.should_see('TE2 (second echo) [ms]')
    te = user.find(marker='param:TE').elements.pop()
    assert 'br-v-missing' in te.classes
    te.value = '30'
    split = user.find(marker='param:TE2').elements.pop()
    assert split.value == '15' and 'br-v-rec' in split.classes
    assert 'br-v-user' in te.classes


@pytest.mark.requires_octave_runtime       # FID-A: without an Octave runtime the engine does not switch
async def test_arbitrary_phase_shows_its_phase(user: User) -> None:
    # FID-A pulse-acquire: the 'Arbitrary phase' variant has one input, the phase (the designer
    # has no pulse-acquire, so the sheet is the only place for it)
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'FID-A')
    seq.value = 'Pulse-acquire'
    variant = await _select(user, lambda s: 'Arbitrary phase' in s.options)
    await user.should_not_see(marker='param:Pulse_Phase')
    variant.value = 'Arbitrary phase'
    await user.should_see('Pulse phase [deg]')
    assert user.find(marker='param:Pulse_Phase').elements.pop().value == '0'


def test_designer_labels_header_pulse_and_steam_echo() -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from basisremy.gui.sequence_dialog import _source_label, draw_timeline
    assert _source_label('/x/pulses/header_VoxPul1_b09150d7.exc') == 'From header: VoxPul1'
    assert _source_label('/x/my_pulse.exc') == 'From my_pulse.exc'
    ev = [{'role': 'exc', 'centre_ms': 0.0, 'dur_ms': 0.0, 'pulse': None}]
    for echo, te, want in [(13.0, 3.0, 'echo at 13 ms (TE 3 + TM 10)'), (35.0, 35.0, 'echo, TE 35 ms')]:
        fig, ax = plt.subplots()
        draw_timeline(ax, {'events': ev, 'echo_ms': echo, 'te': te})
        assert want in [t.get_text() for t in ax.texts]
        plt.close(fig)


def test_timeline_draws_an_asymmetric_excitation_from_its_start() -> None:
    """The event centre is the pulse's reference point (its peak for an excitation): the
    envelope starts that far before it, and a symmetric 180 is centred."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from basisremy.core.pulse_library import universal
    from basisremy.core.pulseq import rf_centre_s
    from basisremy.gui.sequence_dialog import draw_timeline
    ev = [{'role': 'exc', 'centre_ms': 0.0, 'dur_ms': 7.2, 'pulse': 'standard:universal-exc'},
          {'role': 'ref', 'centre_ms': 17.5, 'dur_ms': 7.0, 'pulse': 'standard:sinc-ref'}]
    fig, ax = plt.subplots()
    draw_timeline(ax, {'events': ev, 'echo_ms': 35.0, 'te': 35.0})
    starts = sorted(c.get_paths()[0].vertices[:, 0].min() for c in ax.collections)
    lead = rf_centre_s(universal('exc').waveform[:, 1], 7.2 / 256, 'exc')
    assert lead > 3.6 + 1.0                                     # its peak is well after its middle
    assert starts[0] == pytest.approx(-lead, abs=0.03) and starts[1] == pytest.approx(14.0, abs=0.03)
    plt.close(fig)


def test_designer_works_on_a_copy_of_the_active_design() -> None:
    """Cancel discards the dialog's edits: the copy it opens with shares nothing with the design
    the sheet uses (a TM typed and cancelled reached the next engine's sheet)."""
    from types import SimpleNamespace
    from basisremy.core import sequence_design as sd
    from basisremy.gui.sequence_dialog import _seed
    active = sd.recommend('STEAM', 20.0, {'Samples': 2048, 'Bandwidth': 4000, 'Bfield': 2.89})
    app = SimpleNamespace(seq_file='s.seq', _design=active, BasisREMY=SimpleNamespace(
        backend=SimpleNamespace(optional_params={}, mandatory_params={})))
    copy = _seed(app)
    copy.timing['TM'] = 20.0
    copy.rec['TM'] = 'edited'
    copy.scheme['A'] = (1.9,)
    assert active.timing['TM'] == 10.0 and active.rec['TM'] != 'edited' and not active.scheme


def test_removing_a_design_leaves_no_unfillable_blank() -> None:
    """MRSCloud MEGA: Edit Tp is spliced in after start-up; dropping a design set it to None,
    and Simulate stayed blocked on a field the sheet has no row for."""
    from types import SimpleNamespace
    from basisremy.core.basisremy import BasisREMY
    from basisremy.gui.parameter_sheet import _drop_file
    br = BasisREMY()
    br.set_backend('MRSCloud')
    b = br.backend
    b.mandatory_params.update({'Sequence': 'MEGA', 'System': 'Siemens', 'Localization': 'PRESS'})
    b.get_params_for_mode()
    b.mandatory_params['Edit Tp'] = 20.0                       # as a design sets it
    app = SimpleNamespace(BasisREMY=br, _plan=SimpleNamespace(values={'Edit Tp': 20.0}),
                          seq_file='d.seq', _design=object())
    _drop_file(app)
    assert b.get_params_for_mode()['Edit Tp'] == b._edit_params['Edit Tp']


def test_export_name_rounds_the_field() -> None:
    from basisremy.gui.export_dialog import _default_basename
    assert _default_basename({'Sequence': 'PRESS', 'TE': 35, 'Bfield': 2.894812}) == 'PRESS_TE35_2.9T'
    assert _default_basename({'Sequence': 'STEAM', 'TE': 3, 'Bfield': 14.0918}) == 'STEAM_TE3_14.1T'


async def test_a_deleted_picker_does_not_block_the_others(user: User) -> None:
    """A picker deleted while open (page rebuilt or reloaded) stayed 'active' for good, and
    every later file dialog returned at once."""
    from basisremy.gui.local_file_picker import LocalFilePicker
    await _open(user)
    with user.client.layout:
        picker = LocalFilePicker('~', title='t')
        picker.open()
    assert LocalFilePicker.active() is picker
    picker.delete()
    assert LocalFilePicker.active() is None


def test_replacing_a_folder_export_touches_only_its_files(tmp_path) -> None:
    """Export into a folder with an earlier export left the old metabolite files there (FSL-MRS
    reads every .json in it); replacing removes the files its sidecar names and the sidecar,
    nothing else (every file of the format's extension used to go: notes.txt, a MATLAB .mat)."""
    import json
    from basisremy.gui.export_dialog import _old_basis_files

    def sidecar(path, fmt, names):
        path.write_text(json.dumps({'export_format': fmt, 'metabolites': names}))

    old = tmp_path / 'jmrui'
    (old / 'sub').mkdir(parents=True)
    for name in ('NAA.txt', 'GABA (DIFF).txt', 'notes.txt', 'README', 'sub/Cr.txt'):
        (old / name).write_text('x')
    (tmp_path / 'secret.txt').write_text('x')
    sidecar(old / 'basis_sidecar.json', 'jmrui_txt', ['NAA', 'GABA (DIFF)', 'Cr', '../secret'])
    got = _old_basis_files(str(old) + os.sep)
    assert [os.path.relpath(p, tmp_path) for p in got] == [
        os.path.join('jmrui', n) for n in ('GABA (DIFF).txt', 'NAA.txt', 'basis_sidecar.json')]

    fsl = tmp_path / 'fsl'                                   # FSL-MRS: the sidecar is beside
    fsl.mkdir()
    for name in ('NAA.json', 'mine.json'):
        (fsl / name).write_text('{}')
    sidecar(tmp_path / 'fsl_sidecar.json', 'fsl_json', ['NAA'])
    assert {os.path.basename(p) for p in _old_basis_files(str(fsl))} == {'NAA.json', 'fsl_sidecar.json'}

    spin = tmp_path / 'spin'                                 # SpinWizard: extension-less FIDs
    spin.mkdir()
    for name in ('NAA', 'README'):
        (spin / name).write_text('0.5 0.1\n')
    sidecar(spin / 'basis_sidecar.json', 'spinwizard', ['NAA'])
    assert {os.path.basename(p) for p in _old_basis_files(str(spin))} == {'NAA', 'basis_sidecar.json'}

    plain = tmp_path / 'plain'                               # no sidecar: not an export's folder
    plain.mkdir()
    (plain / 'data.mat').write_text('x')
    sidecar(tmp_path / 'plain_sidecar.json', 'lcmodel_basis', ['data'])   # of plain.basis
    assert _old_basis_files(str(plain)) == []
    assert _old_basis_files(str(tmp_path / 'none')) == []


def test_removing_a_design_clears_it_from_every_engine(tmp_path) -> None:
    """The design was applied to each engine visited; removing it cleaned only the active one,
    and switching back simulated the removed design (Path to Pulse = design.seq#ref)."""
    from types import SimpleNamespace
    from basisremy.core import sequence_design as sd
    from basisremy.core.basisremy import BasisREMY
    from basisremy.gui.parameter_sheet import _drop_file
    br = BasisREMY()
    d = sd.recommend('PRESS', 35.0, {'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0})
    d.pulses['ref'] = {'source': 'standard:universal-ref', 'dur': 7.0}
    path = sd.write_seq(d, str(tmp_path / 'd.seq'))
    sd.apply(br, sd.read_design(path, 3.0), path, 'FID-A')                   # FidaPressShaped
    fida = br.backend
    assert str(fida.mandatory_params['Path to Pulse']).startswith(path)
    pl = sd.apply(br, sd.read_design(path, 3.0), path, 'FSL-MRS')
    app = SimpleNamespace(BasisREMY=br, _plan=pl, seq_file=path, _design=d, _user_set=set())
    _drop_file(app)
    assert br.backend.optional_params['Custom Sequence'] is None
    assert fida.mandatory_params['Path to Pulse'] == fida._defaults[0]['Path to Pulse']
    assert fida.mandatory_params['RefTp'] == fida._defaults[0]['RefTp']
    assert 'Path to Pulse' not in br.from_file.get(fida.name, {})


def test_removing_a_design_brings_back_the_headers_te(tmp_path) -> None:
    """A design's TE replaced the header's and stayed, marked as from the file, after the
    design was removed."""
    from types import SimpleNamespace
    from basisremy.core import sequence_design as sd
    from basisremy.core.basisremy import BasisREMY
    from basisremy.gui.parameter_sheet import _drop_file
    from tests.remy.test_readers import _write_rda
    br = BasisREMY('FSL-MRS')
    br.apply_remy(br.runREMY(import_fpath=_write_rda(tmp_path / 's.rda')))      # TE 30
    path = sd.write_seq(sd.recommend('PRESS', 35.0, {'Samples': 512, 'Bandwidth': 2000,
                                                     'Bfield': 2.89}), str(tmp_path / 'd.seq'))
    pl = sd.apply(br, sd.read_design(path, 2.89), path, 'FSL-MRS')
    assert float(br.backend.mandatory_params['TE']) == 35.0
    app = SimpleNamespace(BasisREMY=br, _plan=pl, seq_file=path, _design=None, _user_set=set())
    _drop_file(app)
    assert float(br.backend.mandatory_params['TE']) == 30.0
    assert float(br.from_file['FSL-MRS']['TE']) == 30.0


def test_format_switch_keeps_the_name() -> None:
    """Switching format replaced '.9T' of 'PRESS_TE30_2.9T' as if it were an extension."""
    from basisremy.gui.export_dialog import _with_extension
    assert _with_extension('out/PRESS_TE30_2.9T', '') == 'out/PRESS_TE30_2.9T'
    assert _with_extension('out/PRESS_TE30_2.9T', '.mat') == 'out/PRESS_TE30_2.9T.mat'
    assert _with_extension('out/PRESS_TE30_2.9T.mat', '.basis') == 'out/PRESS_TE30_2.9T.basis'
    assert _with_extension('out/PRESS_TE30_2.9T.basis', '') == 'out/PRESS_TE30_2.9T'


def test_default_export_dir_is_visible() -> None:
    # exports used to land in ./output under the hidden ~/.basisremy the GUI runs in
    from basisremy.gui.export_dialog import default_export_dir
    assert default_export_dir() == os.path.join(os.path.expanduser('~'), 'BasisREMY', 'output')


async def test_starts_on_fsl_mrs_with_default_metabolites(user: User) -> None:
    # 0.2.1: the app opened on FSL-MRS with no metabolite ticked, so Simulate stayed disabled
    await _open(user)
    user.find('Skip').click()
    engine = await _select(user, lambda s: 'FID-A' in s.options and 'MRSCloud' in s.options)
    assert engine.value == 'FSL-MRS'
    await user.should_see('Metabolites')
    ticked = [c for c in user.find(ui.checkbox).elements if c.value]
    assert len(ticked) >= 15


@pytest.fixture
def apps(monkeypatch):
    """The BasisREMYApp instances the page builds (to look at state the page does not print)."""
    cls = build_page.__globals__['BasisREMYApp']      # the class this module's build_page uses
    made, init = [], cls.__init__

    def spy(self, *args, **kwargs):
        init(self, *args, **kwargs)
        made.append(self)
    monkeypatch.setattr(cls, '__init__', spy)
    return made


async def _fill_press(user, apps):
    """Skip the file, pick PRESS on the start engine (FSL-MRS) and fill the scan values."""
    await _open(user)
    user.find('Skip').click()
    seq = await _select(user, lambda s: 'Spin Echo train' in s.options or 'PRESS' in s.options
                        and 'STEAM' in s.options)
    seq.value = 'PRESS'
    await user.should_see('Simulate basis set')
    app = apps[-1]
    for key, value in (('TE', '30'), ('Bfield', '3'), ('Center Freq', '127.73'),
                       ('Samples', '512'), ('Bandwidth', '2000')):
        app._update_param(key, value)
    return app


async def test_simulate_says_what_is_missing(user: User, apps) -> None:
    await _open(user)
    user.find('Skip').click()
    await user.should_see('Simulate basis set')
    app = apps[-1]
    assert not app.simulate_button.enabled
    assert app._sim_reason.text.startswith('Missing or not a number:')
    app = await _fill_press(user, apps)
    assert app.simulate_button.enabled and app._sim_reason.text == ''
    app._update_param('TE', 'abc')
    assert not app.simulate_button.enabled and app._sim_reason.text.startswith('Missing or not a number:')
    app._update_param('TE', '30')
    app._update_param('Samples', 'abc')                 # named as on the sheet
    assert app._sim_reason.text == 'Missing or not a number: Points'


async def test_a_closed_page_stops_its_simulation(user: User, apps) -> None:
    """Browser mode: a reload or a closed tab builds a new app; the old page's run must stop
    (it ran on, could not be cancelled, and a second Simulate ran beside it)."""
    import threading
    await _open(user)
    app = apps[-1]
    app._sim_thread = threading.Thread(target=app._sim_stop_event.wait, daemon=True)
    app._sim_thread.start()
    user.client.delete()
    app._sim_thread.join(2.0)
    assert app._sim_stop_event.is_set() and not app._sim_thread.is_alive()


async def test_a_file_that_does_not_read_leaves_no_old_values(user: User, apps, tmp_path) -> None:
    """After 'Could not read file' the previous scan's values stayed on the sheet as this file's
    and Parameters stayed open."""
    app = await _fill_press(user, apps)
    app.BasisREMY.from_file['FSL-MRS'] = {'TE': 30}          # as a read file leaves it
    junk = tmp_path / 'junk.dat'
    junk.write_bytes(b'not a spectroscopy file')
    app.selected_file = str(junk)
    with user.client.layout:                                  # notify() needs the page
        await app._process_file()
    assert not app._step_unlocked['params'] and app.BasisREMY.from_file == {}
    assert app.BasisREMY.backend.mandatory_params.get('TE') in (None, '')


async def test_clearing_the_data_file_resets_the_sheet(user: User, apps, tmp_path) -> None:
    """Clear (x) on the data file left the removed scan's values on the sheet."""
    from tests.remy.test_readers import _write_rda
    await _open(user)
    app = apps[-1]
    app.selected_file = _write_rda(tmp_path / 's.rda')             # TE 30
    with user.client.layout:
        await app._process_file()
        assert float(app.BasisREMY.backend.mandatory_params['TE']) == 30.0
        app._clear_file()
    assert app.selected_file is None and app.BasisREMY.from_file == {}
    assert app.BasisREMY.backend.mandatory_params.get('TE') in (None, '')


async def test_clearing_the_data_file_keeps_the_sequence_file(user: User, apps, tmp_path) -> None:
    from basisremy.core import sequence_design as sd
    from tests.remy.test_readers import _write_rda
    await _open(user)
    app = apps[-1]
    path = sd.write_seq(sd.recommend('PRESS', 35.0, {'Samples': 512, 'Bandwidth': 2000,
                                                     'Bfield': 2.89}), str(tmp_path / 'a.seq'))
    app.seq_file = path
    app.selected_file = _write_rda(tmp_path / 'b.rda')             # TE 30
    with user.client.layout:
        await app._process_file()
        app._clear_file()
    assert app.seq_file and app._plan is not None
    assert float(app.BasisREMY.backend.mandatory_params['TE']) == 35.0


async def test_a_design_from_another_scan_is_flagged(user: User, apps, tmp_path) -> None:
    """A design saved for scan A was applied to scan B as it was: B's header TE gave way to the
    design's with no word. It stays (one .seq may serve a whole protocol), with a warning."""
    from basisremy.core import sequence_design as sd
    from tests.remy.test_readers import _write_rda
    await _open(user)
    app = apps[-1]
    path = sd.write_seq(sd.recommend('PRESS', 35.0, {'Samples': 512, 'Bandwidth': 2000,
                                                     'Bfield': 2.89}), str(tmp_path / 'a.seq'))
    app.seq_file = path
    app.selected_file = _write_rda(tmp_path / 'b.rda')             # TE 30
    with user.client.layout:
        await app._process_file()
    await user.should_see('TE 35 ms, this scan 30 ms')


async def test_results_stay_until_a_parameter_changes(user: User, apps, monkeypatch) -> None:
    """Looking at the sheet keeps the basis set; changing a value locks the results step, and the
    export still carries the parameters the basis set was simulated with."""
    import asyncio
    import numpy as np
    app = await _fill_press(user, apps)
    backend = app.BasisREMY.backend
    seen = {}

    def fake(params, progress_callback=None, stop_event=None):
        seen.update(params)
        return {'NAA': np.exp(-np.arange(512) / 100.0).astype(complex)}
    monkeypatch.setattr(backend, 'run_simulation', fake)
    user.find('Simulate basis set').click()
    app._build_tab2()                    # a deferred sheet rebuild may land after the click (CI)
    for _ in range(600):                 # rendering the results takes seconds on a slow runner
        if app._basis_set_valid:
            break
        await asyncio.sleep(0.05)
    assert app._basis_set_valid and float(seen['TE']) == 30
    app._goto('params')
    await asyncio.sleep(0.1)
    app.validate_inputs()
    assert app._basis_set_valid and app._step_unlocked['sim']       # only looked at the sheet
    app._update_param('TE', '35')
    assert not app._basis_set_valid and not app._step_unlocked['sim']
    assert float(app._sim_params['TE']) == 30                       # what the basis set is


async def test_run_in_docker_switch(user: User, apps, monkeypatch) -> None:
    """'Run in Docker' sets every runtime to Docker and closes the open Octave sessions; with no
    Docker running it warns and stays off."""
    import asyncio
    from basisremy.core import octave_manager as om
    for v in om.RUNTIME_VARS:
        monkeypatch.delenv(v, raising=False)
    running = {'docker': False}
    monkeypatch.setattr(om.OctaveManager, 'check_docker_availability',
                        lambda self: running['docker'])
    await _open(user)
    app = apps[-1]
    switch = user.find(ui.switch).elements.pop()
    switch.value = True
    await user.should_see('Docker is not running. Start Docker, then switch this on again.')
    assert not switch.value and not om.docker_mode()

    class Session:
        closed = False

        def exit(self):
            self.closed = True
    session = Session()
    fida = app.BasisREMY.backends[app.BasisREMY.categories['FID-A'][0]]
    fida.octave = session
    running['docker'] = True
    switch.value = True
    for _ in range(100):
        if om.docker_mode():
            break
        await asyncio.sleep(0.05)
    assert om.docker_mode() and switch.value and session.closed and fida.octave is None
    switch.value = False
    for _ in range(100):
        if not om.docker_mode():
            break
        await asyncio.sleep(0.05)
    assert not any(v in os.environ for v in om.RUNTIME_VARS)


async def test_simulate_warns_when_docker_stopped(user: User, apps, monkeypatch) -> None:
    """With 'Run in Docker' on and no Docker running, Simulate says so and starts nothing."""
    from basisremy.core import octave_manager as om
    for v in om.RUNTIME_VARS:
        monkeypatch.setenv(v, 'docker')
    monkeypatch.setattr(om.OctaveManager, 'check_docker_availability', lambda self: False)
    await _open(user)
    user.find('Skip').click()
    seq = await _engine(user, 'Spant')
    seq.value = 'PRESS'
    await user.should_see('Simulate basis set')
    app = apps[-1]
    for key, value in (('TE', '30'), ('Bfield', '3'), ('Center Freq', '127.73'),
                       ('Samples', '512'), ('Bandwidth', '2000')):
        app._update_param(key, value)
    assert app.simulate_button.enabled, app._sim_reason.text
    user.find('Simulate basis set').click()
    await user.should_see("'Run in Docker' is on, but Docker is not running.")
    assert app._sim_thread is None
