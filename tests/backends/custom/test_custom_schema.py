"""CustomSLaser parseREMY: header voxel sizes (mm) reach the simulation in cm."""

from basisremy.backends.custom_backends import CustomSLaser


def test_parse_remy_voxel_mm_to_cm():
    b = CustomSLaser()
    mandatory, _ = b.parseREMY({'LeftRightSize': 30, 'AnteriorPosteriorSize': 20.0,
                                'ExcitationFlipAngle': 90})
    assert mandatory['thkX'] == 3.0
    assert mandatory['thkY'] == 2.0
    # FOV and the refocusing flip angle are not header values: None keeps the defaults
    assert mandatory['fovX'] is None and mandatory['fovY'] is None
    assert mandatory['Flip Angle'] is None


def test_parse_remy_missing_sizes_stay_blank():
    mandatory, _ = CustomSLaser().parseREMY({})
    assert mandatory['thkX'] is None and mandatory['thkY'] is None


def test_jbss_own_defaults():
    """jbss d3d6288 as published: its suggested inversion point (B1max a word, a number
    picks another point), centre 2.02 ppm, and the spin systems its generator writes."""
    b = CustomSLaser()
    assert b.mandatory_params['B1max'] == 'suggested point'
    assert b.words == {'B1max': 'suggested point'}
    assert b.mandatory_params['Sim Centre (ppm)'] == 2.02
    assert 'Bet' not in b.metabs
    assert b.metabs['Ace'] is False and b.metabs['hTau'] is False


def test_suggested_point_reaches_octave_as_zero(monkeypatch):
    """The word becomes 0 for jbss_loadRFwaveform (its suggested point); a number is passed on."""
    import pytest

    class Stop(Exception):
        pass

    seen = []

    class FakeOctave:
        def feval(self, name, *args, **kwargs):
            seen.append(args[5])               # B1max
            raise Stop

    b = CustomSLaser()
    monkeypatch.setattr(b, 'setup_octave_paths', lambda: None)
    monkeypatch.setattr(b, '_stage_into_workdir', lambda path: path)
    b.octave = FakeOctave()
    params = {**b.mandatory_params, 'System': 'Philips', 'Samples': 2048, 'Bandwidth': 2000,
              'Bfield': 3.0, 'TE': 35, 'Path to Pulse': 'pulse.txt'}
    for value, expected in (('Suggested point', 0.0), ('9.5', 9.5)):
        with pytest.raises(Stop):
            b.run_simulation({**params, 'B1max': value})
        assert seen[-1] == expected
