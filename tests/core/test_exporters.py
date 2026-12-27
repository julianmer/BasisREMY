####################################################################################################
#                                       test_exporters.py                                          #
####################################################################################################
#                                                                                                  #
# Purpose: Unit tests for core/exporters.py — the unified basis-set writer.                        #
#          Each export format gets a smoke test that verifies:                                     #
#            • the file/directory is actually created,                                             #
#            • format-specific structural markers are present,                                     #
#            • the reproducibility sidecar JSON is written next to it,                             #
#            • MRSCloud-style params (no Bfield / Center Freq, only Field Strength)                #
#              produce a sensible header (γ·B0 fallback path).                                     #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))

from basisremy.core.exporters import (
    export,
    SUPPORTED_FORMATS,
    _make_header,
    _b0_from_params,
)


# ----------------------------------------------------------------- fixtures
def _synthetic_basis(npts: int = 64) -> dict[str, np.ndarray]:
    """Two metabolites: NAA at 2 ppm, Cr at 3 ppm (using a fake bandwidth/cf)."""
    t = np.arange(npts) / 2000.0  # dwell from BW=2000 Hz
    # arbitrary distinct decaying complex sinusoids
    naa = (np.exp(1j * 2 * np.pi * 50 * t) * np.exp(-t * 5)).astype(np.complex128)
    cr  = (np.exp(1j * 2 * np.pi * 100 * t) * np.exp(-t * 5)).astype(np.complex128)
    return {'NAA': naa, 'Cr': cr}


_PARAMS_MRSCLOUD = {
    # MRSCloud-style: no Bfield, no Center Freq — only Field Strength.
    'Field Strength': '3T',
    'Bandwidth':      2000,
    'Samples':        64,
    'TE':             35,
    'Sequence':       'UnEdited',
    'Nucleus':        '1H',
}

_PARAMS_LEGACY = {
    # Legacy backends still pass Bfield + Center Freq explicitly.
    'Bfield':       3.0,
    'Center Freq':  127.7,
    'Bandwidth':    2000,
    'Samples':      64,
    'TE':           35,
    'Sequence':     'PRESS',
    'Nucleus':      '1H',
    'Linewidth':    1.0,
}


# ----------------------------------------------------------------- header
class TestMakeHeader:

    def test_field_strength_only(self):
        """MRSCloud-style: only `Field Strength` → cf derived via γ·B0."""
        hdr = _make_header(
            {'Field Strength': '7T', 'Bandwidth': 4000, 'Samples': 64},
            _synthetic_basis(),
        )
        assert hdr['centralFrequency'] == pytest.approx(42.577 * 7.0, rel=1e-3)
        assert hdr['bandwidth'] == 4000.0
        assert hdr['points'] == 64
        assert hdr['nucleus'] == '1H'

    def test_bfield_only(self):
        hdr = _make_header({'Bfield': 1.5, 'Bandwidth': 2000}, _synthetic_basis())
        assert hdr['centralFrequency'] == pytest.approx(42.577 * 1.5, rel=1e-3)

    def test_explicit_center_freq_mhz(self):
        hdr = _make_header({'Center Freq': 297.2, 'Bandwidth': 4000}, _synthetic_basis())
        assert hdr['centralFrequency'] == pytest.approx(297.2)

    def test_explicit_center_freq_hz(self):
        """Heuristic: a value > 1000 is interpreted as Hz."""
        hdr = _make_header({'Center Freq': 297.2e6, 'Bandwidth': 4000}, _synthetic_basis())
        assert hdr['centralFrequency'] == pytest.approx(297.2)

    def test_missing_physics_raises(self):
        """No bandwidth / no field strength: refuse instead of guessing 3 T."""
        with pytest.raises(ValueError, match='Bandwidth'):
            _make_header({'Bfield': 3.0}, _synthetic_basis())
        with pytest.raises(ValueError, match='field strength'):
            _make_header({'Bandwidth': 2000}, _synthetic_basis())

    def test_points_follow_the_data(self):
        """The header describes the FIDs written, not the 'Samples' setting."""
        hdr = _make_header({'Bfield': 3.0, 'Bandwidth': 2000, 'Samples': 4096},
                           _synthetic_basis(64))
        assert hdr['points'] == 64

    def test_empty_basis_raises(self):
        with pytest.raises(ValueError):
            _make_header({}, {})

    def test_garbage_te(self):
        """Non-numeric TE shouldn't crash the header."""
        hdr = _make_header({'TE': 'oops', 'Bandwidth': 2000, 'Bfield': 3.0},
                           _synthetic_basis())
        assert hdr['echotime'] is None


# ----------------------------------------------------------------- B0 helper
class TestB0FromParams:

    def test_bfield_wins(self):
        assert _b0_from_params({'Bfield': 7.0, 'Field Strength': '3T'}) == 7.0

    def test_field_strength_string(self):
        assert _b0_from_params({'Field Strength': '1.5T'}) == 1.5

    def test_field_strength_no_t_suffix(self):
        assert _b0_from_params({'Field Strength': '7'}) == 7.0

    def test_center_freq_back_derives(self):
        b0 = _b0_from_params({'Center Freq': 297.2})
        assert b0 == pytest.approx(7.0, rel=1e-2)

    def test_missing_raises(self):
        with pytest.raises(ValueError):
            _b0_from_params({})

    def test_placeholders_raise(self):
        with pytest.raises(ValueError):
            _b0_from_params({'Bfield': 'Select option',
                             'Field Strength': 'missing input'})


# ----------------------------------------------------------------- formats
@pytest.fixture(params=[_PARAMS_MRSCLOUD, _PARAMS_LEGACY],
                ids=['mrscloud_style', 'legacy_style'])
def params(request):
    return request.param


class TestExportFormats:

    @pytest.mark.parametrize('fmt', SUPPORTED_FORMATS)
    def test_other_nuclei_are_not_exported_yet(self, tmp_path, fmt):
        """The toolbox's writers label every set 1H at 4.65 ppm: a 31P set is refused, and
        nothing is written."""
        with pytest.raises(ValueError, match='Export of 31P basis sets is not available yet'):
            export(_synthetic_basis(), str(tmp_path / 'out'), fmt,
                   {**_PARAMS_LEGACY, 'Bfield': 7.0, 'Center Freq': 120.645, 'Nucleus': '31P'})
        assert not os.listdir(tmp_path)

    def test_lcmodel_basis(self, tmp_path, params):
        out = export(_synthetic_basis(), str(tmp_path / 'basis.basis'),
                     'lcmodel_basis', params)
        assert os.path.exists(out)
        with open(out) as f:
            text = f.read()
        assert ' $SEQPAR' in text
        assert ' $BASIS1' in text
        # basic writes a $NMUSED fitting-defaults block + a $BASIS block per metab
        assert ' $NMUSED' in text
        assert text.count(' $BASIS\n') == 2
        assert "ID = 'NAA'" in text
        assert "ID = 'Cr'" in text
        # sidecar
        sidecar = tmp_path / 'basis_sidecar.json'
        assert sidecar.exists()
        sc = json.loads(sidecar.read_text())
        assert sc['export_format'] == 'lcmodel_basis'
        assert set(sc['metabolites']) == {'NAA', 'Cr'}

    def test_lcmodel_basis_holds_the_spectrum(self, tmp_path):
        """A .basis data block is the spectrum (LCModel, FSL-MRS and spant read it so):
        read back, it gives the FIDs that went in."""
        import importlib.util
        from basisremy.core.exporters import _basic_writers_dir
        basis = _synthetic_basis()
        out = export(basis, str(tmp_path / 'basis.basis'), 'lcmodel_basis', _PARAMS_LEGACY)
        reader = os.path.join(os.path.dirname(_basic_writers_dir()), 'readers', 'read_lcmodel.py')
        spec = importlib.util.spec_from_file_location('basic_read_lcmodel', reader)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cores = {c['name']: c for c in mod.read_lcmodel_basis(out)}
        for name, fid in basis.items():
            back = np.asarray(cores[name]['fid']).ravel()[:fid.size]
            np.testing.assert_allclose(back, fid, rtol=1e-6, atol=1e-6)

    def test_lcmodel_raw_folder(self, tmp_path, params):
        out_dir = tmp_path / 'raw'
        out = export(_synthetic_basis(), str(out_dir), 'lcmodel_raw', params)
        assert os.path.isdir(out)
        for name in ('NAA', 'Cr'):
            fp = out_dir / f'{name}.raw'   # basic writes lowercase .raw
            assert fp.exists(), f'{name}.raw missing'
            assert ' $NMID' in fp.read_text()
        assert (out_dir / 'basis_sidecar.json').exists()

    def test_jmrui_txt_folder(self, tmp_path, params):
        out_dir = tmp_path / 'jmrui'
        export(_synthetic_basis(), str(out_dir), 'jmrui_txt', params)
        for name in ('NAA', 'Cr'):
            fp = out_dir / f'{name}.txt'
            assert fp.exists()
            text = fp.read_text()
            assert 'PointsInDataset: 64' in text
            assert 'SamplingInterval' in text
            # B0 must be > 0 even for MRSCloud-style params (was the bug!)
            for line in text.splitlines():
                if line.startswith('MagneticField:'):
                    val = float(line.split(':', 1)[1].strip())
                    assert val > 0, "MagneticField must be derived from Field Strength fallback"

    def test_fsl_json_folder(self, tmp_path, params):
        out_dir = tmp_path / 'fsl'
        export(_synthetic_basis(), str(out_dir), 'fsl_json', params)
        # basic FSL-MRS writer produces one <metab>.json per metabolite, each
        # holding a 'basis' block (real/imag FID) and a 'meta' block.
        # FSL-MRS reads every .json in the folder as a basis function, so the
        # sidecar sits beside the folder
        json_files = list(out_dir.glob('*.json'))
        assert {f.stem for f in json_files} == {'NAA', 'Cr'}
        assert (tmp_path / 'fsl_sidecar.json').exists()
        export(_synthetic_basis(), str(tmp_path / 'PRESS_TE30_2.9T'), 'fsl_json', params)
        assert (tmp_path / 'PRESS_TE30_2.9T_sidecar.json').exists()      # not 'PRESS_TE30_2_...'
        for f in json_files:
            payload = json.loads(f.read_text())
            assert 'basis' in payload
            b = payload['basis']
            assert 'basis_re' in b and 'basis_im' in b
            assert b['basis_name'] in {'NAA', 'Cr'}
            # FSL-MRS reads basis_centre as the spectrometer frequency in MHz
            assert b['basis_centre'] == pytest.approx(_make_header(params, _synthetic_basis())['centralFrequency'])

    def test_osprey_mat(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        # 512 points: the writer fits Cr's singlet, which needs more than a handful
        out = export(_synthetic_basis(512), str(tmp_path / 'basis.mat'),
                     'osprey_mat', {**params, 'Samples': 512})
        assert os.path.exists(out)
        loaded = scipy_io.loadmat(out, simplify_cells=True)
        assert 'BASIS' in loaded
        b = loaded['BASIS']
        # struct keys
        for required in ('fids', 'specs', 'name', 'ppm', 'Bo', 'centerFreq', 'n'):
            assert required in b, f"Osprey BASIS struct missing key {required!r}"
        # fids shape: (npts, nmetabs). The basic Osprey writer appends a
        # synthetic H2O peak, so there is at least one column per input metab.
        assert b['fids'].shape[0] == 512
        assert b['fids'].shape[1] >= 2
        # names may be char-array padded on the MATLAB round-trip -> strip.
        names = [str(x).strip() for x in np.atleast_1d(b['name'])]
        assert 'NAA' in names and 'Cr' in names
        # Bo should be sensible (>0) regardless of which params style we used
        assert float(b['Bo']) > 0

    def test_fida_mat_folder(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        out_dir = tmp_path / 'fida'
        out = export(_synthetic_basis(), str(out_dir), 'fida_mat', params)
        assert os.path.isdir(out)
        for name in ('NAA', 'Cr'):
            fp = out_dir / f'{name}.mat'
            assert fp.exists(), f'{name}.mat missing'
            loaded = scipy_io.loadmat(str(fp), simplify_cells=True)
            assert any(not k.startswith('__') for k in loaded)
        assert (out_dir / 'basis_sidecar.json').exists()

    def test_inspector_mat(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        out = export(_synthetic_basis(), str(tmp_path / 'basis.mat'),
                     'inspector_mat', params)
        assert os.path.exists(out)
        loaded = scipy_io.loadmat(out, simplify_cells=True)
        assert any(not k.startswith('__') for k in loaded)
        assert (tmp_path / 'basis_sidecar.json').exists()

    def test_profit_mat(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        out = export(_synthetic_basis(), str(tmp_path / 'basis.mat'),
                     'profit_mat', params)
        assert os.path.exists(out)
        loaded = scipy_io.loadmat(out, simplify_cells=True)
        assert any(not k.startswith('__') for k in loaded)
        assert (tmp_path / 'basis_sidecar.json').exists()

    def test_marss_mat_folder(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        out_dir = tmp_path / 'marss'
        out = export(_synthetic_basis(), str(out_dir), 'marss_mat', params)
        assert os.path.isdir(out)
        for name in ('NAA', 'Cr'):
            fp = out_dir / f'{name}.mat'
            assert fp.exists(), f'{name}.mat missing'
            loaded = scipy_io.loadmat(str(fp), simplify_cells=True)
            assert any(not k.startswith('__') for k in loaded)
        assert (out_dir / 'basis_sidecar.json').exists()

    def test_run_values_reach_the_file(self, tmp_path):
        # TE, linewidth and sequence went to the writers only as call arguments that most
        # ignore: the FID-A .mat said te 0, seq 'unedited', linewidth 1 whatever was simulated
        scipy_io = pytest.importorskip('scipy.io')
        params = {**_PARAMS_LEGACY, 'TE': 30, 'Linewidth': 2.5, 'Sequence': 'sLASER'}
        export(_synthetic_basis(), str(tmp_path / 'fida'), 'fida_mat', params)
        out = scipy_io.loadmat(str(tmp_path / 'fida' / 'NAA.mat'), simplify_cells=True)['out']
        assert (out['te'], out['seq'], out['linewidth']) == (30.0, 'sLASER', 2.5)
        export(_synthetic_basis(), str(tmp_path / 'b.basis'), 'lcmodel_basis', params)
        assert "SEQ = 'sLASER'" in (tmp_path / 'b.basis').read_text()

    def test_mrscloud_mat_folder(self, tmp_path, params):
        scipy_io = pytest.importorskip('scipy.io')
        out_dir = tmp_path / 'mrscloud'
        out = export(_synthetic_basis(), str(out_dir), 'mrscloud_mat', params)
        assert os.path.isdir(out)
        for name in ('NAA', 'Cr'):
            fp = out_dir / f'{name}.mat'
            assert fp.exists(), f'{name}.mat missing'
            loaded = scipy_io.loadmat(str(fp), simplify_cells=True)
            assert any(not k.startswith('__') for k in loaded)
        assert (out_dir / 'basis_sidecar.json').exists()

    def test_spinwizard_folder(self, tmp_path, params):
        out_dir = tmp_path / 'spinwizard'
        export(_synthetic_basis(), str(out_dir), 'spinwizard', params)
        # JET/SpinWizard: one extension-less two-column ASCII file per metab,
        # plus index/parameter text files.
        for name in ('NAA', 'Cr'):
            fp = out_dir / name
            assert fp.exists(), f'{name} metabolite file missing'
            cols = fp.read_text().splitlines()[0].split()
            assert len(cols) == 2, 'expected real/imag two-column FID'
        assert (out_dir / 'LCMBasisSet.txt').exists()
        assert (out_dir / 'BasisSetParameters.txt').exists()
        assert (out_dir / 'basis_sidecar.json').exists()

    def test_unknown_format_raises(self, tmp_path):
        with pytest.raises(ValueError):
            export(_synthetic_basis(), str(tmp_path / 'x'), 'not_a_format', {})


# ----------------------------------------------------------------- sub-spectra
class TestSubspectra:

    def test_one_output_per_subspectrum_with_plain_names(self, tmp_path):
        from basisremy.core.exporters import export_subspectra, split_subspectra
        base = _synthetic_basis()
        basis = {f'{m} ({s})': fid
                 for s in ('ON', 'OFF', 'DIFF') for m, fid in base.items()}
        groups = split_subspectra(basis)
        assert set(groups) == {'ON', 'OFF', 'DIFF'}
        assert set(groups['DIFF']) == {'NAA', 'Cr'}
        outs = export_subspectra(basis, str(tmp_path / 'mega.basis'),
                                 'lcmodel_basis', _PARAMS_LEGACY)
        # DIFF first: it is the basis people fit an edited scan with
        assert [os.path.basename(o) for o in outs] == \
            ['mega_DIFF.basis', 'mega_ON.basis', 'mega_OFF.basis']
        text = (tmp_path / 'mega_DIFF.basis').read_text()
        assert "METABO = 'NAA   '" in text and '(DIFF)' not in text
        sc = json.loads((tmp_path / 'mega_DIFF_sidecar.json').read_text())
        assert sc['extra']['sub_spectrum'] == 'DIFF'
        only = export_subspectra(basis, str(tmp_path / 'mega.basis'),
                                 'lcmodel_basis', _PARAMS_LEGACY, which='DIFF')
        assert [os.path.basename(o) for o in only] == ['mega_DIFF.basis']
        with pytest.raises(ValueError):
            export_subspectra(base, str(tmp_path / 'x.basis'),
                              'lcmodel_basis', _PARAMS_LEGACY)

    def test_hadamard_tags(self, tmp_path):
        """HERMES-style A / B / C / D / SUM entries use the same machinery."""
        from basisremy.core.exporters import (export_subspectra, split_subspectra,
                                              subspectra_present)
        base = _synthetic_basis()
        basis = {f'{m} ({s})': fid
                 for s in ('A', 'B', 'C', 'D', 'SUM') for m, fid in base.items()}
        basis['Ref0ppm'] = base['NAA']          # untagged entries go everywhere
        assert subspectra_present(basis) == ['SUM', 'A', 'B', 'C', 'D']
        groups = split_subspectra(basis)
        assert set(groups['A']) == {'NAA', 'Cr'} and set(groups[None]) == {'Ref0ppm'}
        outs = export_subspectra(basis, str(tmp_path / 'hermes.basis'),
                                 'lcmodel_basis', _PARAMS_LEGACY)
        assert [os.path.basename(o) for o in outs] == \
            ['hermes_SUM.basis', 'hermes_A.basis', 'hermes_B.basis',
             'hermes_C.basis', 'hermes_D.basis']
        assert "METABO = 'Ref0pp'" in (tmp_path / 'hermes_C.basis').read_text()


# ----------------------------------------------------------------- sidecar
class TestSidecar:

    def test_sidecar_contains_metadata(self, tmp_path):
        export(_synthetic_basis(), str(tmp_path / 'basis.basis'),
               'lcmodel_basis', _PARAMS_LEGACY,
               extra_metadata={'note': 'unit test'})
        sc = json.loads((tmp_path / 'basis_sidecar.json').read_text())
        assert sc['tool'] == 'BasisREMY'
        assert 'tool_version' in sc
        assert 'timestamp_utc' in sc
        assert sc['n_points'] == 64
        assert sc['parameters']['Sequence'] == 'PRESS'
        assert sc['extra']['note'] == 'unit test'

    def test_supported_formats_constant(self):
        assert set(SUPPORTED_FORMATS) == {
            'lcmodel_basis', 'lcmodel_raw', 'jmrui_txt', 'fsl_json', 'osprey_mat',
            'fida_mat', 'inspector_mat', 'profit_mat', 'marss_mat',
            'mrscloud_mat', 'spinwizard',
        }


if __name__ == '__main__':
    pytest.main([__file__, '-v'])

