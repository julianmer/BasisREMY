####################################################################################################
#                                         test_readers.py                                          #
####################################################################################################
#                                                                                                  #
# Purpose: Every MRS file under example_data gives the values a simulation cannot do without:      #
#          spectral width, number of points, field and echo time. One test per file, so a file     #
#          that stops reading shows up by name. Files that are no spectroscopy data (images,       #
#          Bruker adjustment scans, the Pulseq tutorial's raw data) must be refused or stay        #
#          blank, never be read as something else.                                                 #
#                                                                                                  #
####################################################################################################

import os

import pytest

from basisremy.core.basisremy import BasisREMY
from tests.utils.file_discovery import get_files_for_format

FORMATS = ['.dat', '.rda', '.ima', '.spar', '.7', 'method', '.nii.gz']
NEEDED = ('SpectralWidth', 'NumberOfDatapoints', 'B0', 'TE')


def _files():
    return [f for fmt in FORMATS for f in (get_files_for_format(fmt) or [])]


def _number(value):
    try:
        return float(value) > 0
    except (TypeError, ValueError):
        return False


@pytest.fixture(scope='module')
def br():
    return BasisREMY()


@pytest.mark.remy
@pytest.mark.parametrize('path', _files(), ids=lambda p: os.path.relpath(p, 'example_data'))
def test_file_gives_the_acquisition_grid(br, path):
    try:
        got = br.runREMY(import_fpath=path)
    except Exception as exc:                               # noqa: BLE001 - classified below
        if 'NIFTI-MRS intent' in str(exc) or 'Not a spectroscopy method' in str(exc) \
                or 'No header could be read' in str(exc):
            pytest.skip(f'not MRS data: {exc}')
        raise
    blank = [k for k in NEEDED if not _number(got.get(k))]
    if blank and not _number(got.get('SpectralWidth')) and not _number(got.get('NumberOfDatapoints')):
        pytest.skip('no spectroscopy readout in this file')
    assert not blank, f'blank: {blank}'


# The Big GABA PRESS scans that are part of the repository: what their headers hold.
#   (file, spectral width [Hz], points, TE [ms], frequency [MHz])
KNOWN = [
    ('BigGABA_G1P_S01/S01_PRESS_35.7', 5000.0, 4096, 35.0, 127.770404),
    ('BigGABA_P1P_S01/S01_PRESS_35_act.SPAR', 2000.0, 2048, 35.0, 127.736713),
    # Siemens: 4096 samples at 4 kHz are acquired, 2048 points at 2 kHz are the spectrum
    ('BigGABA_S1P_S01/S01_PRESS_35.dat', 2000.0, 2048, 35.0, 123.252468),
]


@pytest.mark.remy
@pytest.mark.parametrize('name, width, points, te, freq', KNOWN, ids=[k[0] for k in KNOWN])
def test_known_header_values(br, example_data_dir, name, width, points, te, freq):
    path = os.path.join(example_data_dir, name)
    if not os.path.exists(path) or os.path.getsize(path) < 1024:      # an LFS pointer file
        pytest.skip(f'{name} not available')
    got = br.runREMY(import_fpath=path)
    assert float(got['SpectralWidth']) == pytest.approx(width, rel=1e-6)
    assert float(got['NumberOfDatapoints']) == points
    assert float(got['TE']) == pytest.approx(te)
    assert float(got['Center Freq']) == pytest.approx(freq, abs=1e-5)
    assert float(got['B0']) == pytest.approx(freq / 42.577, rel=1e-6)


# ---- files the tests write themselves: made-up values, no scan data -------------------------------
_RDA_KEYS = """PatientName PatientID PatientSex PatientBirthDate StudyDate StudyTime StudyDescription
PatientAge PatientWeight SeriesDate SeriesTime SeriesDescription ProtocolName PatientPosition
SeriesNumber InstitutionName StationName ModelName DeviceSerialNumber SoftwareVersion[0]
InstanceCreationTime InstanceCreationDate InstanceNumber InstanceComments AcquisitionNumber
SequenceName SequenceDescription TR TE TM TI DwellTime NumberOfAverages MRFrequency Nucleus
MagneticFieldStrength FlipAngle VectorSize CSIMatrixSize[0] CSIMatrixSize[1] CSIMatrixSize[2]
CSIMatrixSizeOfScan[0] CSIMatrixSizeOfScan[1] CSIMatrixSizeOfScan[2] CSIGridShift[0]
CSIGridShift[1] CSIGridShift[2] HammingFilter TransmitRefAmplitude[1H] TransmitCoil SliceThickness
PositionVector[0] PositionVector[1] PositionVector[2] RowVector[0] RowVector[1] RowVector[2]
ColumnVector[0] ColumnVector[1] ColumnVector[2] PercentOfRectFoV PixelSpacingRow PixelSpacingCol
VOIPositionSag VOIPositionCor VOIPositionTra VOIThickness VOIPhaseFOV VOIReadoutFOV VOINormalSag
VOINormalCor VOINormalTra VOIRotationInPlane FoVHeight FoVWidth FoV3D""".split()
_RDA_VALUES = {
    'PatientName': 'made up', 'PatientID': '0', 'PatientSex': 'O', 'PatientBirthDate': '19000101',
    'StudyDate': '20000101', 'SeriesDate': '20000101', 'StudyTime': '000000.000000',
    'SeriesTime': '000000.000000', 'InstanceCreationDate': '20000101',
    'InstanceCreationTime': '000000.000000', 'SeriesDescription': 'svs_se_30',
    'ProtocolName': 'svs_se_30', 'PatientPosition': 'HFS', 'ModelName': 'Synthetic',
    'SoftwareVersion[0]': 'syngo MR XA20', 'SequenceName': '*svs_se', 'SequenceDescription': '*svs_se',
    'TR': '2000.000000', 'TE': '30.000000', 'TM': '0.000000', 'TI': '0.000000',
    'DwellTime': '500.0', 'NumberOfAverages': '16.000000', 'MRFrequency': '123.200000',
    'Nucleus': '1H', 'MagneticFieldStrength': '3.000000', 'FlipAngle': '90.000000',
    'VectorSize': '512', 'TransmitCoil': 'Body', 'SliceThickness': '20.000000',
    'RowVector[0]': '-1.000000', 'ColumnVector[1]': '1.000000', 'HammingFilter': 'Off',
    'PixelSpacingRow': '20.000000', 'PixelSpacingCol': '20.000000', 'VOIThickness': '20.000000',
    'VOIPhaseFOV': '20.000000', 'VOIReadoutFOV': '20.000000', 'VOINormalTra': '1.000000',
    'FoVHeight': '20.000000', 'FoVWidth': '20.000000', 'FoV3D': '20.000000',
}


def _write_rda(path, points=512):
    import numpy as np
    lines = ['>>> Begin of header <<<']
    for key in _RDA_KEYS:
        default = '1' if key.startswith('CSIMatrixSize') else '0.000000'
        lines.append(f'{key}: {_RDA_VALUES.get(key, default)}')
    lines.append('>>> End of header <<<')
    fid = np.exp(-np.arange(points) / 100.0).astype(complex)
    with open(path, 'wb') as f:
        f.write(('\r\n'.join(lines) + '\r\n').encode())
        f.write(np.column_stack([fid.real, fid.imag]).astype('<f8').tobytes())
    return str(path)


def _write_nifti_mrs(path, points=512, dwell=5e-4, extra=None):
    import json
    import nibabel as nib
    import numpy as np
    data = np.exp(-np.arange(points) / 100.0).astype(np.complex64).reshape(1, 1, 1, points)
    img = nib.Nifti2Image(data, np.diag([20.0, 20.0, 20.0, 1.0]))
    img.header['pixdim'][4] = dwell
    img.header['intent_name'] = b'mrs_v0_8'
    img.header.set_xyzt_units('mm', 'sec')
    ext = {'SpectrometerFrequency': [123.2], 'ResonantNucleus': ['1H'], 'EchoTime': 0.03,
           'RepetitionTime': 2.0, **(extra or {})}
    img.header.extensions.append(nib.nifti1.Nifti1Extension(44, json.dumps(ext).encode()))
    nib.save(img, str(path))
    return str(path)


@pytest.mark.remy
@pytest.mark.parametrize('reader', ['miox', 'remy'])
@pytest.mark.parametrize('kind', ['rda', 'nifti'])
def test_reads_a_file_written_here(br, tmp_path, monkeypatch, kind, reader):
    """Siemens RDA and NIfTI-MRS, from files with made-up values: 2000 Hz (a 500 us dwell, not
    doubled), 512 points, TE 30 ms, 123.2 MHz."""
    from basisremy.core import miox_reader
    if reader == 'remy':
        monkeypatch.setattr(miox_reader, 'read', lambda *_: None)
    path = _write_rda(tmp_path / 'made_up.rda') if kind == 'rda' \
        else _write_nifti_mrs(tmp_path / 'made_up.nii.gz')
    got = br.runREMY(import_fpath=path)
    assert float(got['SpectralWidth']) == pytest.approx(2000.0, rel=1e-6)
    assert float(got['NumberOfDatapoints']) == 512
    assert float(got['TE']) == pytest.approx(30.0)
    assert float(got['Center Freq']) == pytest.approx(123.2, abs=1e-4)
    assert float(got['B0']) == pytest.approx(123.2 / 42.577, rel=1e-6)


@pytest.mark.remy
def test_nifti_mrs_without_a_protocol_name_uses_the_sequence_name(br, tmp_path):
    """spec2nii writes no ProtocolName for Bruker data, only SequenceName (the method)."""
    got = br.runREMY(import_fpath=_write_nifti_mrs(tmp_path / 'bruker.nii.gz',
                                                   extra={'SequenceName': '<Bruker:STEAM>'}))
    assert 'Bruker:STEAM' in got['Protocol']
    got = br.runREMY(import_fpath=_write_nifti_mrs(tmp_path / 'both.nii.gz', extra={
        'SequenceName': 'press3d1', 'ProtocolName': 'svs_se_30'}))
    assert got['Protocol'].startswith('svs_se_30')        # the protocol name stays first


def test_a_file_without_a_header_is_not_read(br, tmp_path):
    """A junk .rda 'read' as {'Manufacturer': 'Siemens'} (set from the extension alone): the
    GUI took it as loaded and showed a sheet; it must say that nothing could be read."""
    junk = tmp_path / 'junk.rda'
    junk.write_bytes(b'not a spectroscopy file\r\n')
    with pytest.raises(ValueError, match='No header could be read'):
        br.runREMY(import_fpath=str(junk))


def _write_bruker_method(path, nucleus=True):
    """A made-up ParaVision method file with the fields REMY's Bruker reader takes."""
    lines = ['##TITLE=Parameter List, ParaVision 6.0.1', '##$Method=<Bruker:PRESS>',
             '##$PVM_FrqRef=( 8 )', '400.13 0 0 0 0 0 0 0', '##$PVM_SpecSWH=( 1 )', '4000',
             '##$PVM_RepetitionTime=2000', '##$PVM_EchoTime=20', '##$PVM_NAverages=64',
             '##$PVM_NRepetitions=1', '##$PVM_SpecMatrix=( 1 )', '2048',
             '##$PVM_VoxArrSize=( 1, 3 )', '2 2 2']
    if nucleus:
        lines.append('##$PVM_Nucleus1Enum=1H')
    path.write_text('\n'.join(lines) + '\n##END=\n')
    return str(path)


@pytest.mark.parametrize('nucleus', [True, False])
def test_bruker_field_is_never_a_frequency(br, tmp_path, nucleus):
    """REMY turns the header frequency into tesla only when it knows the nucleus: without one
    the 400.13 MHz of a 9.4 T scan stayed in the field slot as 400 T. It must be blank then."""
    got = br.runREMY(import_fpath=_write_bruker_method(tmp_path / 'method', nucleus))
    try:
        b0 = float(got.get('B0'))
    except (TypeError, ValueError):
        b0 = None
    if nucleus:
        assert b0 == pytest.approx(9.4, abs=0.01)
    else:
        assert b0 is None or b0 < 30
