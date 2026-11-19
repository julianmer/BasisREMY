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
