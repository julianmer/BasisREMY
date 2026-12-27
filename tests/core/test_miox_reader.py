####################################################################################################
#                                       test_miox_reader.py                                        #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 10/11/26                                                                                #
#                                                                                                  #
# Purpose: MIOX opens the data file and BasisREMY's table comes out as with REMY's own readers     #
#          (twix, SPAR, GE P-file, Siemens DICOM VB / XA, RDA); a format REMY could not read       #
#          (Philips DICOM) fills the sheet; without pymiox the REMY readers run.                   #
#                                                                                                  #
####################################################################################################

import glob
import math
import os
import sys

import pytest

from basisremy.core import miox_reader
from basisremy.core.basisremy import BasisREMY

pytest.importorskip('miox')

_FILES = [('BasisREMY_testDatasets/Dataset_28_Siemens_PRESS/*.dat', 'twix'),
          ('BasisREMY_testDatasets/Dataset_13_Philips_SPAR_3T_PRESS_45_Act/*.SPAR', 'spar'),
          ('BasisREMY_testDatasets/Dataset_11_GE_P32256/*.7', 'pfile'),
          ('BasisREMY_testDatasets/Dataset_22_Siemens_Dicom_7T/*.IMA', 'ima'),
          ('spec2nii_tests/siemens/XAData/XA20/DICOM/26516628.dcm', 'xa'),
          ('BasisREMY_testDatasets/Dataset_32_Siemens_RDA_PreOn/*.rda', 'rda')]


def _file(example_data_dir, pattern):
    files = glob.glob(os.path.join(example_data_dir, pattern))
    if not files:
        pytest.skip(f'{pattern} not found')
    return files[0]


def _same(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(a, b, rel_tol=1e-9)
    return a == b


@pytest.mark.parametrize('pattern', [f for f, _ in _FILES], ids=[i for _, i in _FILES])
def test_miox_table_equals_remy_table(example_data_dir, pattern, monkeypatch):
    path = _file(example_data_dir, pattern)
    br = BasisREMY()
    with_miox = dict(br.runREMY(path))
    monkeypatch.setattr(miox_reader, 'read', lambda *_: None)
    with_remy = dict(br.runREMY(path))
    assert set(with_miox) == set(with_remy)
    off = [k for k in with_remy if not _same(with_miox[k], with_remy[k])]
    assert not off, {k: (with_remy[k], with_miox[k]) for k in off}
    assert with_miox['TE'] and with_miox['Manufacturer']


def test_philips_dicom_fills_the_sheet(example_data_dir):
    path = _file(example_data_dir, 'spec2nii_tests/philips/DICOM/SV_phantom_center/IM-0018-0002-0001.dcm')
    unif = BasisREMY().runREMY(path)
    assert float(unif['TE']) == pytest.approx(40.0)
    assert 'Philips' in unif['Manufacturer'] and unif['Nucleus'] == '1H'
    assert int(unif['NumberOfDatapoints']) == 1024


def test_without_pymiox(monkeypatch, example_data_dir):
    path = _file(example_data_dir, 'BasisREMY_testDatasets/Dataset_28_Siemens_PRESS/*.dat')
    monkeypatch.setitem(sys.modules, 'miox', None)
    assert miox_reader.read(path, '.dat') is None
    assert miox_reader.read(path, 'method') is None


@pytest.mark.parametrize('pattern, points', [
    ('spec2nii_tests/siemens/XAData/XA20/rda/*5.1.114540.rda', 1024),
    ('spec2nii_tests/siemens/XAData/XA20/twix/*WS_on.dat', 1024),
    ('spec2nii_tests/siemens/VEData/DICOM/svs_se_iso_tra_sat_13_1/*.ima', 512),
    ('spec2nii_tests/siemens/anon/anon_dcm.IMA', 1024),
], ids=['rda', 'twix', 've-ima', 'anon-ima'])
def test_siemens_width_is_that_of_the_stored_points(example_data_dir, pattern, points, monkeypatch):
    """Siemens samples at 416.7 us and stores (or reconstructs) lVectorSize points at 833.4 us:
    the spectral width that goes with that point count is 1200 Hz, in every format and reader."""
    path = _file(example_data_dir, pattern)
    br = BasisREMY()
    for reader in ('miox', 'remy'):
        if reader == 'remy':
            monkeypatch.setattr(miox_reader, 'read', lambda *_: None)
        got = br.runREMY(path)
        assert float(got['NumberOfDatapoints']) == points, reader
        assert float(got['SpectralWidth']) == pytest.approx(1 / 833.4e-6, rel=1e-6), reader


def test_siemens_dicom_keeps_the_header_frequency(example_data_dir, monkeypatch):
    """The field follows the DICOM's own frequency (123.263 MHz), not REMY's rounded 2.90 T."""
    path = _file(example_data_dir, 'spec2nii_tests/siemens/XAData/XA20/DICOM/26516628.dcm')
    br = BasisREMY()
    for reader in ('miox', 'remy'):
        if reader == 'remy':
            monkeypatch.setattr(miox_reader, 'read', lambda *_: None)
        got = br.runREMY(path)
        assert float(got['Center Freq']) == pytest.approx(123.26312, abs=1e-4), reader
        assert float(got['B0']) == pytest.approx(123.26312 / 42.577, rel=1e-6), reader


class _Meta(dict):
    """A MIOX meta stand-in: a dict with the vendor header as an attribute."""
    def __init__(self, vendor, **std):
        super().__init__(std)
        self.vendor = vendor


def _twix_datasets(phoenix, dicom=None):
    from types import SimpleNamespace
    return [SimpleNamespace(meta=_Meta({'Dicom': dicom or {}, 'Config': {}, 'Phoenix': phoenix}))]


def test_pulseq_twix_leaves_te_and_protocol_blank():
    """A Pulseq scan's twix protocol is the interpreter's: TE 20 ms and 'pulseq_v1_4' are
    placeholders (the tutorial's .seq has TE 119.98 ms), so they stay blank and say why."""
    phoenix = {'tSequenceFileName': '"%CustomerSeq%\\pulseq_v1_4"', 'tProtocolName': '"pulseq+AF8-v1+AF8-4"',
               'alTE[0]': 20000}
    raw = miox_reader._twix(_twix_datasets(phoenix, {'tProtocolName': 'pulseq_v1_4'}))[0]
    assert not any(k in raw for k in ('TE', 'TE_Time', 'tProtocolName', 'SequenceFileName'))
    assert '.seq' in raw[miox_reader.PULSEQ]
    product = {'tSequenceFileName': '"%SiemensSeq%\\svs_se"', 'alTE[0]': 30000}
    raw = miox_reader._twix(_twix_datasets(product, {'tProtocolName': 'svs_se_30'}))[0]
    assert raw['TE'] == 30.0 and raw['tProtocolName'] == 'svs_se_30' and miox_reader.PULSEQ not in raw


def test_anonymised_siemens_dicom_takes_the_protocol_header_name():
    """An anonymiser blanked the DICOM ProtocolName; the Siemens protocol header still names it."""
    from types import SimpleNamespace
    import numpy as np
    for name, phoenix_name, want in (('', '""svs_edit_859G_LEFT""', 'svs_edit_859G_LEFT'),
                                     ('svs_se_30', '""other""', 'svs_se_30')):     # DICOM's own first
        meta = _Meta({'MrPhoenixProtocol': {'tProtocolName': phoenix_name}, 'dicom': {'NumberOfAverages': 1}},
                     ProtocolName=name, SpectrometerFrequency=[123.2], ResonantNucleus=['1H'], EchoTime=0.03)
        d = SimpleNamespace(meta=meta, dwelltime=5e-4, shape=(1, 1, 1, 512), affine=np.diag([20.0, 20, 20, 1]))
        assert miox_reader._siemens_dicom([d])[0]['Sequence'] == want


def test_phoenix_text_and_protocol_fallback():
    assert miox_reader._phoenix_text('"pulseq+AF8-v1+AF8-4"') == 'pulseq_v1_4'
    assert miox_reader._phoenix_text('""svs_edit""') == 'svs_edit'
    assert miox_reader.protocol_fallback({'SequenceName': '<Bruker:STEAM>'})['ProtocolName'] == '<Bruker:STEAM>'
    assert miox_reader.protocol_fallback({'SequenceName': 'x', 'ProtocolName': 'svs_se_30'})['ProtocolName'] \
        == 'svs_se_30'
