"""
Tests for core.basisremy module
"""

import pytest
import os
from basisremy.core.basisremy import BasisREMY


@pytest.mark.core
@pytest.mark.unit
class TestBasisREMY:
    """Test BasisREMY core functionality"""

    def test_init(self):
        """Test BasisREMY initialization"""
        br = BasisREMY()
        assert br is not None
        assert br.backend is not None

    def test_set_backend_lcmodel(self):
        """Test setting LCModel backend"""
        br = BasisREMY()
        br.set_backend('FidaIdeal')
        assert br.backend.name == 'FidaIdeal'

    def test_set_backend_slaser(self):
        """Test setting sLaser backend"""
        br = BasisREMY()
        br.set_backend('CustomSLaser')
        assert br.backend.name == 'CustomSLaser'

    def test_set_backend_invalid(self):
        """Test setting invalid backend"""
        br = BasisREMY()
        with pytest.raises(ValueError):
            br.set_backend('InvalidBackend')

    def test_get_backend_list(self):
        """Test getting list of available backends"""
        br = BasisREMY()
        backends = br.available_backends
        assert isinstance(backends, list)
        assert len(backends) > 0
        assert 'FidaIdeal' in backends
        assert 'CustomSLaser' in backends

    def test_run_remy_invalid_file(self):
        """Test runREMY with invalid file"""
        br = BasisREMY()
        with pytest.raises(ValueError, match='No header'):   # never an empty (blank-sheet) result
            br.runREMY(import_fpath='/path/that/does/not/exist.spar')


@pytest.mark.core
@pytest.mark.integration
class TestBasisREMYIntegration:
    """Integration tests for BasisREMY with real files"""

    @pytest.mark.parametrize("backend_name", ['FidaIdeal', 'CustomSLaser'])
    def test_backend_initialization(self, backend_name):
        """Test that each backend initializes correctly"""
        br = BasisREMY()
        br.set_backend(backend_name)
        assert br.backend is not None
        assert br.backend.name == backend_name

    def test_remy_with_philips_file(self, philips_spar_file):
        """Test REMY parsing with Philips SPAR file"""
        if not os.path.exists(philips_spar_file):
            pytest.skip("Philips SPAR file not found")

        br = BasisREMY()
        params = br.runREMY(import_fpath=philips_spar_file)

        assert params is not None
        assert isinstance(params, dict)
        # Check for key REMY fields
        assert 'Protocol' in params or 'Sequence' in params

    def test_remy_with_ge_file(self, ge_p_file):
        """Test REMY parsing with GE P-file"""
        if not ge_p_file or not os.path.exists(ge_p_file):
            pytest.skip("GE P-file not found")

        br = BasisREMY()
        params = br.runREMY(import_fpath=ge_p_file)

        assert params is not None
        assert isinstance(params, dict)

    def test_remy_ge_file_has_nucleus(self, ge_p_file):
        """GE headers carry no nucleus; REMY derives it from the Larmor frequency."""
        if not ge_p_file or not os.path.exists(ge_p_file):
            pytest.skip("GE P-file not found")
        params = BasisREMY().runREMY(import_fpath=ge_p_file)
        assert params.get('Nucleus') == '1H'

    def test_remy_ge_file_without_spec2nii_mapper_reads_the_header(self, example_data_dir):
        """spec2nii has no data mapper for some GE sequences (press hbcd, research/oslaser);
        the P-file header still fills the sheet."""
        import glob
        files = glob.glob(os.path.join(example_data_dir, 'BasisREMY_testDatasets', 'Dataset_11_GE_P32256', '*.7'))
        if not files:
            pytest.skip("REMY GE test file not found")
        params = BasisREMY().runREMY(import_fpath=files[0])
        assert float(params['TE']) == 35.0 and float(params['TR']) == 2000.0
        assert int(params['NumberOfDatapoints']) == 2048 and params.get('Nucleus') == '1H'

    def test_resolve_protocol_adds_the_sequence_the_name_lacks(self):
        """GE psd names are generic; the series description or the REMY table says the sequence."""
        r = BasisREMY.resolve_protocol
        assert r({'Protocol': 'hbcd'}, {'rhs_se_desc': b'HERCULES HBCD'}, 'GE') == {
            'Protocol': 'hbcd (HERCULES HBCD)', 'Protocol (header)': 'hbcd'}
        assert r({'Protocol': 'hbcd'}, {'rhs_se_desc': b'PRESS HBCD'}, 'GE')['Protocol'] == 'hbcd (PRESS HBCD)'
        assert r({'Protocol': 'gaba'}, {'rhs_se_desc': b''}, 'GE')['Protocol'] == 'gaba (MEGA-PRESS)'
        assert r({'Protocol': 'PROBE-P'}, {'rhs_se_desc': b''}, 'GE') == {}          # left alone
        assert r({'Protocol': 'PROBE-P'}, {'rhs_se_desc': b'PRESS 35 PCC'}, 'GE') == {}
        assert BasisREMY._canonical('MRS water unsuppressed') is None
        assert r({'Protocol': 'HERC_ACC'}, {}, 'Philips')['Protocol'] == 'HERC_ACC (HERCULES)'
        assert r({'Protocol': 'MRS_dACC'}, {}, 'Philips')['Protocol'] == 'MRS_dACC (sLASER)'
        assert r({'Protocol': 'svs_se_30'}, {}, 'Siemens')['Protocol'] == 'svs_se_30 (PRESS)'
        assert r({'Protocol': 'eja_svs_mpress_pre'}, {}, 'Siemens')['Protocol'] == 'eja_svs_mpress_pre (MEGA-PRESS)'
        assert r({'Protocol': 'eja_svs_mslaser_W'}, {}, 'Siemens')['Protocol'] == 'eja_svs_mslaser_W (MEGA-sLASER)'
        assert r({'Protocol': 'research/oslaser'}, {}, 'GE') == {}                 # spells sLASER already
        assert r({'Protocol': 'Dataset_28 PRESS TE35'}, {}, 'Siemens') == {}       # names itself
        assert r({'Protocol': ''}, {}, 'Siemens') == {}

    def test_canonical_does_not_match_inside_words(self):
        c = BasisREMY._canonical
        assert c('omega_test') is None                       # 'mega' inside a word
        assert c('CerebellumPRESS') == 'PRESS'               # not 'mpress'
        assert c('eja_svs_mpress_pre') == 'MEGA-PRESS'
        assert c('sLASER_MEGA_GABA') == 'MEGA-sLASER'        # MEGA and sLASER apart
        assert c('MEGA-semiLASER') == 'MEGA-sLASER'
        assert c('svs_edit_hercules') == 'HERCULES'          # not the svs_edit MEGA product

    def test_engine_switch_carries_edits_not_defaults(self):
        """A switch copied the old engine's untouched defaults: shaped PRESS -> shaped STEAM ran
        with PRESS's refocusing pulse (sinc-ref, 5 ms, 180 deg) instead of STEAM's excitation."""
        br = BasisREMY()
        br.set_backend('FidaPressShaped')
        br.backend.mandatory_params['TE'] = 33.0                    # a user's value
        br.set_backend('FidaSteamShaped')
        m = br.backend.mandatory_params
        assert (m['Path to Pulse'], m['RefTp'], m['Flip Angle']) == ('standard:sinc-exc', 2.0, 90.0)
        assert m['TE'] == 33.0

    def test_engine_switch_adds_no_sequence_field(self):
        br = BasisREMY()
        br.set_backend('FidaIdeal')
        br.backend.mandatory_params['Sequence'] = 'PRESS'
        br.set_backend('SpinachPressShaped')
        assert 'Sequence' not in br.backend.mandatory_params

    def test_resolve_protocol_maps_csi_to_its_localisation(self):
        """A CSI basis is the basis of the localising sequence: the name after 'csi', or the
        Bruker method's LocalizationMode. GE PROBE-P stays unmapped, whatever its description."""
        r = BasisREMY.resolve_protocol
        assert r({'Protocol': 'csi_se_Tra_sat'}, {}, 'Siemens')['Protocol'] == 'csi_se_Tra_sat (Spin Echo)'
        assert r({'Protocol': '3D_csi_fid_1000TR'}, {}, 'Siemens')['Protocol'] == '3D_csi_fid_1000TR (Pulse-acquire)'
        assert r({'Protocol': '3D CSI FID FA 11p4'}, {}, 'Philips')['Protocol'] == '3D CSI FID FA 11p4 (Pulse-acquire)'
        assert r({'Protocol': 'uzay_csi_slaser_metab'}, {}, 'Siemens') == {}      # spells sLASER already
        assert r({'Protocol': 'TE31_CSI'}, {}, 'Philips')['Protocol'] == 'TE31_CSI (sLASER)'   # Dataset_38, from the sheet
        assert r({'Protocol': 'Bruker:CSI'}, {'$LocalizationMode': 'Voxel_PRESS; '}, 'Bruker') == {
            'Protocol': 'Bruker:CSI (PRESS)', 'Protocol (header)': 'Bruker:CSI'}
        assert r({'Protocol': 'Bruker:CSI'}, {'$LocalizationMode': 'Voxel_STEAM; '}, 'Bruker')['Protocol'] == 'Bruker:CSI (STEAM)'
        assert r({'Protocol': 'Bruker:CSI'}, {'$LocalizationMode': 'Slice_FID; '}, 'Bruker')['Protocol'] == 'Bruker:CSI (Pulse-acquire)'
        assert r({'Protocol': 'Bruker:CSI'}, {}, 'Bruker') == {}
        assert r({'Protocol': 'PROBE-P (PROBE 3D CSI-no rotation)'}, {'rhs_se_desc': b''}, 'GE') == {}

    @pytest.mark.parametrize('dataset, hint', [('Dataset_42_Bruker_14T_PRESS', 'Bruker:CSI (PRESS)'),
                                               ('Dataset_40_Bruker_9T_CSI', 'Bruker:CSI (Pulse-acquire)')])
    def test_remy_bruker_csi_names_its_localisation(self, example_data_dir, dataset, hint):
        f = os.path.join(example_data_dir, 'BasisREMY_testDatasets', dataset, 'method')
        if not os.path.exists(f):
            pytest.skip("Bruker CSI method file not found")
        assert BasisREMY().runREMY(import_fpath=f)['Protocol'] == hint

    def test_remy_siemens_dcm_reads_like_ima(self, example_data_dir):
        f = os.path.join(example_data_dir, 'spec2nii_tests', 'siemens', 'XAData', 'XA20', 'DICOM', '26516628.dcm')
        if not os.path.exists(f):
            pytest.skip("spec2nii Siemens XA DICOM not found")
        params = BasisREMY().runREMY(import_fpath=f)
        assert float(params['TE']) == 30.0 and int(params['NumberOfDatapoints']) == 1024
        assert 'svs_se' in params['Protocol']

    def test_remy_nifti_times_in_ms_and_points(self, example_data_dir):
        """NIfTI-MRS stores TE/TR in seconds; the sheet is in ms. Points come from the image."""
        f = os.path.join(example_data_dir, 'example_data.nii.gz')
        if not os.path.exists(f):
            pytest.skip("NIfTI example not found")
        params = BasisREMY().runREMY(import_fpath=f)
        assert 1.0 < float(params['TE']) < 1000.0
        assert 100.0 < float(params['TR']) < 20000.0
        assert int(params['NumberOfDatapoints']) > 0

    def test_remy_nifti_voxel_and_averages_from_the_image(self, example_data_dir):
        """Voxel sizes (pixdim, by axis code) and averages (DIM_DYN length) come from the image."""
        f = os.path.join(example_data_dir, 'REMY_tests', 'Datasets_nifti',
                         'Dataset_12_Philips_SPAR_3T_PRESS_Ref.nii.gz')
        if not os.path.exists(f):
            pytest.skip("NIfTI example not found")
        params = BasisREMY().runREMY(import_fpath=f)
        assert (params['LeftRightSize'], params['AnteriorPosteriorSize'],
                params['CranioCaudalSize']) == (15.0, 30.0, 10.0)
        assert params['NumberOfAverages'] == 2

    def test_remy_rda_vendor_and_ima_averages(self, example_data_dir):
        """RDA (a Siemens-only format) reports the vendor; IMA averages come from the CSA header."""
        import glob
        tests = os.path.join(example_data_dir, 'BasisREMY_testDatasets')
        rda = sorted(glob.glob(os.path.join(tests, 'Dataset_32_Siemens_RDA_PreOn', '*.rda')))
        ima = sorted(glob.glob(os.path.join(tests, 'Dataset_22_Siemens_Dicom_7T', '*.IMA')))
        if not rda or not ima:
            pytest.skip("RDA / IMA examples not found")
        assert BasisREMY().runREMY(import_fpath=rda[0])['Manufacturer'] == 'Siemens'
        assert float(BasisREMY().runREMY(import_fpath=ima[0])['NumberOfAverages']) == 2.0

    def test_remy_philips_averages_stored_per_row(self, example_data_dir):
        """A SPAR with one transient per row (averages 1, rows 320: HERCULES export) reports the
        rows as averages; a scanner-averaged one (averages 64, rows 2) keeps its 64."""
        herc = os.path.join(example_data_dir, 'spec2nii_tests', 'philips', 'HERCULES_spar_sdat',
                            'HERCULES_Example_noID.spar')
        press = os.path.join(example_data_dir, 'BasisREMY_testDatasets', 'Dataset_13_Philips_SPAR_3T_PRESS_45_Act',
                             'Dataset_13_Philips_SPAR_3T_PRESS_45_Act.SPAR')
        if not (os.path.exists(herc) and os.path.exists(press)):
            pytest.skip("Philips SPAR examples not found")
        assert float(BasisREMY().runREMY(import_fpath=herc)['NumberOfAverages']) == 320
        assert float(BasisREMY().runREMY(import_fpath=press)['NumberOfAverages']) == 64

    def test_field_follows_the_spectrometer_frequency(self, example_data_dir):
        """B0 is derived from the header frequency, unrounded (REMY rounds to 2 dp)."""
        f = os.path.join(example_data_dir, 'BigGABA_S1P_S01', 'S01_PRESS_35.dat')
        if not os.path.exists(f) or os.path.getsize(f) < 1024:
            pytest.skip("Siemens twix example not available")
        params = BasisREMY().runREMY(import_fpath=f)
        assert params['Center Freq'] == pytest.approx(123.252468, abs=1e-3)
        assert params['B0'] == pytest.approx(123.252468 / 42.577, rel=1e-6)

    def test_remy_with_bruker_file(self, bruker_dat_file):
        """Test REMY parsing with Bruker file"""
        if not bruker_dat_file or not os.path.exists(bruker_dat_file):
            pytest.skip("Bruker file not found")

        br = BasisREMY()
        params = br.runREMY(import_fpath=bruker_dat_file)

        assert params is not None
        assert isinstance(params, dict)






def test_first_engine_starts_with_its_default_metabolites():
    from basisremy.core.basisremy import BasisREMY
    for name in ('FSL-MRS', 'MRSCloud', 'FidaIdeal'):
        b = BasisREMY(name).backend
        assert b.mandatory_params['Metabolites'] == [k for k, v in b.metabs.items() if v]
        assert len(b.mandatory_params['Metabolites']) >= 15


def test_reading_a_header_keeps_the_metabolite_selection():
    from basisremy.core.basisremy import BasisREMY
    br = BasisREMY('FSL-MRS')
    before = list(br.backend.mandatory_params['Metabolites'])
    br.apply_remy({'TE': 35, 'B0': 2.89, 'NumberOfDatapoints': 2048, 'SpectralWidth': 5000,
                   'Protocol': 'PRESS'})
    assert br.backend.mandatory_params['Metabolites'] == before
    br._last_mrsinmrs = None


def test_only_nuclei_with_spin_systems_are_simulated():
    from basisremy.backends.fida_backends import FidaIdeal
    from basisremy.backends.spant_backend import SpantBackend
    fida, spant = FidaIdeal(), SpantBackend()
    for b in (fida, spant):
        b.require_nucleus({'Nucleus': '1H'})
        b.require_nucleus({'Nucleus': None})
    with pytest.raises(ValueError, match='31P; FID-A simulates 1H only. spant simulates 31P'):
        fida.require_nucleus({'Nucleus': '31P'})
    spant.require_nucleus({'Nucleus': '31P'})
    spant.require_nucleus({'Nucleus': '31p'})
    with pytest.raises(ValueError, match='13C; Spant simulates 1H and 31P only'):
        spant.require_nucleus({'Nucleus': '13C'})


def test_bfield_and_center_freq_must_name_one_field():
    from basisremy.backends.base import Backend
    Backend.require_one_field({'Bfield': 2.895, 'Center Freq': 123.26})
    Backend.require_one_field({'Bfield': 2.895, 'Center Freq': 123.26e6})      # Hz
    Backend.require_one_field({'Bfield': 3.0, 'Center Freq': None})
    Backend.require_one_field({'Bfield': 3.0, 'Center Freq': 4.65})           # a ppm centre
    with pytest.raises(ValueError, match='disagree'):
        Backend.require_one_field({'Bfield': 7.0, 'Center Freq': 127.7})
    Backend.require_one_field({'Bfield': 7.0, 'Center Freq': 120.645, 'Nucleus': '31P'})
    with pytest.raises(ValueError, match='disagree'):
        Backend.require_one_field({'Bfield': 7.0, 'Center Freq': 298.0, 'Nucleus': '31P'})


def test_spant_lists_the_molecules_of_the_scans_nucleus():
    """A 31P scan gives spant's 31P library (all on); a 1H scan after it the 1H one again."""
    from basisremy.backends.spant_backend import SpantBackend
    br = BasisREMY('Spant')
    hdr = {'TE': 35, 'B0': 7.0, 'NumberOfDatapoints': 2048, 'SpectralWidth': 5000,
           'Protocol': 'fid'}
    br.apply_remy({**hdr, 'Nucleus': '31P'})
    b = br.backend
    assert set(b.metabs) == set(SpantBackend._METABS_31P)
    assert b.mandatory_params['Metabolites'] == list(SpantBackend._METABS_31P)
    assert b.mandatory_params['Center Freq'] == pytest.approx(7.0 * 17.235)
    br.apply_remy(hdr)
    assert set(b.metabs) == set(SpantBackend._METABS_DEFAULT)
    assert 'naa' in b.mandatory_params['Metabolites']
    br._last_mrsinmrs = None


def test_press_split_adds_up_to_te():
    from basisremy.backends.base import Backend
    assert Backend.press_split(30, None, '') == (15.0, 15.0)
    assert Backend.press_split(30, 10, None) == (10.0, 20.0)
    assert Backend.press_split('30', None, 12) == (18.0, 12.0)
    assert Backend.press_split(None, 10, 20) == (10.0, 20.0)
    for bad in [(30, 10, 15), (30, 40, None), (None, 10, None)]:
        with pytest.raises(ValueError):
            Backend.press_split(*bad)
