"""
sLaser Backend - sLASER Sequence Tests

Tests that sLaser backend can simulate sLASER sequences
Uses hardcoded parameters - does NOT loop through all files
"""

import pytest
import os
import sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))

from basisremy.core.basisremy import BasisREMY

@pytest.mark.backend
@pytest.mark.slaser
@pytest.mark.slow
@pytest.mark.requires_octave_runtime
class TestSLaserSLASER:
    """Test sLaser backend with sLASER sequence"""

    @pytest.fixture(scope="class")
    def basisremy(self):
        br = BasisREMY()
        br.set_backend('CustomSLaser')
        return br

    @pytest.fixture(scope="class")
    def pulse_file(self, project_root_dir):
        return os.path.join(project_root_dir, 'externals', 'jbss', 'my_pulse', 'standardized_goia.txt')

    def test_slaser_simulation(self, basisremy, pulse_file, test_output_dir, cleanup_docker_processes):
        """
        Test that sLaser backend can simulate an sLASER basis set
        Uses hardcoded parameters - just verifies the backend works
        """
        if not os.path.exists(pulse_file):
            pytest.skip(f"Pulse file not found: {pulse_file}")

        print(f"\n{'='*80}")
        print("Testing sLaser Backend - sLASER Sequence")
        print(f"{'='*80}\n")

        # Hardcoded sLASER parameters
        test_params = {
            'System': 'Philips',
            'Sequence': 'sLASER',
            'Basis Name': 'test_slaser.basis',
            'B1max': 22.0,
            'Flip Angle': 180.0,
            'RefTp': 4.5008,
            'Samples': 2048,
            'Bandwidth': 2000,
            'Linewidth': 1,
            'Bfield': 3.0,
            'thkX': 2.0,
            'thkY': 2.0,
            'fovX': 3.0,
            'fovY': 3.0,
            'nX': 16.0,  # Small grid for speed
            'nY': 16.0,
            'TE': 35,
            'Sim Centre (ppm)': 4.65,
            'Metabolites': ['NAA'],
            'Tau 1': 15.0,
            'Tau 2': 13.0,
            'Path to Pulse': pulse_file,
        }

        print("Initializing Octave...")
        basisremy.backend.initialize_octave(prefer_docker=True, verbose=False)

        print("Running sLASER simulation...")
        basisremy.backend.run_simulation(test_params)

        # Verify output file was created
        output_file = os.path.join(basisremy.backend._workdir, 'test_slaser.basis')

        assert os.path.exists(output_file), (
            f"❌ Output file not created: {output_file}\n"
            f"Simulation ran but produced no output."
        )

        file_size = os.path.getsize(output_file)
        assert file_size > 0, f"Output file is empty: {output_file}"

        print("\n✅ SUCCESS!")
        print(f"   Output: test_slaser.basis ({file_size} bytes)")
        print(f"{'='*80}\n")

    def test_no_reference_peak_in_the_basis(self, basisremy, pulse_file, cleanup_docker_processes):
        """jbss adds a 0 ppm reference singlet for its LCModel workflow; a BasisREMY basis
        function holds the metabolite only (Julian, 2 Dec 2026)."""
        import numpy as np
        if not os.path.exists(pulse_file):
            pytest.skip(f"Pulse file not found: {pulse_file}")
        basisremy.backend.initialize_octave(prefer_docker=True, verbose=False)
        out = basisremy.backend.run_simulation({
            'System': 'Philips', 'Sequence': 'sLASER', 'Basis Name': 'ref_check.basis',
            'B1max': 22.0, 'Flip Angle': 180.0, 'RefTp': 4.5008, 'Samples': 2048,
            'Bandwidth': 2000, 'Linewidth': 1, 'Bfield': 3.0, 'thkX': 2.0, 'thkY': 2.0,
            'fovX': 3.0, 'fovY': 3.0, 'nX': 4.0, 'nY': 4.0, 'TE': 35, 'Sim Centre (ppm)': 4.65,
            'Metabolites': ['NAA'], 'Tau 1': 15.0, 'Tau 2': 13.0, 'Path to Pulse': pulse_file})
        spec = np.abs(np.fft.fftshift(np.fft.fft(np.asarray(out['NAA']).ravel())))
        ppm = np.fft.fftshift(np.fft.fftfreq(spec.size, 1 / 2000)) / (3.0 * 42.577) + 4.65
        assert ppm[np.argmax(spec)] == pytest.approx(2.01, abs=0.05)        # the axis is right
        assert spec[np.abs(ppm) < 0.1].max() < 0.05 * spec.max()             # nothing at 0 ppm

    def test_suggested_point_runs_headless(self, basisremy, pulse_file, cleanup_docker_processes):
        """jbss d3d6288 asks in a dialog whether to keep its suggested inversion point; headless,
        'suggested point' keeps it and a B1max picks one. The spin systems come from jbss's own
        run_generate_my_mets.m (23 Dec 2026)."""
        import numpy as np
        if not os.path.exists(pulse_file):
            pytest.skip(f"Pulse file not found: {pulse_file}")
        basisremy.backend.initialize_octave(prefer_docker=True, verbose=False)
        base = {**basisremy.backend.mandatory_params, 'System': 'Philips', 'Samples': 2048,
                'Bandwidth': 2000, 'Bfield': 3.0, 'nX': 4.0, 'nY': 4.0, 'TE': 35,
                'Metabolites': ['NAA'], 'Path to Pulse': pulse_file}
        assert (base['B1max'], base['Sim Centre (ppm)']) == ('suggested point', 2.02)
        own = np.asarray(basisremy.backend.run_simulation(dict(base))['NAA']).ravel()
        spec = np.abs(np.fft.fftshift(np.fft.fft(own)))
        # the wrapper shifts every output to 4.65 ppm, whatever the simulation centre
        ppm = np.fft.fftshift(np.fft.fftfreq(spec.size, 1 / 2000)) / (3.0 * 42.577) + 4.65
        assert ppm[np.argmax(spec)] == pytest.approx(2.01, abs=0.05)
        picked = np.asarray(basisremy.backend.run_simulation({**base, 'B1max': 22.0})['NAA']).ravel()
        assert np.max(np.abs(picked - own)) > 0.01 * np.max(np.abs(own))   # B1max is used
