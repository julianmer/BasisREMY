"""core/pulse_library.py: generated standard pulses, their profiles, writers and resolver."""

import os

import numpy as np
import pytest

from basisremy.core import pulse_library as pl
from basisremy.core.rf_pulses import read_waveform, scale_waveform


@pytest.mark.parametrize('name', list(pl.STANDARD))
def test_standard_pulse_flips_on_resonance(name):
    p = pl.make_standard(name)
    assert p.waveform.shape[0] >= 256 and np.max(p.waveform[:, 1]) == pytest.approx(1.0)
    m = pl.bloch_profile(p, [0.0])
    if p.kind == 'exc':
        assert abs(m[0, 0] + 1j * m[1, 0]) > 0.99
    else:
        assert m[2, 0] < -0.95


def test_sinc_and_hs_bandwidth_follow_the_design():
    assert pl.bandwidth_hz(pl.make_standard('sinc-exc'), span_hz=8000) == pytest.approx(3900, rel=0.1)
    assert pl.bandwidth_hz(pl.make_standard('sinc-ref'), span_hz=5000) == pytest.approx(1120, rel=0.1)
    hs = pl.make_standard('hs4-ref')
    assert pl.bandwidth_hz(hs, span_hz=20000) == pytest.approx(hs.bw_hz, rel=0.05)


def test_bandwidth_edges_are_exact_not_grid_steps():
    """The default grid has 10 Hz steps; the edges are refined below them (sinc-ref 5 ms: 1117.3
    Hz, the grid alone gave 1100): just inside each edge Mz < 0, just outside not."""
    p = pl.make_standard('sinc-ref')
    half = pl.bandwidth_hz(p, 5.0) / 2
    mz = pl.bloch_profile(p, [-half - 0.05, -half + 0.05, half - 0.05, half + 0.05], 5.0)[2]
    assert mz[1] < 0 and mz[2] < 0 and mz[0] >= 0 and mz[3] >= 0


def test_gaussian_is_calibrated_to_its_fwhm():
    g = pl.gauss(14.0, 88.0)
    assert pl.bandwidth_hz(g, span_hz=400, points=4001) == pytest.approx(88.0, rel=0.03)
    m = pl.bloch_profile(g, [0.0, 200.0])             # on resonance; nothing 200 Hz away
    assert m[2, 0] < -0.95 and m[2, 1] > 0.9


def test_sincgauss_is_a_symmetric_calibrated_single_lobe():
    """Saleh 2019 editing family: one sinc lobe (zeros at the edges) under a Gaussian window,
    inversion FWHM calibrated; 15 ms / 20 ms at the bandwidths of the Gaussian entries."""
    for tp, bw in ((15.0, 80.0), (20.0, 62.0)):
        p = pl.sincgauss(tp, bw)
        assert pl.bandwidth_hz(p, span_hz=400, points=4001) == pytest.approx(bw, rel=0.03)
        env = p.waveform[:, 1]
        assert np.allclose(env, env[::-1]) and np.all(p.waveform[:, 0] == 0)   # symmetric, no sign change
        assert env[0] < 0.02 and env[p.n // 2] > 0.99                           # zeros at the edges
        off = np.linspace(-300, 300, 601)
        mz = pl.bloch_profile(p, off)[2]
        assert np.allclose(mz, mz[::-1], atol=1e-6) and mz[300] < -0.95 and mz[0] > 0.9
    with pytest.raises(ValueError, match='lengthen'):
        pl.sincgauss(20.0, 40.0)


def test_dual_lobe_inverts_both_targets_and_nothing_between(tmp_path):
    """Cosine modulation puts one lobe at +-split/2 around the carrier; the stored amplitude
    makes the Bloch profile and the exports right although there is no on-resonance flip."""
    single = pl.sincgauss(20.0, 62.0)
    split = (4.56 - 1.90) * 2.89 * 42.577                        # HERMES C at 2.89 T
    d = pl.dual_lobe(single, split)
    assert d.kind == 'inv' and d.tp_ms == 20.0 and d.meta['w1max_hz'] == pytest.approx(
        2 * np.max(single.to_array()[0].real), rel=1e-3)                 # cos sampled near 1
    assert set(np.unique(np.round(d.waveform[:, 0]))) <= {0.0, 180.0}
    off = np.linspace(-400, 400, 1601)
    mz = pl.bloch_profile(d, off)[2]
    assert np.allclose(mz, mz[::-1], atol=1e-6)
    for f in (-split / 2, split / 2):
        assert mz[np.argmin(np.abs(off - f))] < -0.95
    assert mz[800] > 0.9                                          # carrier untouched
    assert pl.bandwidth_hz(pl.dual_lobe(single, split, tp_ms=20.0)) == pytest.approx(split + 62.0, rel=0.1)
    path = d.write(str(tmp_path / 'dual.pta'))                    # signed amplitude survives the writer
    rf = read_waveform(path)
    assert np.allclose(np.mod(rf[:, 0], 360), np.mod(d.waveform[:, 0], 360), atol=0.01)
    assert len(d.to_fslmrs()['amp']) == d.n and max(d.to_fslmrs()['amp']) == pytest.approx(d.meta['w1max_hz'])
    assert max(d.to_fslmrs(tp_ms=10.0)['amp']) == pytest.approx(2 * d.meta['w1max_hz'])   # played faster


@pytest.mark.parametrize('kind, tp, bw, peak_ut', [('exc', 7.2, 2247.0, 13.5), ('ref', 7.0, 1342.0, 13.5)])
def test_universal_pulses_meet_the_published_targets(kind, tp, bw, peak_ut):
    """Saleh 2019 Table 1: duration, bandwidth (within 10 %), peak B1 at most 13.5 uT at the
    engines' scaling, asymmetric real waveform; in-slice >= 0.8 and out-of-slice <= 0.02; the
    refocusing pulse's spin echo summed over its slab >= 0.85 with no phase twist across it
    (the first design inverted well but its echo twisted 2.2 cycles: 0.2, ~4 % PRESS signal)."""
    p = pl.universal(kind)
    assert p.tp_ms == tp and p.n == 256 and p.waveform[0, 1] < 0.02 and p.waveform[-1, 1] < 0.02
    assert set(np.unique(p.waveform[:, 0])) <= {0.0, 180.0}
    env = p.waveform[:, 1]
    assert not np.allclose(env, env[::-1], atol=0.05)                                 # asymmetric
    assert pl.bandwidth_hz(p, span_hz=4000, points=8001) == pytest.approx(bw, rel=0.10)
    assert np.max(np.abs(p.to_array()[0])) / 42.577 <= peak_ut + 0.05
    off = np.linspace(-4000, 4000, 801)
    m = pl.bloch_profile(p, off)
    inside, outside = np.abs(off) <= bw / 2, np.abs(off) >= 0.75 * bw
    mxy = np.abs(m[0] + 1j * m[1])
    assert np.mean(mxy[inside] if kind == 'exc' else -m[2][inside]) > 0.8
    assert np.mean(mxy[outside]) < 0.02
    from tests.validation.design_universal_pulses import figures
    f = figures(p, bw)
    if kind == 'ref':
        assert f['slab_echo'] >= 0.85 and abs(f['echo_slope_ms']) < 0.05
    else:   # after the slice rephaser (from its peak, as the engines rephase): the first design
        # kept 0.58 of the slab signal; a short peak-to-end time is what asymmetry is for
        assert f['slab_signal'] >= 0.9 and f['rephase_ms'] < 2.0
    with pytest.raises(ValueError):
        pl.universal('edit')


def test_goia_has_gradient_column_and_edges_full_gradient():
    g = pl.make_standard('goia-wurst')
    assert g.is_gradient_modulated and g.waveform.shape[1] == 4
    grad = g.waveform[:, 3]
    assert grad[0] == pytest.approx(grad.max()) and grad[g.n // 2] == pytest.approx(0.1 * grad.max(), rel=0.05)
    with pytest.raises(ValueError, match='gmax'):
        pl.goia(4.5, 45.0, 0.1)


def test_writers_round_trip_through_the_loader(tmp_path):
    for name, (factory, ext) in pl.STANDARD.items():
        p = factory()
        path = p.write(str(tmp_path / f'{name}{ext}'))
        rf = read_waveform(path)
        assert rf.shape[0] == p.n
        assert np.allclose(rf[:, 1] / rf[:, 1].max(), p.waveform[:, 1], atol=1e-6)
        assert np.allclose(np.mod(rf[:, 0], 360), np.mod(p.waveform[:, 0], 360), atol=0.01)
        if p.is_gradient_modulated:
            assert np.allclose(rf[:, 3], p.waveform[:, 3], atol=1e-6)
    with pytest.raises(ValueError, match='gradient'):
        pl.make_standard('goia-wurst').to_pta(str(tmp_path / 'x.pta'))
    rf_file = pl.make_standard('sinc-ref').to_rf(str(tmp_path / 'sinc.RF'))
    assert read_waveform(rf_file).shape == (256, 3)


def test_fslmrs_and_array_exports():
    p = pl.make_standard('sinc-ref')
    block = p.to_fslmrs()
    assert block['time'] == pytest.approx(0.005) and len(block['amp']) == p.n
    assert max(block['amp']) == pytest.approx(scale_waveform(p.waveform, 0.005, 'ref')[1].max())
    assert block['grad'] == [0.0, 0.0, 0.0]
    g = pl.make_standard('goia-wurst').to_fslmrs(grad_mt_per_m=12.0)
    assert len(g['grad']) == 3 and len(g['grad'][0]) == 512 and max(g['grad'][0]) == pytest.approx(12.0)
    b1, dt = p.to_array()
    assert b1.dtype == complex and dt.sum() == pytest.approx(0.005)


def test_resolver(tmp_path):
    path = pl.resolve_pulse('standard:goia-wurst', str(tmp_path))
    assert path.endswith('std_goia-wurst.txt') and os.path.exists(path)
    assert pl.resolve_pulse('standard:goia-wurst', str(tmp_path)) == path      # cached
    assert pl.resolve_pulse('/some/file.pta', str(tmp_path)) == '/some/file.pta'
    with pytest.raises(ValueError, match='Unknown standard pulse'):
        pl.resolve_pulse('standard:nope', str(tmp_path))


@pytest.mark.parametrize('cls_path', [
    'basisremy.backends.fida_backends.FidaPressShaped',
    'basisremy.backends.fida_backends.FidaSemiLaserShaped',
    'basisremy.backends.fida_backends.FidaSteamShaped',
    'basisremy.backends.fida_backends.FidaSpinEchoShaped',
    'basisremy.backends.fida_backends.FidaMegaPressShaped',
    'basisremy.backends.fida_backends.FidaMegaSpecialShaped',
    'basisremy.backends.fida_backends.FidaOnePulse',
    'basisremy.backends.spinach_backend.SpinachPressShaped',
    'basisremy.backends.spinach_backend.SpinachSemiLaserShaped',
    'basisremy.backends.vespa_backend.VespaBackend',
    'basisremy.backends.spant_backend.SpantBackend',
    'basisremy.backends.custom_backends.CustomSLaser',
])
def test_real_pulse_backends_start_with_open_pulse(cls_path):
    """Every pulse field starts with a catalogue pulse (replaced by a vendor file)."""
    import importlib
    mod, cls = cls_path.rsplit('.', 1)
    b = getattr(importlib.import_module(mod), cls)()
    keys = [k for k in b.file_selection if k in ('Path to Pulse', 'Edit Pulse Path')]
    assert keys
    for k in keys:
        v = b.mandatory_params[k]
        assert pl.is_standard(v) and pl.standard_name(v) in pl.STANDARD, (cls, k, v)


def test_siemens_pulse_names_pick_the_refocusing_family():
    assert pl.siemens_refocusing(['rf_exc', 'hsn_sl', 'hsn_ph']) == ('standard:hs4-ref', 3.5)
    assert pl.siemens_refocusing(['ss_rf_exc', 'ss_rf_pi_sl', 'ss_rf_pi_ph']) is None
    assert pl.siemens_refocusing(None) is None


@pytest.mark.parametrize('backend', ['FidaSemiLaserShaped', 'SpinachSemiLaserShaped'])
def test_cmrr_semilaser_twix_fills_a_hyperbolic_secant_pulse(backend, example_data_dir):
    """The CMRR sLASER twix names 'hsn_sl'/'hsn_ph' slots: the sheet takes HS4 instead of GOIA."""
    import glob
    from basisremy.core.basisremy import BasisREMY
    f = glob.glob(os.path.join(example_data_dir, 'BasisREMY_testDatasets', 'Dataset_27_Siemens_sLASER', '*.dat'))
    if not f or os.path.getsize(f[0]) < 4096:
        pytest.skip("Siemens sLASER twix not available")
    br = BasisREMY(backend)
    params, _ = br.backend.parseREMY(br.runREMY(import_fpath=f[0]))
    assert (params['Path to Pulse'], params['RefTp']) == ('standard:hs4-ref', 3.5)
