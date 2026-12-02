"""Design BasisREMY's own universal refocusing / excitation pulses (Saleh et al. 2019 targets).

Optimises a real (amplitude-modulated) waveform written as a sine series, scaled exactly as the
engines scale a vendor file (core.rf_pulses.scale_waveform), against the published duration,
bandwidth and peak B1. The refocusing pulse is optimised for its spin echo summed over the slab
(beta^2, phase included): an asymmetric pulse that only inverts leaves a phase twist across the
slab that cancels most of the PRESS signal. Prints the coefficients that core.pulse_library
stores; it needs only numpy and scipy (minutes to an hour).

The stored refocusing pulse came from a multi-start search (30 Nov 2026): SLSQP with peak B1 as
a constraint, first to beta^2 = -1 point by point over the pass band (0.42 bw) from an apodised
sinc centred at 0.45 of the pulse, then to the slab-summed echo below. The SLSQP path depends on
round-off, so a run from scratch lands elsewhere; 'ref' therefore re-tunes from the stored pulse.

The stored excitation came from a multi-start search (2 Dec 2026): L-BFGS-B on the profile loss
plus the slab signal after the slice rephaser (from the amplitude peak to the end, as the engines
rephase), from apodised sincs peaked at 0.6-0.85 of the pulse with weight 2/4/8, then the five
best again with weight 16/32. Kept: peak start 0.85, weight 32 (slab signal 0.912, rephase
1.42 ms; a start at 0.6 reached 0.916 but nearly symmetric, rephase 3.15 ms, which defeats the
short TE1 an asymmetric excitation is for). 'exc' also re-tunes from the stored pulse.

    python tests/validation/design_universal_pulses.py ref
    python tests/validation/design_universal_pulses.py exc
"""
import sys
import numpy as np
from scipy.optimize import minimize

from basisremy.core import pulse_library as pl
from basisremy.core.pulseq import rf_centre_s

N = 200                      # waveform samples (as the published pulses)
K = 24                       # sine-series terms
EXC_PHASE_WEIGHT = 32.0      # excitation: weight of the rephased slab signal in the loss
SOFT_PEAK = 30.0             # excitation: smoothing of the amplitude-peak position in the loss
SPAN_HZ = 4000.0
# published targets: duration ms, bandwidth Hz, peak B1 uT, kind
TARGETS = {'ref': (7.0, 1342.0, 13.5, 'ref'), 'exc': (7.2, 2247.0, 13.5, 'exc')}
GAMMA_HZ_PER_UT = 42.577


def waveform(c):
    t = (np.arange(N) + 0.5) / N
    return np.sin(np.pi * np.outer(np.arange(1, K + 1), t)).T @ c      # zero at both edges


def pulse(c, tp_ms, kind):
    env = waveform(c)
    return pl.Pulse('design', pl._matrix(180.0 * (env < 0), np.abs(env)), kind, tp_ms)


def beta(p, off):
    """Cayley-Klein beta after the pulse vs offset [Hz]: a refocusing pulse turns transverse
    magnetisation into beta^2 times its conjugate, so beta^2 = -1 (phase 0 pulse) is a perfect
    echo with no phase across the slab."""
    w1, dt = p.to_array()
    a = np.ones(off.size, complex)
    b = np.zeros(off.size, complex)
    for s, d in zip(w1, dt):
        bx, by, bz = 2 * np.pi * s.real * d, 2 * np.pi * s.imag * d, 2 * np.pi * off * d
        phi = np.maximum(np.sqrt(bx ** 2 + by ** 2 + bz ** 2), 1e-30)
        sn = np.sin(phi / 2)
        aj = np.cos(phi / 2) - 1j * bz / phi * sn
        bj = -1j * (bx + 1j * by) / phi * sn
        a, b = aj * a - np.conj(bj) * b, bj * a + np.conj(aj) * b
    return b


def rephase_s(p, soft=None):
    """Excitation: the slice rephaser runs from the pulse's reference point to its end, and the
    engines and the designer take that point at the amplitude peak (core.pulseq.rf_centre_s,
    FID-A's rfCentre). ``soft`` (> 0) smooths the peak position for the optimiser."""
    env = np.abs(p.waveform[:, 1])
    tp = p.tp_ms * 1e-3
    if soft is None:
        return tp - rf_centre_s(env, tp / env.size, 'exc')
    w = np.exp(soft * (env / env.max() - 1.0))
    return tp - float(np.sum(w * (np.arange(env.size) + 0.5)) / np.sum(w)) * tp / env.size


def slab_signal(p, bw_hz, soft=None, edge=0.5):
    """Excitation: Mxy summed over the slab (to ``edge`` bw) after the rephaser, in units of a
    perfect slab: a phase the rephaser cannot undo twists across the slab and cancels in the
    sum (the first design kept 0.58 of it at a 673 degree twist; a sinc keeps 0.92)."""
    off = np.linspace(-edge * bw_hz, edge * bw_hz, 301)
    m = pl.bloch_profile(p, off)
    return float(abs(np.mean((m[0] + 1j * m[1]) * np.exp(-2j * np.pi * off * rephase_s(p, soft)))))


def figures(p, bw_hz):
    off = np.linspace(-SPAN_HZ, SPAN_HZ, 801)
    m = pl.bloch_profile(p, off)
    inside = np.abs(off) <= bw_hz / 2
    outside = np.abs(off) >= 0.75 * bw_hz                                 # 25 % transition band
    mxy = np.abs(m[0] + 1j * m[1])
    w1 = p.to_array()[0]
    peak_ut = float(np.max(np.abs(w1))) / GAMMA_HZ_PER_UT
    if p.kind == 'exc':
        return dict(inside=float(np.mean(mxy[inside])), outside=float(np.mean(mxy[outside])),
                    slab_signal=slab_signal(p, bw_hz), rephase_ms=rephase_s(p) * 1e3,
                    peak_ut=peak_ut, bw=pl.bandwidth_hz(p, span_hz=SPAN_HZ, points=8001))
    off_s = np.linspace(-1500, 1500, 3001)
    return dict(inside=float(np.mean(-m[2][inside])), outside=float(np.mean(mxy[outside])),
                slab_echo=slab_echo(p, off_s, bw_hz),
                echo_slope_ms=float(np.polyfit(off[inside], np.unwrap(np.angle(-beta(p, off[inside]) ** 2)),
                                               1)[0] / (2 * np.pi) * 1e3),
                peak_ut=peak_ut, bw=pl.bandwidth_hz(p, span_hz=SPAN_HZ, points=8001))


def slab_echo(p, off, bw_hz):
    """Spin echo of one refocusing pulse summed over the slab (offsets under the slice gradient),
    in units of a perfect slab of the target bandwidth: a phase twist cancels in the sum."""
    return float(abs(np.sum(beta(p, off) ** 2)) * (off[1] - off[0]) / bw_hz)


def loss(c, tp_ms, bw_hz, b1_ut, kind):
    p = pulse(c, tp_ms, kind)
    off = np.linspace(-SPAN_HZ, SPAN_HZ, 241)
    m = pl.bloch_profile(p, off)
    # the profile crosses half way at +-bw/2: pass band to 0.42 bw, stop band from 0.58 bw
    inside = np.abs(off) <= 0.42 * bw_hz
    outside = np.abs(off) >= 0.58 * bw_hz
    mxy2 = m[0] ** 2 + m[1] ** 2
    err = np.mean((1.0 - mxy2[inside]) ** 2) + 3.0 * np.mean(mxy2[outside]) + np.mean((1.0 - m[2][outside]) ** 2)
    if kind == 'exc':      # what is left after the rephaser must be flat across the slab
        err += EXC_PHASE_WEIGHT * (1.0 - slab_signal(p, bw_hz, soft=SOFT_PEAK, edge=0.42)) ** 2
    peak = np.max(np.abs(p.to_array()[0])) / GAMMA_HZ_PER_UT
    return err + 10.0 * max(0.0, peak - b1_ut) ** 2


def loss_slab(c, tp_ms, bw_hz):
    """Refocusing: the echo summed over the slab (to 0.5 bw), as the voxel sees it, with the
    out-of-slice inversion (from 0.58 bw) and excitation (from 0.75 bw) kept down."""
    off = np.linspace(-SPAN_HZ, SPAN_HZ, 321)
    b = beta(pulse(c, tp_ms, 'ref'), off)
    b2 = np.abs(b) ** 2
    mxy = 2 * np.sqrt(np.clip(b2 * (1 - b2), 0, None))            # |Mxy| from Mz = 1
    return float((1.0 - abs(np.mean(b[np.abs(off) <= 0.5 * bw_hz] ** 2))) ** 2
                 + 2.0 * np.mean(b2[np.abs(off) >= 0.58 * bw_hz])
                 + 20.0 * np.mean(mxy[np.abs(off) >= 0.75 * bw_hz]) ** 2)


def ref_constraints(tp_ms, bw_hz, b1_ut):
    """Peak B1 within b1_ut; at least half inverted at +-0.45 bw (bandwidth >= 0.9 bw)."""
    return [{'type': 'ineq', 'fun': lambda c: b1_ut - float(np.max(np.abs(
                pulse(c, tp_ms, 'ref').to_array()[0]))) / GAMMA_HZ_PER_UT},
            {'type': 'ineq', 'fun': lambda c: np.abs(beta(pulse(c, tp_ms, 'ref'),
                                                          np.array([-0.45, 0.45]) * bw_hz)) ** 2 - 0.5}]


def start(kind):
    """The stored pulse (the searches that found them are described above)."""
    return pl._UNIVERSAL[kind][2].copy()


def main(kind):
    tp, bw, b1, k = TARGETS[kind]
    c0 = start(kind)
    print('start', figures(pulse(c0, tp, k), bw))
    if kind == 'ref':
        res = minimize(loss_slab, c0, args=(tp, bw), method='SLSQP', constraints=ref_constraints(tp, bw, b1),
                       options={'maxiter': 1500, 'ftol': 1e-11, 'eps': 1e-6})
    else:
        res = minimize(loss, c0, args=(tp, bw, b1, k), method='L-BFGS-B',
                       options={'maxiter': 600, 'maxfun': 40000, 'ftol': 1e-12, 'gtol': 1e-8, 'eps': 1e-6})
    c = res.x / np.max(np.abs(waveform(res.x)))
    f = figures(pulse(c, tp, k), bw)
    print('result', f, 'iterations', res.nit)
    lossf = (lambda x: loss_slab(x, tp, bw)) if kind == 'ref' else (lambda x: loss(x, tp, bw, b1, k))
    if not (lossf(c) < lossf(c0) and f['peak_ut'] <= b1 + 0.05 and abs(f['bw'] - bw) <= 0.10 * bw):
        print('no better pulse within the targets: the stored one is kept')      # SLSQP can jump far
        c = c0
    print(f"{kind.upper()}_COEF = np.array([")
    for i in range(0, K, 6):
        print('    ' + ', '.join(f'{v: .6f}' for v in c[i:i + 6]) + ',')
    print('])')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'ref')
