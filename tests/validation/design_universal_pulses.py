"""Design BasisREMY's own universal refocusing / excitation pulses (Saleh et al. 2019 targets).

Optimises a real (amplitude-modulated) waveform written as a sine series, scaled exactly as the
engines scale a vendor file (core.rf_pulses.scale_waveform), against the published duration,
bandwidth and peak B1. Prints the coefficients that core.pulse_library stores. Run it to
reproduce or re-tune them; it needs only numpy and scipy.

    python tests/validation/design_universal_pulses.py ref
    python tests/validation/design_universal_pulses.py exc
"""
import sys
import numpy as np
from scipy.optimize import minimize

from basisremy.core import pulse_library as pl

N = 200                      # waveform samples (as the published pulses)
K = 24                       # sine-series terms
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
                    peak_ut=peak_ut, bw=pl.bandwidth_hz(p, span_hz=SPAN_HZ, points=8001))
    return dict(inside=float(np.mean(-m[2][inside])), outside=float(np.mean(mxy[outside])),
                peak_ut=peak_ut, bw=pl.bandwidth_hz(p, span_hz=SPAN_HZ, points=8001))


def loss(c, tp_ms, bw_hz, b1_ut, kind):
    p = pulse(c, tp_ms, kind)
    off = np.linspace(-SPAN_HZ, SPAN_HZ, 241)
    m = pl.bloch_profile(p, off)
    # the profile crosses half way at +-bw/2: pass band to 0.42 bw, stop band from 0.58 bw
    inside = np.abs(off) <= 0.42 * bw_hz
    outside = np.abs(off) >= 0.58 * bw_hz
    mxy2 = m[0] ** 2 + m[1] ** 2
    if kind == 'exc':
        err = np.mean((1.0 - mxy2[inside]) ** 2) + 3.0 * np.mean(mxy2[outside]) + np.mean((1.0 - m[2][outside]) ** 2)
    else:
        err = np.mean((m[2][inside] + 1.0) ** 2) + np.mean((m[2][outside] - 1.0) ** 2) + 3.0 * np.mean(mxy2[outside])
    peak = np.max(np.abs(p.to_array()[0])) / GAMMA_HZ_PER_UT
    return err + 10.0 * max(0.0, peak - b1_ut) ** 2


def start(kind):
    """Asymmetric apodised sinc: peak before (ref) / after (exc) the middle."""
    t = (np.arange(N) + 0.5) / N
    centre = 0.4 if kind == 'ref' else 0.8
    lobes = 4.5 if kind == 'ref' else 4.0                  # ~ duration x bandwidth / 2
    x = (t - centre) * 2 * lobes
    env = np.sinc(x) * np.cos(np.pi * (t - 0.5)) ** 2
    basis = np.sin(np.pi * np.outer(np.arange(1, K + 1), t)).T
    return np.linalg.lstsq(basis, env, rcond=None)[0]


def main(kind):
    tp, bw, b1, k = TARGETS[kind]
    c0 = start(kind)
    print('start', figures(pulse(c0, tp, k), bw))
    res = minimize(loss, c0, args=(tp, bw, b1, k), method='L-BFGS-B',
                   options={'maxiter': 600, 'maxfun': 40000, 'ftol': 1e-12, 'gtol': 1e-8, 'eps': 1e-6})
    c = res.x / np.max(np.abs(waveform(res.x)))
    print('result', figures(pulse(c, tp, k), bw), 'iterations', res.nit)
    print(f"{kind.upper()}_COEF = np.array([")
    for i in range(0, K, 6):
        print('    ' + ', '.join(f'{v: .6f}' for v in c[i:i + 6]) + ',')
    print('])')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'ref')
