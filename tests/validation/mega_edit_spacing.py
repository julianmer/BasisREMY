"""Does the spacing of the MEGA-PRESS editing pulses matter? (run on altivolus, FSL-MRS, ~1 min)

    python -m tests.validation.mega_edit_spacing [TE]

Three ideal-pulse MEGA-PRESS runs at one TE (default 68 ms), same readout, GABA editing at 1.9 ppm:

    designer   the designer's layout: editing pulses at TE1 + TE2/4 and TE1 + 3 TE2/4 (TE2/2 apart)
    te/2       the same design with the editing pulses TE/4 either side of the second refocusing
               pulse (TE/2 apart)
    fsl-mrs    FSL-MRS's own MEGA-PRESS (FID-A's Siemens timing, TE/2 apart, another TE1 / TE2)

For each metabolite it prints the DIFF spectrum's integral and peak over 2.8-3.2 ppm, and the
correlation of each DIFF spectrum with the te/2 one.
"""

import os
import sys
import tempfile

import numpy as np

from basisremy.core import sequence_design as sd
from basisremy.core.basisremy import BasisREMY

B0, BW, N = 2.89, 2000.0, 2048
METABS = ['GABA', 'Glu', 'Gln', 'GSH', 'NAA']


def _write(d, path, half_te_apart):
    """The design as a .seq; with ``half_te_apart`` the editing pulses go to ref2 -/+ TE/4."""
    own = sd.events
    if half_te_apart:
        def moved(design):
            ev = own(design)
            ref2 = [e['centre'] for e in ev if e['role'] == 'ref'][-1]
            edits = [e for e in ev if e['role'] == 'edit']
            edits[0]['centre'], edits[1]['centre'] = ref2 - design.te / 4, ref2 + design.te / 4
            return sorted(ev, key=lambda e: e['centre'])
        sd.events = moved
    try:
        return sd.write_seq(d, path)
    finally:
        sd.events = own


def _simulate(br, te, seq_file=None):
    b = br.backends['FSL-MRS']
    br.set_backend('FSL-MRS')
    b.set_mode('Custom' if seq_file else 'Simple')
    params = {**b.optional_params, **b.mandatory_params, 'Sequence': 'MEGA-PRESS', 'TE': te,
              'Bfield': B0, 'Samples': N, 'Bandwidth': BW, 'Linewidth': 2.0,
              'Edit On': 1.9, 'Edit Off': 7.5, 'Metabolites': METABS, 'Custom Sequence': seq_file}
    out = b.run_simulation(params)
    if b.last_failures:
        raise RuntimeError(f"failed: {b.last_failures}")
    return {m: np.fft.fftshift(np.fft.fft(out[f'{m} (DIFF)'])) for m in METABS}


def main(te=68.0):
    br = BasisREMY('FSL-MRS')
    d = sd.recommend('MEGA-PRESS', te, {'Samples': N, 'Bandwidth': BW, 'Bfield': B0})
    edits = [e['centre'] for e in sd.events(d) if e['role'] == 'edit']
    print(f"TE {te:g} ms, TE1 {d.timing['TE1']:g}, TE2 {d.timing['TE2']:g}; designer editing "
          f"pulses at {edits[0]:.2f} and {edits[1]:.2f} ms ({edits[1] - edits[0]:.2f} apart; "
          f"TE/2 = {te / 2:g})")
    with tempfile.TemporaryDirectory() as tmp:
        runs = {'designer': _simulate(br, te, _write(d, os.path.join(tmp, 'designer.seq'), False)),
                'te/2': _simulate(br, te, _write(d, os.path.join(tmp, 'half_te.seq'), True)),
                'fsl-mrs': _simulate(br, te)}
    ppm = np.linspace(-BW / 2, BW / 2, N) / (B0 * 42.577) + 4.65
    win = (ppm > 2.8) & (ppm < 3.2)
    print(f"\n{'metabolite':10s} {'layout':9s} {'integral 2.8-3.2':>17s} {'peak':>10s} "
          f"{'r vs te/2':>10s}")
    for m in METABS:
        ref = runs['te/2'][m]
        for name, specs in runs.items():
            s = specs[m]
            r = abs(np.vdot(ref, s)) / (np.linalg.norm(ref) * np.linalg.norm(s) or 1.0)
            print(f"{m:10s} {name:9s} {s.real[win].sum():17.4g} {np.abs(s[win]).max():10.4g} "
                  f"{r:10.4f}")


if __name__ == '__main__':
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 68.0)
