"""BasisREMY's own universal pulses on every engine.

PRESS (TE 35 ms) and MEGA-PRESS (TE 68 ms) at 3 T, designed with standard:universal-exc /
universal-ref / sincgauss-edit and run through a design (.seq) on each engine that takes it;
MRSCloud is also run with its own bundled universal waveforms as the reference (those files are
compared against, never distributed). Prints markdown agreement tables and saves the FIDs.

    BASISREMY_HOME=$PWD python -m tests.validation.universal_pulses_run [--dry] [--engines A,B] [--out DIR]
"""
import argparse
import os
import time

import numpy as np

from basisremy.core import sequence_design as sd
from basisremy.core.basisremy import BasisREMY
from basisremy.core.metabolite_identity import translate_metabolites
from tests.validation.cross_engine import PANEL, agreement_table, format_table

B0, BW, N = 3.0, 2000.0, 2048
SHEET = {'Bfield': B0, 'Samples': N, 'Bandwidth': BW}
PULSES = {'exc': ('standard:universal-exc', 7.2), 'ref': ('standard:universal-ref', 7.0),
          'edit': ('standard:sincgauss-edit', 15.0)}
RUNS = {'PRESS': (35.0, PANEL, ['FSL-MRS', 'FID-A', 'Spinach', 'Spant', 'Vespa', 'MRSCloud']),
        'MEGA-PRESS': (68.0, ['NAA', 'Cr', 'Glu', 'GABA', 'GSH'], ['FSL-MRS', 'FID-A', 'Spant', 'MRSCloud'])}
MRSCLOUD_REF = 'MRSCloud (own universal files)'


def design(kind, te, out_dir):
    sheet = dict(SHEET)
    if kind == 'MEGA-PRESS':
        # the designer places a pulse by its time centre: the published TE1 of 13.1 ms leaves the
        # 7.2 ms excitation and 7.0 ms refocusing pulse overlapping by 0.55 ms (the universal
        # sequence relies on the late peak of its asymmetric excitation), so the shortest TE1
        # that fits with the gradient ramps is used here
        sheet.update({'Tau 1': 15.2, 'TE2': te - 15.2})
    d = sd.recommend(kind, te, sheet)
    for role in d.pulses:
        d.pulses[role] = dict(zip(('source', 'dur'), PULSES[role]))
    errs = sd.problems(d)
    if errs:
        raise ValueError(' '.join(errs))
    return d, sd.write_seq(d, os.path.join(out_dir, f"universal_{kind.replace('-', '_')}.seq"))


def _keys(b, metabs):
    back = {}
    for m in metabs:
        k = translate_metabolites([m], b.metabs.keys())
        if k and k[0] not in back:
            back[k[0]] = m
    return back


def _run(b, metabs, extra=None):
    back = _keys(b, metabs)
    params = {**b.optional_params, **b.mandatory_params}
    params.update({'Bfield': B0, 'Samples': N, 'Bandwidth': BW, 'Center Freq': B0 * 42.577,
                   'Linewidth': 1.0, 'Metabolites': list(back)})
    params.update(extra or {})
    t0 = time.time()
    out = b.run_simulation(params)
    result = {}
    for name, fid in out.items():
        base, _, tag = name.partition(' (')
        if base in back:
            result[back[base] + (' (' + tag if tag else '')] = np.asarray(fid, dtype=complex)
    return result, time.time() - t0


def run_design(kind, d, path, category, metabs, dry):
    br = BasisREMY('FidaIdeal')
    plan = sd.apply(br, d, path, category)
    print(f"  {category}: {plan.status}" + (f" - {' '.join(plan.notes)}" if plan.notes else ''), flush=True)
    if plan.status == 'no' or dry:
        return None, 0.0
    extra = {'System': 'Siemens'} if category == 'MRSCloud' else {}
    return _run(br.backend, metabs, extra)


def run_mrscloud_reference(kind, te, metabs, dry):
    br = BasisREMY('MRSCloud')
    b = br.backend
    b.set_mode('Universal')
    extra = {'System': 'Siemens', 'Localization': 'PRESS', 'TE': te,
             'Sequence': 'MEGA' if kind == 'MEGA-PRESS' else 'UnEdited'}
    if kind == 'MEGA-PRESS':
        extra.update({'Edit On': 1.9, 'Edit Off': 7.5, 'Edit Tp': 15.0})
    print(f"  {MRSCLOUD_REF}: {extra['Sequence']} / PRESS, Universal_Siemens", flush=True)
    if dry:
        return None, 0.0
    return _run(b, metabs, extra)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dry', action='store_true', help='designs and plans only, no simulation')
    ap.add_argument('--engines', default=None, help='comma-separated engine categories')
    ap.add_argument('--out', default=os.path.join('tests', 'validation', 'out'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    stamp = time.strftime('%Y-%m-%d')
    saved = {}
    for kind, (te, metabs, engines) in RUNS.items():
        engines = [e for e in engines if not a.engines or e in a.engines.split(',')]
        print(f"\n# {kind} TE {te:g} ms, 3 T, pulses {', '.join(f'{r}={s} {t:g} ms' for r, (s, t) in PULSES.items() if r in sd.roles(kind))}")
        d, path = design(kind, te, a.out)
        results, timings = {}, {}
        for cat in engines:
            try:
                fids, dt = run_design(kind, d, path, cat, metabs, a.dry)
            except Exception as exc:                        # noqa: BLE001 - report and carry on
                print(f"  !! {cat} failed: {exc}", flush=True)
                continue
            if fids:
                results[cat], timings[cat] = fids, dt
        if not a.engines or 'MRSCloud' in a.engines:
            try:
                fids, dt = run_mrscloud_reference(kind, te, metabs, a.dry)
                if fids:
                    results[MRSCLOUD_REF], timings[MRSCLOUD_REF] = fids, dt
            except Exception as exc:                        # noqa: BLE001
                print(f"  !! {MRSCLOUD_REF} failed: {exc}", flush=True)
        if a.dry or not results:
            continue
        ref = 'FSL-MRS' if 'FSL-MRS' in results else next(iter(results))
        print(f"\n## {kind}: engines with our pulses, reference {ref}\n")
        print(format_table(agreement_table({k: v for k, v in results.items() if k != MRSCLOUD_REF}, ref, BW, B0), timings))
        if MRSCLOUD_REF in results and 'MRSCloud' in results:
            print(f"\n## {kind}: MRSCloud with our pulses vs its own universal files\n")
            print(format_table(agreement_table({MRSCLOUD_REF: results[MRSCLOUD_REF], 'MRSCloud': results['MRSCloud']},
                                               MRSCLOUD_REF, BW, B0), timings))
        for eng, fids in results.items():
            for m, fid in fids.items():
                saved[f"{kind}|{eng}|{m}"] = fid
    if saved:
        out = os.path.join(a.out, f'universal_pulses_{stamp}.npz')
        np.savez(out, **saved)
        print(f"\nFIDs saved to {out}")


if __name__ == '__main__':
    main()
