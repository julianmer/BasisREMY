####################################################################################################
#                                          capability.py                                           #
####################################################################################################
#                                                                                                  #
# Purpose: What can BasisREMY be used for? For every local test dataset and every simulation       #
#          entry (engine x pulse model) measure three levels: the file reads, the fields that      #
#          entry marks mandatory are all filled from the header ("complete"), and one metabolite   #
#          simulates - with no typing ("auto"), with only values the GUI fills in itself as        #
#          recommended (sequence_setup.recommended, "recommended"), or after the other blanks      #
#          were filled with the completion rules below ("completed"); a blank no rule fills (a     #
#          vendor pulse file) is "needs-input" and is not simulated. Rows go to a CSV that the     #
#          poster table and the per-field panel are rendered from.                                 #
#                                                                                                  #
#          python -m tests.validation.capability [--no-sim] [--engines FID-A,spant] [--out x.csv]  #
#          --all-data adds every other scan under example_data (BigGABA, spec2nii tests, ...),     #
#          one per source (Big GABA site, spec2nii test set, REMY test set), vendor, format,       #
#          sequence, scanner software and field; --shard i/N runs every N-th dataset so N          #
#          processes can share the work.                                                           #
#                                                                                                  #
####################################################################################################

import argparse
import contextlib
import csv
import glob
import io
import os
import re
import sys
import time
import traceback

import numpy as np

from basisremy.core.basisremy import BasisREMY
from basisremy.core.metabolite_identity import translate_metabolites
from basisremy.core import sequence_setup

ROOT = 'example_data/BasisREMY_testDatasets'      # Julian's test datasets (Datasets_BasisREMY_Oct2026.xlsx)
OLD_ROOT = 'example_data/REMY_tests'              # the earlier set: only what ROOT lacks (NIfTI-MRS, Dataset_99)
BLANK = (None, '', 'missing input', 'select option')

# ---- datasets -------------------------------------------------------------------------------------
FORMATS = [   # (format label, vendor, glob under a dataset folder)
    ('GE P-file',      'GE',      '**/*.7'),
    ('Philips SPAR',   'Philips', '**/*[Aa]ct.SPAR'),
    ('Siemens twix',   'Siemens', '**/*.dat'),
    ('Siemens DICOM',  'Siemens', '**/*.IMA'),
    ('Siemens RDA',    'Siemens', '**/*.rda'),
    ('Bruker method',  'Bruker',  '**/*method'),
]


def discover():
    """One representative file per dataset folder (+ each NIfTI-MRS file)."""
    rows = []
    names = {os.path.basename(d) for d in glob.glob(f'{ROOT}/Dataset_*')}
    folders = sorted(glob.glob(f'{ROOT}/Dataset_*')) + \
        sorted(d for d in glob.glob(f'{OLD_ROOT}/Dataset_*') if os.path.basename(d) not in names)
    for d in folders:
        for fmt, vendor, pat in FORMATS:
            files = [f for f in sorted(glob.glob(os.path.join(d, pat), recursive=True))
                     if '_ecc' not in f and '_quant' not in f and not f.endswith(('.pdf', '.tex', '.log', '.csv'))]
            if files:
                rows.append({'dataset': os.path.basename(d), 'format': fmt, 'vendor': vendor, 'file': files[0]})
                break
    nifti = f'{ROOT}/Datasets_nifti' if os.path.isdir(f'{ROOT}/Datasets_nifti') else f'{OLD_ROOT}/Datasets_nifti'
    for f in sorted(glob.glob(f'{nifti}/*.nii.gz')):
        if '_ecc' in f or '_quant' in f:            # companions of the same dataset
            continue
        rows.append({'dataset': os.path.basename(f), 'format': 'NIfTI-MRS', 'vendor': 'NIfTI-MRS', 'file': f})
    return rows


# every scan under example_data outside REMY_tests (--all-data); water references are not datasets
EXTRA_ROOTS = ['example_data/BigGABA', 'example_data/BigGABA_G1P_S01', 'example_data/BigGABA_P1P_S01',
               'example_data/BigGABA_S1P_S01', 'example_data/spec2nii_tests', 'example_data/pulseq_tutorial']
EXTRA_FILES = ['example_data/example_data.nii.gz']
_WATER = re.compile(r'_ref\b|_ref\.|h2o|wref|ws_off|unsup', re.I)


def _kind(path):
    """(format, vendor) of a data file from its name, None for anything else. spec2nii's
    NIfTI outputs are not separate scans; DICOM is one file per series directory."""
    n, parts = path.lower(), path.lower().split(os.sep)
    if n.endswith('.7'):
        return 'GE P-file', 'GE'
    if n.endswith('.spar'):
        return 'Philips SPAR', 'Philips'
    if n.endswith('.dat'):
        if os.path.exists(os.path.join(os.path.dirname(path), 'acqp')):
            return None                                      # a Bruker scan's own .dat files
        return 'Siemens twix', 'Siemens'
    if n.endswith('.ima'):
        return 'Siemens DICOM', 'Siemens'
    if n.endswith('.rda'):
        return 'Siemens RDA', 'Siemens'
    if os.path.basename(n) == 'method':
        return 'Bruker method', 'Bruker'
    if n.endswith(('.nii.gz', '.nii')) and 'spec2nii_tests' not in parts:
        return 'NIfTI-MRS', 'NIfTI-MRS'
    if n.endswith('.dcm') and 'pdata' not in parts:          # Bruker pdata DICOMs are images
        vendor = next((v for k, v in (('philips', 'Philips'), ('ge', 'GE'), ('siemens', 'Siemens')) if k in parts),
                      'unknown')
        return f'{vendor} DICOM (.dcm)', vendor
    return None


_SPECTRUM_SOP = {'1.2.840.10008.5.1.4.1.1.4.2',     # MR Spectroscopy Storage
                 '1.3.12.2.1107.5.9.1',             # Siemens CSA non-image (spectroscopy before XA)
                 '1.3.46.670589.11.0.0.12.1'}       # Philips private MR spectrum


def _is_spectrum(path, fmt):
    """Bruker method files and DICOMs that hold an image, not a spectrum, are not datasets."""
    if fmt == 'Bruker method':
        with open(path, errors='ignore') as f:
            return '$PVM_SpecSWH' in f.read()
    if fmt.endswith('(.dcm)'):
        import pydicom
        return str(pydicom.dcmread(path, stop_before_pixels=True).get('SOPClassUID', '')) in _SPECTRUM_SOP
    return True


def _source(dataset):
    """Where a scan outside REMY_tests comes from: its Big GABA site, its spec2nii test set, or
    its top folder."""
    parts = dataset.split('/')
    site = re.search(r'(?<![A-Za-z0-9])([GPS]\d)_?P(?![A-Za-z0-9])', dataset)
    if parts[0].startswith('BigGABA') and site:
        return f'Big GABA {site.group(1)}'
    if parts[0] == 'spec2nii_tests':
        return '/'.join(parts[:3])
    return parts[0]


def _scan_type(br, row):
    """(source, vendor, format, SVS / MRSI, scanner software, field, sequence) of a scan, from
    its header (SVS / MRSI from its path); the protocol name stands in for a sequence the
    recogniser does not know. Files that do not read group per source, format and SVS / MRSI;
    a header that tells none of these keeps its folder."""
    base = (row['source'], row['vendor'], row['format'], 'MRSI' if is_mrsi(row) else 'SVS')
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            m = br.runREMY(import_fpath=row['file'])
    except Exception:                               # noqa: BLE001
        return base + ('read-fail',)
    seq = recognise(m.get('Protocol'), m.get('Sequence'))
    try:
        field = round(float(m.get('B0')), 1)
    except (TypeError, ValueError):
        field = ''
    kind = (str(m.get('SoftwareVersion') or '').strip(), field,
            seq if seq != 'unknown' else str(m.get('Protocol') or ''))
    return base + (kind if any(kind) else (os.path.dirname(row['file']),))


def discover_all():
    """REMY_tests plus every other scan under example_data, one per source, vendor, format,
    scanner software, field and sequence (the first in path order: subject S01 of a Big GABA
    site). Repeats of the same acquisition add nothing."""
    rows, series = [dict(r, source='REMY_tests') for r in discover()], set()
    files = list(EXTRA_FILES)
    for root in EXTRA_ROOTS:
        for dirpath, _dirs, names in sorted(os.walk(root)):
            files += [os.path.join(dirpath, n) for n in sorted(names)]
    for path in files:
        kind = _kind(path)
        if not kind or not os.path.exists(path) or _WATER.search(os.path.basename(path)):
            continue
        if not _is_spectrum(path, kind[0]):
            continue
        if kind[0].endswith('DICOM') or kind[0].endswith('(.dcm)'):
            if os.path.dirname(path) in series:
                continue
            series.add(os.path.dirname(path))
        dataset = os.path.relpath(path, 'example_data')
        rows.append({'dataset': dataset, 'format': kind[0], 'vendor': kind[1], 'file': path,
                     'source': _source(dataset)})
    br, seen, keep = BasisREMY('FidaIdeal'), set(), []
    for r in rows:
        key = _scan_type(br, r)
        if key not in seen:
            seen.add(key)
            keep.append(r)
    return keep


# ---- sequence recogniser (harness only; the product one lives in Gusteau) --------------------------
_SEQ = [
    ('MEGA-sLASER', r'mega.?s?laser|mslaser'),
    ('MEGA-PRESS',  r'mega|mpress|meshcher'),
    ('HERMES',      r'hermes'),
    ('HERCULES',    r'hercules|herc(_acc)?\b'),
    ('sLASER',      r'slaser|oslaser|semi.?laser'),
    ('LASER',       r'(?<!s)laser'),
    ('SPECIAL',     r'special'),
    ('ISIS',        r'isis'),
    ('STEAM',       r'steam'),
    ('PRESS',       r'press|svs_se|svs_edit'),
    ('Spin Echo',   r'spin.?echo'),
    ('Pulse-acquire', r'pulse.?acquire'),
]


def _spar_mrsi(path):
    """A Philips SPAR with more than one spatial point (dim2 / dim3; spec_num_row counts averages) is MRSI,
    whatever its protocol name says (Dataset_39: '2D_sLASER_TE36', 16 x 16 spectra)."""
    try:
        with open(path, errors='ignore') as f:
            hdr = {k.strip(): v for k, v in (line.split(':', 1) for line in f
                                              if ':' in line and not line.startswith('!'))}
        return any(float(hdr.get(k, '1').strip() or 1) > 1 for k in ('dim2_pnts', 'dim3_pnts'))
    except (OSError, ValueError):
        return False


def sequence_of(ds, m):
    """The scan's sequence: from its protocol name (or REMY's Sequence field). An MRSI scan is its
    localising sequence (a CSI basis is that sequence's basis): BasisREMY appends it to a name
    that does not spell it out (csi_se -> Spin Echo, csi_fid -> Pulse-acquire, Bruker:CSI from
    the method's LocalizationMode); is_mrsi keeps SVS and MRSI apart."""
    return recognise(m.get('Protocol'), m.get('Sequence'))


def _bruker_mrsi(path):
    """A Bruker method file of the CSI method (Dataset_42: folder says PRESS, method Bruker:CSI)."""
    try:
        with open(path, errors='ignore') as f:
            return '<Bruker:CSI>' in f.read()
    except OSError:
        return False


def is_mrsi(ds):
    """A path naming MRSI / CSI (as discover_all groups scans), a Philips SPAR with several
    spatial points (Dataset_02: 'research/oslaser', Dataset_39: '2D_sLASER_TE36') or a Bruker
    CSI method."""
    return bool(re.search(r'mrsi|csi', ds['file'], re.I)) or \
        (ds['format'] == 'Philips SPAR' and _spar_mrsi(ds['file'])) or \
        (ds['format'] == 'Bruker method' and _bruker_mrsi(ds['file']))


def recognise(*texts):
    """Canonical sequence from the protocol name (or REMY's own Sequence field)."""
    for text in texts:
        if text:
            t = str(text).lower()
            for name, pat in _SEQ:
                if re.search(pat, t):
                    return name
    return 'unknown'


# ---- engine entries ----------------------------------------------------------------------------------
# label, pulse model, backend, {canonical sequence: params to set on the sheet}; 'design': the
# sequence designer's recommended design of that kind (core/sequence_design), saved as .seq and
# given to the engine - always when it is the only entry, else when a blank no rule fills is left
ENTRIES = [
    ('FID-A',    'ideal', 'FidaIdeal',           {'PRESS': {'Sequence': 'PRESS'}, 'STEAM': {'Sequence': 'STEAM'}, 'LASER': {'Sequence': 'LASER'}, 'SPECIAL': {'Sequence': 'Spin Echo'}, 'Spin Echo': {'Sequence': 'Spin Echo'}}),
    ('FID-A',    'ideal', 'FidaOnePulse',        {'Pulse-acquire': {}}),
    ('FID-A',    'ideal', 'FidaMegaPressIdeal',  {'MEGA-PRESS': {}}),
    ('FID-A',    'real',  'FidaPressShaped',     {'PRESS': {}}),
    ('FID-A',    'real',  'FidaSteamShaped',     {'STEAM': {}}),
    ('FID-A',    'real',  'FidaSemiLaserShaped', {'sLASER': {}}),
    ('FID-A',    'real',  'FidaMegaPressShaped', {'MEGA-PRESS': {}}),
    ('FSL-MRS',  'ideal', 'FSL-MRS',             {**{s: {'Sequence': s} for s in ('PRESS', 'STEAM', 'LASER', 'sLASER', 'MEGA-PRESS', 'HERMES', 'HERCULES', 'MEGA-sLASER')},
                                                  'SPECIAL': {'design': 'Spin Echo'}, 'Spin Echo': {'design': 'Spin Echo'}}),
    ('MRSCloud', 'real',  'MRSCloud',            {'PRESS': {'Sequence': 'UnEdited', 'Localization': 'PRESS', 'design': 'PRESS'},
                                                  'sLASER': {'Sequence': 'UnEdited', 'Localization': 'sLASER'},
                                                  'MEGA-PRESS': {'Sequence': 'MEGA', 'Localization': 'PRESS', 'design': 'MEGA-PRESS'},
                                                  'MEGA-sLASER': {'Sequence': 'MEGA', 'Localization': 'sLASER'},
                                                  'HERMES': {'Sequence': 'HERMES', 'Localization': 'PRESS'}}),
    ('Vespa',    'ideal', 'Vespa',               {'PRESS': {'Sequence': 'PRESS'}, 'STEAM': {'Sequence': 'STEAM'}, 'Spin Echo': {'Sequence': 'Spin Echo'}}),
    ('Vespa',    'real',  'Vespa',               {'PRESS': {'Sequence': 'PRESS shaped'}}),
    ('spant',    'ideal', 'Spant',               {'PRESS': {'Sequence': 'PRESS'}, 'STEAM': {'Sequence': 'STEAM'}, 'sLASER': {'Sequence': 'sLASER'}, 'MEGA-PRESS': {'Sequence': 'MEGA-PRESS'}, 'Spin Echo': {'Sequence': 'Spin Echo'}, 'Pulse-acquire': {'Sequence': 'Pulse-acquire'}}),
    ('spant',    'real',  'Spant',               {'PRESS': {'Sequence': 'PRESS shaped'}}),
    ('Spinach',  'ideal', 'Spinach',             {'PRESS': {'Sequence': 'PRESS'}, 'STEAM': {'Sequence': 'STEAM'}, 'LASER': {'Sequence': 'LASER'}, 'SPECIAL': {'Sequence': 'Spin Echo'}, 'Spin Echo': {'Sequence': 'Spin Echo'}}),
    ('Spinach',  'real',  'SpinachPressShaped',  {'PRESS': {}}),
    ('Spinach',  'real',  'SpinachSemiLaserShaped', {'sLASER': {}}),
    ('jbss',     'real',  'CustomSLaser',        {'sLASER': {}}),
]

# completion values for blanks (what a user would type / pick); recorded per row
COMPLETION = {
    'TE': 30.0, 'Samples': 2048, 'Bandwidth': 2000.0, 'Bfield': 3.0, 'TM': 10.0, 'Nucleus': '1H',
    'Linewidth': 1.0, 'Edit Pulse Path': 'standard:gauss-edit', 'TR': 2000.0,
}
# speed only (not counted as completion): tiny spatial grids, one metabolite
SPEED = {'nX': 2, 'nY': 2, 'fovX': 1.5, 'fovY': 1.5, 'Spatial Points': 5}


def _blank(v):
    return v is None or (isinstance(v, str) and v.strip().lower() in BLANK)


def complete(params, blanks, sequence, vendor):
    """Fill the listed blanks; return (params, list of filled keys)."""
    filled = []
    params = dict(params)
    for k in blanks:
        v = params.get(k)
        if k == 'Sequence' or not _blank(v):
            if k == 'Sequence':
                filled.append(k)                   # the entry's value is already set
            continue
        if k == 'Path to Pulse':
            v = 'standard:goia-wurst' if sequence in ('sLASER', 'LASER', 'MEGA-sLASER') else 'standard:sinc-ref'
        elif k == 'System':
            v = vendor if vendor in ('GE', 'Philips', 'Siemens') else 'Siemens'
        elif k == 'Center Freq':
            v = float(params.get('Bfield') or COMPLETION['Bfield']) * 42.577
        elif k in ('Tau 1', 'Tau 2'):
            v = float(params.get('TE') or COMPLETION['TE']) / 2.0
        elif k in ('sLASER TE1', 'sLASER TE2', 'sLASER TE3'):   # same symmetric split for every engine
            v = float(params.get('TE') or COMPLETION['TE']) * {'sLASER TE2': 0.5}.get(k, 0.25)
        elif k in COMPLETION:
            v = COMPLETION[k]
        else:
            continue                                # stays blank -> the run will raise
        params[k] = v
        filled.append(k)
    return params, filled


def evaluate(ds, entry, simulate=True):
    label, model, backend, seqs = entry
    row = {'dataset': ds['dataset'], 'format': ds['format'], 'vendor': ds['vendor'],
           'mrsi': 'MRSI' if is_mrsi(ds) else 'SVS',
           'engine': label, 'pulse_model': model, 'backend': backend, 'read': False,
           'sequence': '', 'protocol': '', 'supported': False, 'shown': '', 'blanks': '', 'filled': '',
           'recommended': '', 'level': '', 'error': '', 'seconds': 0.0}
    t0 = time.time()
    try:
        br = BasisREMY(backend)                     # fresh instance: no carry-over
        br.runREMY(import_fpath=ds['file'])
        row['read'] = True
        m = br._last_mrsinmrs
        row['protocol'] = str(m.get('Protocol') or '')
        br.set_backend(backend)
        b = br.backend
        row['sequence'] = sequence_of(ds, m)
    except Exception as exc:                        # noqa: BLE001
        row.update(level='read-fail', error=f'{type(exc).__name__}: {str(exc)[:160]}', seconds=time.time() - t0)
        return row
    if row['sequence'] not in seqs:
        row.update(level='unsupported', seconds=time.time() - t0)
        return row
    nucleus = str(m.get('Nucleus') or '1H')
    if nucleus not in b.nuclei or (nucleus != '1H' and row['sequence'] not in getattr(
            b, '_X_SEQUENCES', ())):                # spin systems of that nucleus (spant: 31P)
        row.update(level='unsupported', error=f'nucleus {nucleus}', seconds=time.time() - t0)
        return row
    if backend == 'MRSCloud' and 'bruker' in str(m.get('Manufacturer')).lower():
        row.update(level='unsupported', error='no Bruker pulses', seconds=time.time() - t0)
        return row                                  # MRSCloud: GE, Philips and Siemens pulses only
    row['supported'] = True
    seq_params = dict(seqs[row['sequence']])
    design = seq_params.pop('design', None)
    # the sequence counts as extracted when the backend's mapped value names the same
    # sequence (choosing the pulse model / backend variant is not a blank)
    mapped = f"{b.mandatory_params.get('Sequence') or ''} {b.mandatory_params.get('Localization') or ''}"
    seq_blank = 'Sequence' in seq_params and recognise(mapped) != row['sequence'] \
        and not (row['sequence'] == 'SPECIAL' and 'spin echo' in mapped.lower())   # SPECIAL = spin echo
    b.mandatory_params.update(seq_params)
    visible = b.get_params_for_mode()               # what the GUI shows and validates
    row['shown'] = ';'.join(sorted(k for k in visible if k != 'Metabolites'))
    blanks = sorted(k for k, v in visible.items() if k != 'Metabolites' and _blank(v))
    if seq_blank:
        blanks = sorted(set(blanks) | {'Sequence'})
    row['blanks'] = ';'.join(blanks)
    params = {**b.optional_params, **b.mandatory_params}    # what the GUI hands to the engine
    if not simulate:
        row.update(level='complete' if not blanks else 'blank', seconds=time.time() - t0)
        return row
    rec = sequence_setup.recommended(b, row['sequence'])    # what the GUI pre-fills itself
    by_gui = [k for k in blanks if k in rec and _blank(params.get(k))]
    params.update({k: rec[k][0] for k in by_gui})
    params, filled = complete(params, blanks, row['sequence'], ds['vendor'])
    row['filled'], row['recommended'] = ';'.join(filled), ';'.join(by_gui)
    left = [k for k in blanks if k not in filled and k not in by_gui]
    if design and (left or not seq_params):         # the wand: the recommended design as a .seq
        try:
            params, filled, left, shown, blanks = _apply_design(br, design, params, m, row['sequence'],
                                                                ds['vendor'], filled)
        except Exception as exc:                    # noqa: BLE001
            row.update(level='failed', error=f'{type(exc).__name__}: {str(exc)[:160]}', seconds=time.time() - t0)
            return row
        b = br.backend
        if not seq_params:                          # the sheet before was another sequence's
            row['shown'], row['blanks'] = ';'.join(shown), ';'.join(blanks)
        row['filled'], row['recommended'] = ';'.join(filled), ''   # the design path completes anew
        by_gui = []
    if left:                                        # the GUI blocks Simulate here too
        row.update(level='needs-input', error=f"no fill for {';'.join(left)}", seconds=time.time() - t0)
        return row
    params.update({k: v for k, v in SPEED.items() if k in params})
    keys = translate_metabolites(['NAA'], b.metabs.keys())
    params['Metabolites'] = keys or list(b.metabs.keys())[:1]
    try:
        out = b.run_simulation(params)
        ok = bool(out) and all(                     # an all-zero or NaN FID is no basis function
            len(v) > 0 and np.isfinite(v).all() and np.abs(v).max() > 0 for v in out.values())
        row['level'] = ('completed' if filled else 'recommended' if by_gui else 'auto') if ok else 'failed'
        if not ok:                                  # MRSCloud records per-metabolite failures
            fails = getattr(b, 'last_failures', None) or {}
            row['error'] = '; '.join(f'{k}: {v}' for k, v in fails.items())[:160] or 'empty result'
    except Exception as exc:                        # noqa: BLE001
        row.update(level='failed', error=f'{type(exc).__name__}: {str(exc)[:160]}')
        traceback.print_exc(limit=1)
    row['seconds'] = time.time() - t0
    return row


def _apply_design(br, kind, params, header, sequence, vendor, filled):
    """The designer's recommended ``kind`` design at the sheet's TE (ideal excitation and
    refocusing, shaped editing pulse), saved as .seq and applied to the engine as the GUI does;
    then the blanks are completed again. Returns (params, filled, left, shown, blanks); filled
    keeps a completed TE (the design is made at it)."""
    import tempfile
    from basisremy.core import sequence_design as sd
    d = sd.recommend(kind, float(params['TE']), params, header)
    path = sd.write_seq(d, os.path.join(tempfile.mkdtemp(prefix='capability_design_'),
                                        sd.default_name(d) + '.seq'))
    pl = sd.apply(br, sd.read_design(path), path, br.backend.category)
    if pl.status == 'no':
        raise ValueError('design: ' + ' '.join(pl.notes))
    b = br.backend
    visible = b.get_params_for_mode()
    blanks = sorted(k for k, v in visible.items() if k != 'Metabolites' and _blank(v))
    params, more = complete({**b.optional_params, **b.mandatory_params}, blanks, sequence, vendor)
    filled = sorted(set(more) | ({'TE'} & set(filled))) + [f'design ({kind})']
    shown = sorted(k for k in visible if k != 'Metabolites')
    return params, filled, [k for k in blanks if k not in more], shown, blanks


FIELDS = ['dataset', 'format', 'vendor', 'mrsi', 'engine', 'pulse_model', 'backend', 'read', 'sequence',
          'protocol', 'supported', 'shown', 'blanks', 'filled', 'recommended', 'level', 'error',
          'seconds']


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='tests/validation/out/capability.csv')
    ap.add_argument('--no-sim', action='store_true', help='extraction levels only (fast)')
    ap.add_argument('--engines', default='', help='comma list of engine labels to run')
    ap.add_argument('--datasets', default='', help='comma list of substrings; a dataset name must hold one')
    ap.add_argument('--fresh', action='store_true', help='ignore rows already in the CSV')
    ap.add_argument('--all-data', action='store_true', help='every scan under example_data')
    ap.add_argument('--shard', default='', help='i/N: run every N-th dataset, starting at i')
    a = ap.parse_args(argv)
    engines = [e for e in a.engines.split(',') if e]
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    done, fields, kept = set(), FIELDS, []
    if os.path.exists(a.out):
        with open(a.out) as f:
            rd = csv.DictReader(f)
            kept = list(rd)
            fields = rd.fieldnames or FIELDS          # append in the file's own column order
        if set(FIELDS) - set(fields):
            ap.error(f"{a.out} has an older column layout (no {sorted(set(FIELDS) - set(fields))}); "
                     f"give another --out")
        if a.fresh:                                   # redo only the rows this run covers
            subs = [s for s in a.datasets.split(',') if s]
            kept = [r for r in kept if (subs and not any(s in r['dataset'] for s in subs))
                    or (engines and r['engine'] not in engines)]
        done = {(r['dataset'], r['backend'], r['pulse_model']) for r in kept}
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(kept); f.flush()
        datasets = discover_all() if a.all_data else discover()
        if a.shard:
            i, n = (int(x) for x in a.shard.split('/'))
            datasets = datasets[i::n]
        for ds in datasets:
            if a.datasets and not any(sub in ds['dataset'] for sub in a.datasets.split(',')):
                continue
            for entry in ENTRIES:
                if engines and entry[0] not in engines:
                    continue
                key = (ds['dataset'], entry[2], entry[1])
                if key in done:
                    continue
                row = evaluate(ds, entry, simulate=not a.no_sim)
                w.writerow(row); f.flush()
                print(f"{row['dataset'][:34]:34s} {row['engine']:8s} {row['pulse_model']:5s} "
                      f"{row['sequence']:11s} {row['level']:11s} blanks=[{row['blanks']}] "
                      f"filled=[{row['filled']}] rec=[{row['recommended']}] {row['error'][:60]} "
                      f"({row['seconds']:.0f} s)", flush=True)


if __name__ == '__main__':
    sys.exit(main())
