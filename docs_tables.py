####################################################################################################
#                                         docs_tables.py                                           #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 29/12/26                                                                                #
#                                                                                                  #
# Purpose: The parts of the documentation that are read from the code, so that they cannot drift   #
#          from it: which engine runs which sequence (sequence_setup.ROUTES), the engines'         #
#          versions (externals.REGISTRY, SPANT_VERSION, the vendored denmatsim), the export        #
#          formats (exporters.SUPPORTED_FORMATS) and the sheet's inputs with the help texts the    #
#          GUI shows (parameter_registry, the groups of gui/parameter_sheet.py). Written to        #
#          build/docs/, from where the pages include them; .github/workflows/docs.yml runs this    #
#          before the site is built.                                                               #
#                                                                                                  #
#          It also stops the build where a page and the code disagree: an environment variable     #
#          the code reads that docs/install.md does not list (or the reverse), an export format    #
#          missing from docs/export.md, or another Octave version than the one BasisREMY's image   #
#          is built with.                                                                          #
#                                                                                                  #
#          Run from anywhere:  python docs_tables.py   (needs Python alone, no dependencies)       #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'build' / 'docs'
sys.path.insert(0, str(ROOT))

from basisremy.core import externals, parameter_registry, sequence_setup as ss  # noqa: E402
from basisremy.core import pygamma_manager, spant_manager                       # noqa: E402

# column order of the sequence table (the engines' own names, sequence_setup.ENGINE_LABEL)
ENGINES = ['FID-A', 'FSL-MRS', 'Spant', 'Spinach', 'Vespa', 'MRSCloud', 'Custom']


def _read(*parts) -> str:
    return ROOT.joinpath(*parts).read_text(encoding='utf-8')


#**************************************************************************************************#
#                                   which engine runs which sequence                               #
#**************************************************************************************************#
def _kind(route) -> str:
    """How a route plays its pulses: a waveform for at least one role, the engine's own pulse
    sets (MRSCloud), or ideal pulses (an edited sequence's editing pulse is then the engine's)."""
    pulses = route.pulses.values()
    if ss.SHAPED in pulses:
        return 'shaped'
    if route.pulses.get('exc') == ss.OWN:
        field = re.search(r'_(\d+)T$', str(route.sheet.get('Localization', '')))
        return f'own pulses ({field.group(1)} T)' if field else 'own pulses'
    return 'ideal'


def routes_table() -> str:
    if set(ENGINES) != set(ss.ROUTES):
        raise SystemExit(f"docs_tables: ENGINES {ENGINES} is not sequence_setup.ROUTES' engines "
                         f"{list(ss.ROUTES)}")
    listed = {seq for routes in ss.ROUTES.values() for seq in routes}
    if listed - set(ss.SEQUENCES):
        raise SystemExit(f"docs_tables: not in sequence_setup.SEQUENCES: "
                         f"{sorted(listed - set(ss.SEQUENCES))}")
    head = ['Sequence', *(ss.ENGINE_LABEL[e] for e in ENGINES)]
    rows = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    for seq in ss.SEQUENCES:
        cells = []
        for engine in ENGINES:
            kinds = list(dict.fromkeys(_kind(r) for r in ss.ROUTES[engine].get(seq, [])))
            cells.append(', '.join(kinds))
        rows.append(f'| {seq} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(rows) + '\n'


#**************************************************************************************************#
#                                        the engines' versions                                     #
#**************************************************************************************************#
def _pin(name: str) -> str:
    """'commit `abc1234` (main, 4 Dec 2026)': the pinned commit of an external and the note
    next to it in externals.py (its branch and date)."""
    commit = externals.REGISTRY[name][1]
    note = re.search(rf'"{commit}",\s*#\s*(.+)', _read('basisremy', 'core', 'externals.py'))
    return f'commit `{commit[:7]}`' + (f' ({note.group(1).strip()})' if note else '')


def versions_table() -> str:
    denmatsim = re.search(r'fsl-denmatsim (\d+(?:\.\d+)+)',
                          _read('basisremy', 'vendor', '__init__.py'))
    if not denmatsim:
        raise SystemExit("docs_tables: no fsl-denmatsim version in basisremy/vendor/__init__.py")
    url = {name: externals.REGISTRY[name][0].removesuffix('.git')
           for name in ('fidA', 'spinach', 'mrscloud', 'jbss')}
    fetched = 'fetched by the installer, or on first use'
    rows = [
        ('Engine', 'Runs in', 'Version', 'Code'),
        ('---', '---', '---', '---'),
        (f"[FID-A]({url['fidA']})", 'Octave', _pin('fidA'), fetched),
        (f"[Spinach]({url['spinach']})", 'Octave', _pin('spinach') + ', patched for Octave',
         fetched),
        (f"[MRSCloud]({url['mrscloud']})", 'Octave', _pin('mrscloud'), fetched),
        ('[spant](https://github.com/martin3141/spant)', 'R', spant_manager.SPANT_VERSION,
         'installed into R'),
        ('[FSL-MRS](https://git.fmrib.ox.ac.uk/fsl/fsl_mrs)', 'Python',
         f'denmatsim {denmatsim.group(1)}', 'in the package'),
        ('[Vespa](https://github.com/vespa-mrs/vespa)', 'Python (PyGAMMA)',
         f"Vespa's spin systems; PyGAMMA {pygamma_manager.PYGAMMA_VERSION}",
         'in the package; PyGAMMA on first use'),
        (f"[BasisSetSimulation]({url['jbss']}) (Custom, experimental)", 'Octave', _pin('jbss'),
         fetched),
    ]
    return '\n'.join('| ' + ' | '.join(r) + ' |' for r in rows) + '\n'


#**************************************************************************************************#
#                                         the export formats                                       #
#**************************************************************************************************#
def formats_block() -> str:
    """exporters.SUPPORTED_FORMATS as a code block (read without importing: exporters needs
    numpy, and the site is built with the documentation tools alone)."""
    for node in ast.parse(_read('basisremy', 'core', 'exporters.py')).body:
        target = getattr(node, 'targets', [None])[0]
        if isinstance(node, ast.Assign) and getattr(target, 'id', '') == 'SUPPORTED_FORMATS':
            names = list(ast.literal_eval(node.value))
            lines = ['  '.join(names[i:i + 6]) for i in range(0, len(names), 6)]
            return '```\n' + '\n'.join(lines) + '\n```\n'
    raise SystemExit("docs_tables: no SUPPORTED_FORMATS in basisremy/core/exporters.py")


#**************************************************************************************************#
#                                       the sheet's inputs                                         #
#**************************************************************************************************#
# The Engine settings card: the engines whose sheet shows each input. The backends say this only
# when they run, and the site is built without their dependencies, so it is written out here and
# tests/test_docs_tables.py checks it against the backends themselves.
ENGINE_SETTINGS = {
    'Sim Centre (ppm)': ['FID-A', 'Spinach', 'Custom'],
    'fovX': ['FID-A', 'Spinach', 'Custom'], 'fovY': ['FID-A', 'Spinach', 'Custom'],
    'nX': ['FID-A', 'Spinach', 'Custom'], 'nY': ['FID-A', 'Spinach', 'Custom'],
    'Spatial Points': ['MRSCloud', 'FSL-MRS'],
    'Lineshape': ['Vespa'],
    'STEAM Variant': ['Spant'],
    'Pulse Phase': ['FID-A'],
    'B1max': ['Custom'], 'Basis Name': ['Custom'],
    'Points per Pulse': ['FID-A', 'Spinach', 'FSL-MRS'],
    'Pulse Step': ['Spant'], 'Carrier Positions': ['Spant'],
    'Edit Filter': ['FSL-MRS'],
}
_SHEET = ('_LABEL', '_UNITS', '_TIMING', '_ACQ', '_EDIT_FIELDS', '_ADVANCED',
          '_ADVANCED_BY_ENGINE', '_PULSE_FIELDS', '_ELSEWHERE')


def sheet_constants() -> dict:
    """The parameter sheet's own labels and groups, read without importing it
    (gui/parameter_sheet.py needs NiceGUI); a later one may name an earlier one."""
    found = {}
    for node in ast.parse(_read('basisremy', 'gui', 'parameter_sheet.py')).body:
        name = getattr(getattr(node, 'targets', [None])[0], 'id', '')
        if isinstance(node, ast.Assign) and name in _SHEET:
            found[name] = eval(compile(ast.Expression(node.value), 'parameter_sheet.py', 'eval'),
                               {}, found)
    if set(found) != set(_SHEET):
        raise SystemExit(f"docs_tables: gui/parameter_sheet.py has no "
                         f"{sorted(set(_SHEET) - set(found))}")
    return found


def _input_rows(keys, sheet, engines=None) -> str:
    """One table of inputs: the label as the sheet shows it (gui.parameter_sheet._label), the
    parameter's name in a script, the typical values and the help text behind the input's (?)."""
    head = ['Input', 'In a script', 'Typical', 'What it is'] + (['Engines'] if engines else [])
    rows = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    for key in keys:
        if key not in parameter_registry.REGISTRY:
            raise SystemExit(f"docs_tables: '{key}' is on the sheet but not in parameter_registry")
        info = parameter_registry.REGISTRY[key]
        label = sheet['_LABEL'].get(key, key)
        units = sheet['_UNITS'].get(key) or info.units
        if units and units != 'points' and f'[{units}]' not in label:
            label = f'{label} [{units}]'
        cells = [f'**{label}**', f'`{key}`', info.typical, info.description]
        if engines:
            cells.append(', '.join(ss.ENGINE_LABEL[e] for e in engines[key]))
        rows.append('| ' + ' | '.join(c.replace('|', '\\|') for c in cells) + ' |')
    return '\n'.join(rows) + '\n'


def parameter_tables() -> dict:
    """Every input of the Parameters step, one table per group of the sheet."""
    sheet = sheet_constants()
    by_engine = [k for keys in sheet['_ADVANCED_BY_ENGINE'].values() for k in keys]
    missing = set(sheet['_ADVANCED'] + by_engine) - set(ENGINE_SETTINGS)
    if missing:
        raise SystemExit(f"docs_tables: ENGINE_SETTINGS lacks the sheet's {sorted(missing)}")
    everyday = [k for k in ENGINE_SETTINGS if k not in sheet['_ADVANCED']]
    pulses = [k for k in parameter_registry.REGISTRY if k in sheet['_PULSE_FIELDS']]
    return {'timings': _input_rows(sheet['_TIMING'], sheet),
            'acquisition': _input_rows(sheet['_ACQ'], sheet),
            'engine': _input_rows(everyday, sheet, ENGINE_SETTINGS),
            'advanced': _input_rows(sheet['_ADVANCED'], sheet, ENGINE_SETTINGS),
            'pulses': _input_rows(pulses, sheet)}


#**************************************************************************************************#
#                                 pages that must agree with the code                              #
#**************************************************************************************************#
def check_env_vars() -> None:
    """Every BASISREMY_* variable the code names is on the Install page, and no other."""
    code = set()
    for path in (ROOT / 'basisremy').rglob('*.py'):
        if 'vendor' not in path.parts:
            code |= set(re.findall(r'''['"](BASISREMY_[A-Z_]+)['"]''',
                                   path.read_text(encoding='utf-8')))
    page = set(re.findall(r'BASISREMY_[A-Z_]+', _read('docs', 'install.md')))
    if code != page:
        raise SystemExit(f"docs_tables: docs/install.md and the code name different variables: "
                         f"not on the page {sorted(code - page)}, "
                         f"not in the code {sorted(page - code)}")


def check_export_formats() -> None:
    """The Export page names every format the exporters write."""
    page = _read('docs', 'export.md')
    missing = [f for f in formats_block().split()[1:-1] if f'`{f}`' not in page]
    if missing:
        raise SystemExit(f"docs_tables: docs/export.md lacks the export formats {missing}")


def check_octave_version() -> None:
    """The pages name the Octave of BasisREMY's image (basisremy/docker/dockerfile) only."""
    image = re.search(r"version\(\), '(\d+\.\d+)\.\d+'",
                      _read('basisremy', 'docker', 'dockerfile'))
    if not image:
        raise SystemExit("docs_tables: no Octave version in basisremy/docker/dockerfile")
    for page in sorted((ROOT / 'docs').glob('*.md')):
        named = set(re.findall(r'Octave (\d+\.\d+)', page.read_text(encoding='utf-8')))
        other = named - {image.group(1)}
        if other:
            raise SystemExit(f"docs_tables: {page.name} names Octave {sorted(other)}, the image "
                             f"is built with {image.group(1)}")


def main() -> None:
    check_env_vars()
    check_export_formats()
    check_octave_version()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in (('routes.md', routes_table()), ('versions.md', versions_table()),
                       ('formats.md', formats_block()),
                       *((f'parameters_{k}.md', t) for k, t in parameter_tables().items())):
        (OUT / name).write_text(text, encoding='utf-8')
        print(f"docs_tables: wrote build/docs/{name}")


if __name__ == '__main__':
    main()
