####################################################################################################
#                                       test_docs_tables.py                                        #
####################################################################################################
#                                                                                                  #
# Purpose: docs_tables.py — the documentation's tables are read from the code, and the pages it    #
#          checks (environment variables, the Octave version) agree with the code. A change that   #
#          leaves a page behind fails here, before the site is built.                              #
#                                                                                                  #
####################################################################################################

import importlib.util
import os

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
SCRIPT = os.path.join(ROOT, 'docs_tables.py')

pytestmark = pytest.mark.skipif(
    not (os.path.isfile(SCRIPT) and os.path.isdir(os.path.join(ROOT, 'docs'))),
    reason="no documentation in this copy (an installed package)")


@pytest.fixture(scope='module')
def tables():
    spec = importlib.util.spec_from_file_location('docs_tables', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pages_agree_with_the_code(tables):
    tables.check_env_vars()
    tables.check_octave_version()


def test_a_variable_missing_from_the_page_stops_the_build(tables, monkeypatch):
    real = tables._read
    monkeypatch.setattr(tables, '_read', lambda *parts: real(*parts).replace(
        'BASISREMY_RSCRIPT', 'another name') if parts[-1] == 'install.md' else real(*parts))
    with pytest.raises(SystemExit, match="not on the page .*BASISREMY_RSCRIPT"):
        tables.check_env_vars()


def test_routes_table_is_sequence_setups(tables):
    from basisremy.core import sequence_setup as ss
    rows = {line.split('|')[1].strip(): [c.strip() for c in line.split('|')[2:-1]]
            for line in tables.routes_table().splitlines()[2:]}
    assert list(rows) == ss.SEQUENCES
    col = {engine: i for i, engine in enumerate(tables.ENGINES)}
    for engine, routes in ss.ROUTES.items():
        for seq in ss.SEQUENCES:
            assert bool(rows[seq][col[engine]]) == (seq in routes), (engine, seq)
    assert rows['PRESS'][col['FID-A']] == 'ideal, shaped'
    assert rows['STEAM'][col['MRSCloud']] == 'own pulses (7 T)'
    assert rows['MEGA-PRESS'][col['FSL-MRS']] == 'ideal'        # the engine's own editing pulse


def test_versions_table_names_the_pins(tables):
    from basisremy.core import externals, spant_manager
    table = tables.versions_table()
    for name in ('fidA', 'spinach', 'mrscloud', 'jbss'):
        assert f'`{externals.REGISTRY[name][1][:7]}`' in table, name
    assert f'| R | {spant_manager.SPANT_VERSION} |' in table
    assert 'denmatsim 2.' in table


def test_formats_block_is_the_exporters(tables):
    from basisremy.core.exporters import SUPPORTED_FORMATS
    assert tables.formats_block().split() == ['```', *SUPPORTED_FORMATS, '```']
