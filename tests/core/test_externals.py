####################################################################################################
#                                         test_externals.py                                        #
####################################################################################################
#                                                                                                  #
# Purpose: Tests for core/externals.py's Octave patch step: a patch is applied once, is a no-op    #
#          on a patched tree, completes a tree that carries an older version of it file by file    #
#          (cached CI checkouts, upgrading users), and refuses a tree it does not fit.             #
#          Fetching: a copy BasisREMY fetched follows a new pin, the submodules of a source        #
#          checkout are left alone, and a fetch appears in place only when it is complete.         #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))

from basisremy.core import externals


def _git(repo, *args):
    return subprocess.run(['git', '-C', str(repo), *args], check=True, capture_output=True,
                          text=True, env={**os.environ, 'GIT_AUTHOR_NAME': 't', 'GIT_AUTHOR_EMAIL': 't@t',
                                          'GIT_COMMITTER_NAME': 't', 'GIT_COMMITTER_EMAIL': 't@t'}).stdout


@pytest.fixture
def repo(tmp_path):
    """A tiny git repo (two files) plus a two-file patch against it."""
    r = tmp_path / 'ext'
    r.mkdir()
    _git(r, 'init', '-q')
    (r / 'a.m').write_text('x=any(v,\'all\');\n')
    (r / 'b.m').write_text('y=sum(w,\'all\');\n')
    _git(r, 'add', '.')
    _git(r, 'commit', '-q', '-m', 'pinned')
    (r / 'a.m').write_text('x=any(any(v));\n')
    (r / 'b.m').write_text('y=sum(sum(w));\n')
    patch = tmp_path / 'octave.patch'
    patch.write_text(_git(r, 'diff'))
    _git(r, 'checkout', '--', '.')          # back to the pristine pinned tree
    return r, patch


def _with_patch(monkeypatch, patch):
    monkeypatch.setitem(externals.PATCHES, 'toy', str(patch))
    monkeypatch.setitem(externals.REGISTRY, 'toy', ('https://example.invalid/toy.git', 'deadbeefcafe'))


def test_apply_then_noop(repo, monkeypatch):
    r, patch = repo
    _with_patch(monkeypatch, patch)
    externals._apply_patch('toy', r, os.environ)
    assert (r / 'a.m').read_text() == 'x=any(any(v));\n'
    assert (r / 'b.m').read_text() == 'y=sum(sum(w));\n'
    externals._apply_patch('toy', r, os.environ)   # second call: nothing to do, no error
    assert _git(r, 'status', '--short').count('M') == 2


def test_completes_a_partially_patched_tree(repo, monkeypatch):
    r, patch = repo
    _with_patch(monkeypatch, patch)
    (r / 'a.m').write_text('x=any(any(v));\n')     # an older patch had touched a.m only
    externals._apply_patch('toy', r, os.environ)
    assert (r / 'b.m').read_text() == 'y=sum(sum(w));\n'
    assert (r / 'a.m').read_text() == 'x=any(any(v));\n'


def test_refuses_a_foreign_tree(repo, monkeypatch):
    r, patch = repo
    _with_patch(monkeypatch, patch)
    (r / 'b.m').write_text('y=something_else;\n')
    with pytest.raises(externals.ExternalFetchError, match='b.m'):
        externals._apply_patch('toy', r, os.environ)


def test_split_patch(repo):
    _, patch = repo
    chunks = externals._split_patch(patch.read_text())
    assert len(chunks) == 2 and chunks[0].startswith('diff --git a/a.m') and chunks[1].startswith('diff --git a/b.m')


def test_every_patch_is_packaged():
    """A patch the package applies at run time is in the wheel's package data."""
    import fnmatch
    import tomllib
    from pathlib import Path
    import basisremy
    pkg = Path(basisremy.__file__).parent
    with open(pkg.parent / 'pyproject.toml', 'rb') as f:
        patterns = tomllib.load(f)['tool']['setuptools']['package-data']['basisremy']
    for name, patch in externals.PATCHES.items():
        rel = Path(os.path.abspath(patch)).relative_to(pkg).as_posix()
        assert os.path.isfile(patch), name
        assert any(fnmatch.fnmatch(rel, pat) for pat in patterns), f'{rel} is not in package-data'


@pytest.fixture
def upstream(tmp_path, monkeypatch):
    """An 'upstream' repo with two commits and a runtime folder (~/.basisremy-like: no .git
    above its externals) holding a copy fetched at the first commit."""
    up = tmp_path / 'up'
    up.mkdir()
    _git(up, 'init', '-q')
    (up / 'a.m').write_text('v1\n')
    _git(up, 'add', '.')
    _git(up, 'commit', '-q', '-m', 'one')
    first = _git(up, 'rev-parse', 'HEAD').strip()
    (up / 'a.m').write_text('v2\n')
    _git(up, 'commit', '-q', '-am', 'two')
    second = _git(up, 'rev-parse', 'HEAD').strip()
    root = tmp_path / 'home' / 'externals'
    root.mkdir(parents=True)
    _git(tmp_path, 'clone', '-q', str(up), str(root / 'toy'))
    _git(root / 'toy', 'checkout', '-q', first)
    monkeypatch.setattr(externals, 'externals_root', lambda: root)
    monkeypatch.setitem(externals.REGISTRY, 'toy', (str(up), second))
    return root, first, second


def test_a_fetched_copy_follows_a_new_pin(upstream):
    """Upgrading BasisREMY moves its own copy to the new pin (it kept the old toolbox: on
    2 Dec 2026 a user's conversion toolbox was still the one before the .basis fix)."""
    root, _first, second = upstream
    externals.ensure('toy')
    assert _git(root / 'toy', 'rev-parse', 'HEAD').strip() == second
    assert (root / 'toy' / 'a.m').read_text() == 'v2\n'


def test_a_source_checkout_is_left_alone(upstream):
    """In a source checkout the externals are the developer's submodules: never moved."""
    root, first, _second = upstream
    (root.parent / '.git').mkdir()
    externals.ensure('toy')
    assert _git(root / 'toy', 'rev-parse', 'HEAD').strip() == first


def test_a_fetch_appears_only_when_complete(upstream, monkeypatch):
    """A fetch is built aside and moved into place at the end: an interrupted one (window
    closed during the first download) was taken as complete the next time."""
    root, _first, second = upstream
    import shutil
    shutil.rmtree(root / 'toy')
    seen = []

    def patch_step(name, dest, env):
        seen.append((str(dest), externals.is_present(name)))
    monkeypatch.setattr(externals, '_apply_patch', patch_step)
    externals.ensure('toy')
    assert seen and seen[0][0] != str(root / 'toy') and seen[0][1] is False
    assert _git(root / 'toy', 'rev-parse', 'HEAD').strip() == second
    assert sorted(p.name for p in root.iterdir()) == ['toy']        # nothing left aside
