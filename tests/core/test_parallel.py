####################################################################################################
#                                          test_parallel.py                                        #
####################################################################################################
#                                                                                                  #
# Purpose: Tests for Backend.simulate_in_parallel — metabolites simulated concurrently over        #
#          several Octave processes: order of the result, progress counting, stop events, error    #
#          propagation, the worker count, and (with Docker) that DockerOctave.feval is reentrant   #
#          and that a parallel FID-A / Spinach run equals the sequential one.                      #
#                                                                                                  #
####################################################################################################

from __future__ import annotations

import os
import sys
import threading
import time

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))

from basisremy.backends.base import Backend


class _Fake(Backend):
    """A backend whose 'Octave' is a plain object; no runtime needed."""

    def __init__(self):
        super().__init__()
        self.octave = object()


def _docker_available():
    from basisremy.core.octave_manager import docker_disabled
    if docker_disabled():
        return False
    try:
        import docker
        docker.from_env().ping()
        return True
    except Exception:
        return os.path.exists(os.path.expanduser('~/.orbstack/run/docker.sock'))


class TestSimulateInParallel:

    def test_results_keep_item_order(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '3')
        b = _Fake()
        seen = []

        def work(session, item):
            time.sleep(0.02 * (5 - item))      # later items finish first
            seen.append(item)
            return item * 10

        out = b.simulate_in_parallel([1, 2, 3, 4], work)
        assert list(out) == [1, 2, 3, 4] and out == {1: 10, 2: 20, 3: 30, 4: 40}
        assert sorted(seen) == [1, 2, 3, 4]

    def test_progress_counts_completions(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '2')
        calls = []
        _Fake().simulate_in_parallel(['a', 'b', 'c'], lambda s, m: m,
                                     progress_callback=lambda i, n: calls.append((i, n)))
        assert calls == [(1, 3), (2, 3), (3, 3)]

    def test_stop_event_stops_submitting(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '1')
        stop = threading.Event()

        def work(session, item):
            if item == 'b':
                stop.set()
            return item

        out = _Fake().simulate_in_parallel(['a', 'b', 'c', 'd'], work, stop_event=stop)
        assert 'a' in out and 'd' not in out

    def test_first_error_propagates(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '2')

        def work(session, item):
            if item == 2:
                raise RuntimeError('boom')
            return item

        with pytest.raises(RuntimeError, match='boom'):
            _Fake().simulate_in_parallel([1, 2, 3], work)

    def test_no_item_starts_after_a_failure(self, monkeypatch):
        # a worker freed by a failure must not start the next queued item (that run's
        # result is discarded; on 2 Dec a fifth 8 h FID-A job started this way)
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '1')
        started = []

        def work(session, item):
            started.append(item)
            if item == 'a':
                time.sleep(0.05)                  # fail while the caller is already waiting
                raise RuntimeError('boom')
            return item

        for _ in range(20):                       # the race needs a few tries to show
            started.clear()
            with pytest.raises(RuntimeError, match='boom'):
                _Fake().simulate_in_parallel(['a', 'b', 'c'], work)
            assert started == ['a']

    def test_worker_count(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '7')
        assert Backend.octave_workers() == 7
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', 'nonsense')
        assert 1 <= Backend.octave_workers() <= 4
        monkeypatch.delenv('BASISREMY_OCTAVE_WORKERS')
        assert 1 <= Backend.octave_workers() <= 4

    def test_sessions_are_shared_across_threads(self, monkeypatch):
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '3')
        b = _Fake()
        sessions = set()
        _Fake.simulate_in_parallel(b, range(6), lambda s, m: sessions.add(id(s)) or m)
        assert sessions == {id(b.octave)}     # the (reentrant) runner is shared, not copied


@pytest.mark.slow
@pytest.mark.skipif(not _docker_available(), reason='needs Docker')
class TestParallelLive:

    def test_docker_feval_is_reentrant(self):
        from basisremy.core.octave_manager import OctaveManager
        octave = OctaveManager().initialize_octave(prefer_docker=True)
        results = {}

        def call(k):
            results[k] = float(octave.feval('sum', [1.0, float(k)]))

        threads = [threading.Thread(target=call, args=(k,)) for k in range(4)]
        for th in threads:
            th.start()
        for th in threads:
            th.join()
        assert results == {0: 1.0, 1: 2.0, 2: 3.0, 3: 4.0}

    @pytest.mark.parametrize('backend', ['FidaIdeal', 'Spinach'])
    def test_parallel_equals_sequential(self, backend, monkeypatch):
        from basisremy.core.basisremy import BasisREMY
        params = {'Sequence': 'PRESS', 'Samples': 2048, 'Bandwidth': 2000, 'Bfield': 3.0,
                  'Linewidth': 1, 'TE': 35, 'TE2': 0, 'TM': 10, 'Center Freq': 127.7,
                  'Metabolites': ['NAA', 'Cr', 'Lac', 'Glu']}
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '1')
        seq = BasisREMY().backends[backend].run_simulation(dict(params))
        monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '4')
        par = BasisREMY().backends[backend].run_simulation(dict(params))
        assert list(par) == list(seq) == params['Metabolites']
        for m in seq:
            # same numbers up to BLAS rounding (multithreaded OpenBLAS reductions
            # are not bitwise reproducible: ~1e-11 relative on CI, 0 on a Mac)
            np.testing.assert_allclose(par[m], seq[m], rtol=1e-8, atol=1e-10)

    def test_two_runners_in_one_process_never_share_a_script(self):
        """Every backend has its own DockerOctave: a per-instance counter gave both
        run_<pid>_0.m, so one engine could run or read the other's script."""
        from basisremy.docker.docker_octave import DockerOctave
        a, b = DockerOctave(), DockerOctave()
        assert next(a._call_counter) != next(b._call_counter)

    def test_own_jobs_are_killed_at_exit(self):
        """Closing the app mid-run left its Octave jobs running in the container."""
        from basisremy.docker.docker_octave import DockerOctave, _KILL_AT_EXIT
        from basisremy.core.octave_manager import OctaveManager
        octave = OctaveManager().initialize_octave(prefer_docker=True)
        assert (octave.container_name, octave._scratch_prefix) in _KILL_AT_EXIT
        name = f'run_{octave._scratch_prefix}exit.m'
        with open(os.path.join(octave.shared_dir, name), 'w') as f:
            f.write('pause(120);\n')
        octave.container.exec_run(f'octave-cli .octave_shared/{name}', detach=True)
        for _ in range(50):
            if name in octave.container.exec_run('pgrep -af octave-cli').output.decode():
                break
            time.sleep(0.1)
        DockerOctave._kill_at_exit(octave.container_name, octave._own_script())
        time.sleep(0.5)
        running = octave.container.exec_run('pgrep -af octave-cli').output.decode()
        assert name not in running
        os.remove(os.path.join(octave.shared_dir, name))


class _FakeContainer:
    """exec_run as Docker's: (exit code, output); the Octave run ends with ``code``."""

    def __init__(self, code):
        self.code = code
        self.env = None

    def exec_run(self, cmd, **kw):
        if 'octave-cli' in cmd and 'timeout' in cmd:
            self.env = kw.get('environment')
            return self.code, b'Killed'
        return 1, b''


def _bare_runner(tmp_path, code=0):
    from basisremy.docker.docker_octave import DockerOctave
    r = DockerOctave.__new__(DockerOctave)            # no Docker needed for what is tested
    r.verbose, r.project_root = False, str(tmp_path)
    r.shared_dir = str(tmp_path / '.octave_shared')
    os.makedirs(r.shared_dir, exist_ok=True)
    r._scratch_prefix, r._call_counter = 'test_', iter(range(100))
    r.persistent_commands, r.commands = [], []
    r.container = _FakeContainer(code)
    return r


def test_paths_are_added_once(tmp_path):
    """Backends set their paths on every run: each run added another genpath addpath."""
    r = _bare_runner(tmp_path)
    for _ in range(3):
        r.addpath(r.genpath('./externals/fidA'))
        r.addpath('./adapters/backends')
        r.eval("pkg load signal;")
    assert len(r.persistent_commands) == 3


def test_a_kill_before_the_limit_is_not_called_a_timeout(tmp_path, monkeypatch):
    """Exit 137 is any SIGKILL (out of memory, a cancel), not only the time limit."""
    monkeypatch.setenv('BASISREMY_OCTAVE_TIMEOUT', '7200')
    r = _bare_runner(tmp_path, code=137)
    with pytest.raises(RuntimeError, match='killed after'):
        r.feval('sum', 1.0)


def test_two_pulse_files_of_one_name_both_survive_staging(tmp_path):
    """A refocusing and an editing pulse both called pulse.pta: the second overwrote the first
    in the work folder, and one role ran with the other's waveform."""
    b = _Fake()
    b._workdir = str(tmp_path / 'work')
    os.makedirs(b._workdir)
    (tmp_path / 'ref').mkdir()
    (tmp_path / 'edit').mkdir()
    (tmp_path / 'ref' / 'pulse.pta').write_text('refocusing\n')
    (tmp_path / 'edit' / 'pulse.pta').write_text('editing\n')
    ref = b._stage_into_workdir(str(tmp_path / 'ref' / 'pulse.pta'))
    edit = b._stage_into_workdir(str(tmp_path / 'edit' / 'pulse.pta'))
    assert ref != edit and open(ref).read() == 'refocusing\n' and open(edit).read() == 'editing\n'
    assert b._stage_into_workdir(str(tmp_path / 'ref' / 'pulse.pta')) == ref     # same file: kept


def test_metabolite_threads_stage_one_pulse_once(tmp_path):
    """The metabolites' threads stage the same pulse at once: on Windows one opened the copy
    another was still writing (PermissionError); elsewhere a half-written copy compared unequal
    and was staged again as pulse_1.txt."""
    from concurrent.futures import ThreadPoolExecutor
    b = _Fake()
    b._workdir = str(tmp_path / 'work')
    os.makedirs(b._workdir)
    src = tmp_path / 'pulse.txt'
    src.write_text('0.5 0.0\n' * 200000)
    with ThreadPoolExecutor(16) as pool:
        staged = set(pool.map(lambda _: b._stage_into_workdir(str(src)), range(64)))
    assert staged == {os.path.join(b._workdir, 'pulse.txt')}
    assert sorted(os.listdir(b._workdir)) == ['pulse.txt']


def test_octave_runs_share_the_cpus(tmp_path, monkeypatch):
    """OpenBLAS started a thread per CPU in every Octave call: four parallel workers on a shared
    machine thrashed (a FID-A run: 25 s as it was, 11 s with 1 thread, same result)."""
    monkeypatch.setenv('BASISREMY_OCTAVE_WORKERS', '4')
    r = _bare_runner(tmp_path, code=137)
    with pytest.raises(RuntimeError):
        r.feval('sum', 1.0)
    n = int(r.container.env['OPENBLAS_NUM_THREADS'])
    assert 1 <= n <= 4 and r.container.env['OMP_NUM_THREADS'] == str(n)
