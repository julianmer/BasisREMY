"""
Tests for core.octave_manager module
"""

import pytest
import os
import sys
from basisremy.core.octave_manager import OctaveManager


@pytest.mark.core
@pytest.mark.unit
class TestOctaveManager:
    """Test OctaveManager functionality"""

    def test_init_default(self):
        """Test OctaveManager initialization with defaults"""
        # Ensure env variable is not set
        if 'BASISREMY_VERBOSE' in os.environ:
            del os.environ['BASISREMY_VERBOSE']

        manager = OctaveManager()
        assert manager.runtime_type is None
        assert manager.octave_instance is None
        assert manager.verbose == False

    def test_init_verbose(self):
        """Test OctaveManager initialization with verbose"""
        manager = OctaveManager(verbose=True)
        assert manager.verbose == True

    def test_init_verbose_from_env(self):
        """Test OctaveManager initialization with env variable"""
        os.environ['BASISREMY_VERBOSE'] = '1'
        manager = OctaveManager()
        assert manager.verbose == True
        # Clean up
        del os.environ['BASISREMY_VERBOSE']
        assert manager.verbose == True
        os.environ.pop('BASISREMY_VERBOSE', None)

    def test_check_docker_availability(self):
        """Test Docker availability check"""
        manager = OctaveManager()
        result = manager.check_docker_availability()
        assert isinstance(result, bool)

    def test_check_local_octave_availability(self):
        """Test local Octave availability check"""
        manager = OctaveManager()
        result = manager.check_local_octave_availability()
        assert isinstance(result, bool)

    @pytest.mark.requires_docker
    @pytest.mark.docker
    def test_initialize_docker(self, cleanup_docker_processes):
        """Test Docker Octave initialization"""
        manager = OctaveManager(verbose=True)
        octave = manager.initialize_octave(prefer_docker=True)

        assert octave is not None
        assert manager.runtime_type == 'docker'
        assert manager.octave_instance is not None

    @pytest.mark.requires_octave
    def test_initialize_local(self):
        """Test local Octave initialization"""
        manager = OctaveManager(verbose=False)
        octave = manager.initialize_octave(prefer_docker=False)

        assert octave is not None
        assert manager.runtime_type == 'local'
        assert manager.octave_instance is not None

    def test_get_runtime_info(self):
        """Test get_runtime_info method"""
        manager = OctaveManager(verbose=True)
        info = manager.get_runtime_info()

        assert isinstance(info, dict)
        assert 'runtime_type' in info
        assert 'docker_available' in info
        assert 'local_octave_available' in info
        assert 'verbose' in info
        assert info['verbose'] == True

    def test_initialize_with_neither_available(self):
        """Test initialization fails gracefully when nothing available"""
        # This test only makes sense if neither Docker nor Octave is available
        # Skip it if either is available
        manager = OctaveManager()
        if manager.check_docker_availability() or manager.check_local_octave_availability():
            pytest.skip("Docker or Octave is available - cannot test failure case")

        with pytest.raises(RuntimeError) as exc_info:
            manager.initialize_octave()

        assert "Octave Runtime Not Available" in str(exc_info.value)




def test_engines_need_the_runtime_folder(tmp_path, monkeypatch):
    """A script started elsewhere gets a clear message instead of a missing ./externals; with
    prepare_runtime() (or an externals/ folder in the working directory) Octave may start."""
    import basisremy
    from basisremy.core.octave_manager import _check_working_directory
    monkeypatch.chdir(tmp_path)
    with pytest.raises(RuntimeError, match='prepare_runtime'):
        _check_working_directory()
    (tmp_path / 'externals').mkdir()
    _check_working_directory()
    home = tmp_path / 'home'
    monkeypatch.setenv('BASISREMY_HOME', str(home))
    monkeypatch.chdir(tmp_path / 'externals')
    assert basisremy.prepare_runtime() == home.resolve()
    assert os.getcwd() == str(home.resolve())
    _check_working_directory()


def test_octave_call_timeout_from_the_environment(monkeypatch):
    from basisremy.docker.docker_octave import DockerOctave
    monkeypatch.delenv('BASISREMY_OCTAVE_TIMEOUT', raising=False)
    assert DockerOctave.call_timeout_s() == 7200
    monkeypatch.setenv('BASISREMY_OCTAVE_TIMEOUT', '90')
    assert DockerOctave.call_timeout_s() == 90
    monkeypatch.setenv('BASISREMY_OCTAVE_TIMEOUT', 'soon')
    assert DockerOctave.call_timeout_s() == 7200


def test_a_runtime_started_later_is_found(monkeypatch):
    """'Docker not available' was remembered for two minutes: starting Docker after the
    message and clicking Simulate again gave the same message."""
    from basisremy.core import octave_manager as om
    monkeypatch.setattr(om, '_probe_cache', {})
    answers = iter([False, True])
    monkeypatch.setattr(om.OctaveManager, '_probe_docker', lambda self: next(answers))
    m = om.OctaveManager()
    assert m.check_docker_availability() is False
    assert m.check_docker_availability() is True


def test_installed_octave_first_docker_as_fallback(monkeypatch):
    """A local Octave that works (the installer's) comes first, Docker stands in when there is
    none, and BASISREMY_OCTAVE_RUNTIME=docker turns the order."""
    from basisremy.core import octave_manager as om
    monkeypatch.setattr(om, '_check_working_directory', lambda: None)
    monkeypatch.setattr(om.OctaveManager, '_initialize_local', lambda self: 'local')
    monkeypatch.setattr(om.OctaveManager, '_initialize_docker', lambda self: 'docker')
    monkeypatch.setattr(om.OctaveManager, 'check_docker_availability', lambda self: True)
    monkeypatch.delenv('BASISREMY_OCTAVE_RUNTIME', raising=False)
    monkeypatch.setattr(om.OctaveManager, 'check_local_octave_availability', lambda self: True)
    assert om.OctaveManager().initialize_octave() == 'local'
    monkeypatch.setenv('BASISREMY_OCTAVE_RUNTIME', 'docker')
    assert om.OctaveManager().initialize_octave() == 'docker'
    monkeypatch.delenv('BASISREMY_OCTAVE_RUNTIME')
    monkeypatch.setattr(om.OctaveManager, 'check_local_octave_availability', lambda self: False)
    assert om.OctaveManager().initialize_octave() == 'docker'


def test_local_octave_counts_only_with_signal(monkeypatch):
    """jbss and FID-A's pulse resampling load the signal package: an Octave without it is
    not taken, so Docker stands in."""
    from basisremy.core import octave_manager as om
    seen = {}

    def run(cmd, **kw):
        seen['cmd'] = cmd
        return om.subprocess.CompletedProcess(cmd, 1, '', 'package signal is not installed')
    monkeypatch.setattr(om.shutil, 'which', lambda name: '/usr/bin/octave-cli')
    monkeypatch.setattr(om.subprocess, 'run', run)
    assert om.OctaveManager()._probe_local_octave() is False
    assert 'pkg load signal' in seen['cmd'][-1]


@pytest.mark.requires_docker
@pytest.mark.docker
@pytest.mark.skipif(not sys.platform.startswith('linux'), reason="root-owned files are Linux's")
def test_docker_octave_writes_as_the_user(tmp_path, monkeypatch):
    """On Linux the Octave container ran as root: what it wrote into the runtime folder (jbss's
    my_mets) was root's, and a local Octave could not overwrite it later. It runs as the user
    now, and files an older root container left are handed back when the container is made."""
    import docker
    from basisremy.docker.docker_octave import DockerOctave
    client = docker.from_env()
    client.containers.run('basisremy-octave:latest', ['touch', '/workspace/old.txt'],
                          volumes={str(tmp_path): {'bind': '/workspace', 'mode': 'rw'}},
                          user='0', remove=True)
    assert (tmp_path / 'old.txt').stat().st_uid == 0
    monkeypatch.chdir(tmp_path)
    octave = DockerOctave()
    try:
        octave.container.exec_run(
            ['octave-cli', '--eval', "fid = fopen('new.txt', 'w'); fclose(fid);"],
            workdir='/workspace')
        assert (tmp_path / 'new.txt').stat().st_uid == os.getuid()
        assert (tmp_path / 'old.txt').stat().st_uid == os.getuid()
    finally:
        octave.stop_container()


def test_docker_mode_sets_every_runtime(monkeypatch):
    """'Run in Docker' sets Octave, spant, and PyGAMMA to Docker at once, and back."""
    from basisremy.core import octave_manager as om, pygamma_manager, spant_manager
    for v in om.RUNTIME_VARS:
        monkeypatch.delenv(v, raising=False)
    assert not om.docker_mode() and not om.prefers_docker()
    om.set_docker_mode(True)
    assert om.docker_mode() and om.prefers_docker()
    assert spant_manager.preferred_runtime() == 'docker'
    assert pygamma_manager.preferred_runtime() == 'docker'
    om.set_docker_mode(False)
    assert not om.docker_mode() and not any(v in os.environ for v in om.RUNTIME_VARS)


class _FakeImage:
    def __init__(self, version, image_id='new'):
        self.labels = {'org.basisremy.octave-image': version}
        self.id, self.tagged = image_id, None

    def tag(self, repository, tag):
        self.tagged = f'{repository}:{tag}'


class _FakeImages:
    """Docker's images API as _ensure_octave_image uses it."""

    def __init__(self, local=None, published=None):
        self.local, self.published, self.removed = local, published, []

    def get(self, name):
        import docker
        if self.local is None:
            raise docker.errors.ImageNotFound(name)
        return self.local

    def pull(self, repository, tag=None):
        self.pulled = f'{repository}:{tag}'
        if self.published is None:
            raise RuntimeError('no network')
        return self.published

    def remove(self, image_id, force=False):
        self.removed.append(image_id)


def _image_runner(images):
    from types import SimpleNamespace
    from basisremy.docker.docker_octave import DockerOctave
    r = DockerOctave.__new__(DockerOctave)            # no Docker needed for what is tested
    built = []
    r.client = SimpleNamespace(
        images=images,
        containers=SimpleNamespace(list=lambda **kw: []),
        api=SimpleNamespace(build=lambda **kw: built.append(kw) or []))
    return r, built


def test_octave_image_is_downloaded_before_it_is_built():
    from basisremy.docker.docker_octave import DockerOctave
    published = _FakeImage(DockerOctave.IMAGE_VERSION)
    r, built = _image_runner(_FakeImages(published=published))
    r._ensure_octave_image()
    assert r.client.images.pulled == f'{DockerOctave.PREBUILT_IMAGE}:{DockerOctave.IMAGE_VERSION}'
    assert published.tagged == 'basisremy-octave:latest' and not built


def test_octave_image_is_built_where_the_download_fails():
    from basisremy.docker.docker_octave import DockerOctave
    r, built = _image_runner(_FakeImages(published=None))               # offline
    r._ensure_octave_image()
    assert len(built) == 1 and built[0]['tag'] == 'basisremy-octave:latest'

    other = _FakeImage('lean-0')                                        # not this version's image
    r, built = _image_runner(_FakeImages(published=other))
    r._ensure_octave_image()
    assert other.tagged is None and len(built) == 1


def test_current_octave_image_is_kept_and_an_old_one_replaced():
    from basisremy.docker.docker_octave import DockerOctave
    images = _FakeImages(local=_FakeImage(DockerOctave.IMAGE_VERSION))
    r, built = _image_runner(images)
    r._ensure_octave_image()
    assert not hasattr(images, 'pulled') and not built

    images = _FakeImages(local=_FakeImage('lean-2', 'old'),
                         published=_FakeImage(DockerOctave.IMAGE_VERSION))
    r, built = _image_runner(images)
    r._ensure_octave_image()
    assert images.published.tagged == 'basisremy-octave:latest' and images.removed == ['old']
    assert not built


def test_published_image_tag_is_the_dockerfile_label():
    # .github/workflows/docker-image.yml tags the image with the dockerfile's label
    import re
    import basisremy.docker.docker_octave as mod
    from basisremy.docker.docker_octave import DockerOctave
    text = open(os.path.join(os.path.dirname(mod.__file__), 'dockerfile')).read()
    assert re.search(r'^LABEL org\.basisremy\.octave-image="(.*)"$', text, re.M).group(1) \
        == DockerOctave.IMAGE_VERSION
