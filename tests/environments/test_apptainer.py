#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Tests for voidfindertk.environments.apptainer."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
import shutil
import subprocess
import warnings
from types import SimpleNamespace
from unittest import mock

import pytest

from voidfindertk.environments import EnvironmentABC, FileImages, apptainer
from voidfindertk.environments.apptainer import Apptainer

# =============================================================================
# FIXTURES
# =============================================================================

_RUN = "voidfindertk.environments.apptainer.subprocess.run"


def make_image(tmp_path, exe_path="/opt/app/bin", python_path="/opt/py/bin"):
    """Fake SingleImage: only the attributes Apptainer reads."""
    return SimpleNamespace(
        filepath=tmp_path / "image.sif",
        container_exe_path=exe_path,
        container_python_path=python_path,
    )


@pytest.fixture
def no_warn_which(monkeypatch):
    """Pretend apptainer is installed (no warning on construction)."""
    monkeypatch.setattr(
        apptainer.shutil, "which", lambda exe: f"/usr/bin/{exe}"
    )


@pytest.fixture
def env(tmp_path, no_warn_which):
    return Apptainer(make_image(tmp_path))


@pytest.fixture
def env_no_prefix(tmp_path, no_warn_which):
    return Apptainer(make_image(tmp_path, exe_path=None))


# =============================================================================
# CONSTRUCTION
# =============================================================================


def test_is_environment(env):
    assert isinstance(env, EnvironmentABC)


def test_properties(env, tmp_path):
    assert env.container_base == tmp_path / "image.sif"
    assert isinstance(env.container_base, pathlib.Path)
    assert env.app_prefix == pathlib.Path("/opt/app/bin")
    assert env.python_env == pathlib.Path("/opt/py/bin")
    assert env.APPTAINER_EXE == "apptainer"
    assert env.image.filepath == tmp_path / "image.sif"


def test_optional_paths_are_none(tmp_path, no_warn_which):
    env = Apptainer(make_image(tmp_path, exe_path=None, python_path=None))
    assert env.app_prefix is None
    assert env.python_env is None


def test_warns_when_apptainer_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(apptainer.shutil, "which", lambda exe: None)
    with pytest.warns(UserWarning, match="Apptainer"):
        Apptainer(make_image(tmp_path))


def test_no_warning_when_apptainer_found(tmp_path, no_warn_which):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Apptainer(make_image(tmp_path))


# =============================================================================
# run
# =============================================================================


def test_run_without_working_dir(env, tmp_path):
    with mock.patch(_RUN) as run:
        env.run("prog", args=[1, "a", 2.5], env={"A": "1"})
    run.assert_called_once_with(
        [
            "apptainer",
            "run",
            str((tmp_path / "image.sif").resolve()),
            "/opt/app/bin/prog",
            "1",
            "a",
            "2.5",
        ],
        env={"A": "1"},
        cwd=None,
        check=True,
    )


def test_run_with_working_dir(env, tmp_path):
    wd = tmp_path / "work"
    wd.mkdir()
    with mock.patch(_RUN) as run:
        env.run("prog", working_dir=str(wd))
    wd = wd.resolve()
    run.assert_called_once_with(
        [
            "apptainer",
            "run",
            "--bind",
            f"{wd}:{wd}",
            str((tmp_path / "image.sif").resolve()),
            "/opt/app/bin/prog",
        ],
        env=None,
        cwd=wd,
        check=True,
    )


def test_run_without_prefix(env_no_prefix, tmp_path):
    with mock.patch(_RUN) as run:
        env_no_prefix.run("prog")
    command = run.call_args.args[0]
    assert command == [
        "apptainer",
        "run",
        str((tmp_path / "image.sif").resolve()),
        "prog",
    ]


# =============================================================================
# mpirun
# =============================================================================


def test_mpirun_default_mpi(env, tmp_path):
    with mock.patch(_RUN) as run:
        env.mpirun("prog", args=[3, "x"])
    run.assert_called_once_with(
        [
            "apptainer",
            "exec",
            str((tmp_path / "image.sif").resolve()),
            "mpirun",
            "-np",
            "2",
            "/opt/app/bin/prog",
            "3",
            "x",
        ],
        env=None,
        cwd=None,
        check=True,
    )


def test_mpirun_custom_mpi_and_working_dir(env_no_prefix, tmp_path):
    wd = tmp_path / "work"
    wd.mkdir()
    with mock.patch(_RUN) as run:
        env_no_prefix.mpirun(
            "prog",
            mpi=("mpiexec", "-n", "4"),
            env={"OMP_NUM_THREADS": "1"},
            working_dir=wd,
        )
    wd = wd.resolve()
    run.assert_called_once_with(
        [
            "apptainer",
            "exec",
            "--bind",
            f"{wd}:{wd}",
            str((tmp_path / "image.sif").resolve()),
            "mpiexec",
            "-n",
            "4",
            "prog",
        ],
        env={"OMP_NUM_THREADS": "1"},
        cwd=wd,
        check=True,
    )


# =============================================================================
# python
# =============================================================================


def test_python_with_prefix(env, tmp_path):
    with mock.patch(_RUN) as run:
        env.python("script.py", args=["--n", "3"])
    run.assert_called_once_with(
        [
            "apptainer",
            "exec",
            str(tmp_path / "image.sif"),
            pathlib.Path("/opt/py/bin/python"),
            "/opt/app/bin/script.py",
            "--n",
            "3",
        ],
        env=None,
        cwd=None,
        check=True,
    )


def test_python_without_prefix_with_working_dir(env_no_prefix, tmp_path):
    wd = tmp_path / "work"
    wd.mkdir()
    with mock.patch(_RUN) as run:
        env_no_prefix.python("script.py", env={"X": "y"}, working_dir=wd)
    wd = wd.resolve()
    run.assert_called_once_with(
        [
            "apptainer",
            "exec",
            "--bind",
            f"{wd}:{wd}",
            "--pwd",
            str(wd),
            str(tmp_path / "image.sif"),
            pathlib.Path("/opt/py/bin/python"),
            "script.py",
        ],
        env={"X": "y"},
        cwd=wd,
        check=True,
    )


def test_subprocess_error_propagates(env):
    with mock.patch(
        _RUN, side_effect=subprocess.CalledProcessError(1, "apptainer")
    ):
        with pytest.raises(subprocess.CalledProcessError):
            env.run("prog")


# =============================================================================
# REAL CONTAINER
# =============================================================================

_IMAGE = FileImages.epaillasvf_001


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
@pytest.mark.skipif(
    not _IMAGE.filepath.is_file(), reason="epaillasvf image not available"
)
def test_python_runs_in_container(tmp_path):
    script = tmp_path / "script.py"
    script.write_text(
        "import sys, pathlib\n"
        "pathlib.Path('out.txt').write_text(' '.join(sys.argv[1:]))\n"
    )
    Apptainer(_IMAGE).python(
        "script.py", args=["a", "b"], working_dir=tmp_path
    )
    assert (tmp_path / "out.txt").read_text() == "a b"
