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

"""Tests for voidfindertk.environments.host."""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import pathlib
import sys
from unittest import mock

import pytest

from voidfindertk.environments import EnvironmentABC
from voidfindertk.environments.host import Host, process_log

# =============================================================================
# CONSTANTS
# =============================================================================

_RUN = "voidfindertk.environments.host.subprocess.run"


# =============================================================================
# CONSTRUCTOR
# =============================================================================


def test_default_host():
    host = Host()
    assert isinstance(host, EnvironmentABC)
    assert host._base is None
    assert host._python_env is None


def test_prefix_and_python_env(tmp_path):
    host = Host(prefix=str(tmp_path), python_env=tmp_path)
    assert host._base == tmp_path
    assert host._python_env == tmp_path


def test_invalid_prefix(tmp_path):
    with pytest.raises(ValueError, match="not a valid directory"):
        Host(prefix=tmp_path / "missing")


def test_invalid_python_env(tmp_path):
    with pytest.raises(ValueError, match="not a valid directory"):
        Host(python_env=tmp_path / "missing")


# =============================================================================
# process_log
# =============================================================================


def test_process_log_redirects_output(tmp_path):
    @process_log
    def noisy(*, working_dir):
        os.write(1, b"to stdout\n")
        os.write(2, b"to stderr\n")
        return 42

    assert noisy.__name__ == "noisy"
    assert noisy(working_dir=tmp_path) == 42
    log = (tmp_path / "log.txt").read_text()
    assert "to stdout" in log
    assert "to stderr" in log


def test_process_log_restores_fds_on_error(tmp_path):
    @process_log
    def failing(*, working_dir):
        os.write(1, b"before failure\n")
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError, match="boom"):
        failing(working_dir=tmp_path)
    assert "before failure" in (tmp_path / "log.txt").read_text()

    # stdout is back on its original descriptor: a new call logs again
    @process_log
    def ok(*, working_dir):
        os.write(1, b"second\n")

    other = tmp_path / "other"
    other.mkdir()
    ok(working_dir=other)
    assert "second" in (other / "log.txt").read_text()


# =============================================================================
# run
# =============================================================================


def test_run_command(tmp_path):
    host = Host(prefix=tmp_path)
    with mock.patch(_RUN) as run:
        host.run("prog", args=["1", "2"], env={"A": "b"}, working_dir=tmp_path)
    run.assert_called_once_with(
        [str(tmp_path / "prog"), "1", "2"],
        env={"A": "b"},
        cwd=tmp_path,
        check=True,
    )
    assert (tmp_path / "log.txt").is_file()


def test_run_without_prefix(tmp_path):
    with mock.patch(_RUN) as run:
        Host().run("prog", working_dir=tmp_path)
    run.assert_called_once_with(["prog"], env=None, cwd=tmp_path, check=True)


def test_run_real_process_is_logged(tmp_path):
    Host().run(
        sys.executable,
        args=["-c", "print('hello from host')"],
        working_dir=tmp_path,
    )
    assert "hello from host" in (tmp_path / "log.txt").read_text()


@pytest.mark.xfail(
    reason="process_log reads kwargs['working_dir'], so the documented "
    "optional working_dir cannot be omitted (KeyError)",
    strict=True,
)
def test_run_without_working_dir():
    with mock.patch(_RUN) as run:
        Host().run("prog")
    run.assert_called_once()


# =============================================================================
# mpirun
# =============================================================================


def test_mpirun_defaults(tmp_path):
    with mock.patch(_RUN) as run:
        Host().mpirun("prog", working_dir=tmp_path)
    command = run.call_args.args[0]
    kwargs = run.call_args.kwargs
    assert command == ["mpirun", "-np", "1", "prog"]
    assert kwargs["cwd"] == tmp_path
    assert kwargs["check"] is True
    assert kwargs["env"]["OMP_NUM_THREADS"] == "1"
    # the subprocess inherits the current environment
    assert kwargs["env"]["PATH"] == os.environ["PATH"]


def test_mpirun_custom(tmp_path):
    host = Host(prefix=tmp_path)
    with mock.patch(_RUN) as run:
        host.mpirun(
            "prog",
            args=["a"],
            num_procs=4,
            num_cores=3,
            env={"MY_VAR": "x", "OMP_NUM_THREADS": "99"},
            working_dir=tmp_path,
        )
    command = run.call_args.args[0]
    env = run.call_args.kwargs["env"]
    assert command == ["mpirun", "-np", "4", str(tmp_path / "prog"), "a"]
    assert env["MY_VAR"] == "x"
    # num_cores wins over the value given in env
    assert env["OMP_NUM_THREADS"] == "3"
    assert "MY_VAR" not in os.environ


# =============================================================================
# python
# =============================================================================


def test_python_command(tmp_path):
    host = Host(prefix=tmp_path, python_env=tmp_path)
    with mock.patch(_RUN) as run:
        host.python("script.py", args=["--x"], env={"A": "1"})
    run.assert_called_once_with(
        [tmp_path / "python", str(tmp_path / "script.py"), "--x"],
        env={"A": "1"},
        cwd=None,
        check=True,
    )


def test_python_without_prefix(tmp_path):
    host = Host(python_env=tmp_path)
    with mock.patch(_RUN) as run:
        host.python("script.py", working_dir=tmp_path)
    run.assert_called_once_with(
        [pathlib.Path(tmp_path) / "python", "script.py"],
        env=None,
        cwd=tmp_path,
        check=True,
    )
