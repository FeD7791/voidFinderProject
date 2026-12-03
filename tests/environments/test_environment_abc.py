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

"""Tests for voidfindertk.environments.environment_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import pytest

from voidfindertk.environments.environment_abc import EnvironmentABC

# =============================================================================
# HELPERS
# =============================================================================


class _Recorder(EnvironmentABC):
    """Minimal concrete environment that records its calls."""

    def __init__(self):
        self.calls = []

    def run(self, exe, *, args=None, env=None, working_dir=None):
        self.calls.append(("run", exe, args, env, working_dir))

    def python(self, exe, *, args=None, env=None, working_dir=None):
        self.calls.append(("python", exe, args, env, working_dir))


class _Super(EnvironmentABC):
    """Concrete environment that delegates to the abstract bodies."""

    def run(self, exe, *, args=None, env=None, working_dir=None):
        return super().run(exe, args=args, env=env, working_dir=working_dir)

    def python(self, exe, *, args=None, env=None, working_dir=None):
        return super().python(exe, args=args, env=env, working_dir=working_dir)


# =============================================================================
# TESTS
# =============================================================================


def test_cannot_instantiate_abc():
    with pytest.raises(TypeError):
        EnvironmentABC()


def test_abstract_methods():
    assert EnvironmentABC.__abstractmethods__ == frozenset({"run", "python"})


@pytest.mark.parametrize("missing", ["run", "python"])
def test_subclass_missing_method_is_abstract(missing):
    methods = {
        "run": lambda self, exe, **kw: None,
        "python": lambda self, exe, **kw: None,
    }
    del methods[missing]
    cls = type("Partial", (EnvironmentABC,), methods)
    with pytest.raises(TypeError, match=missing):
        cls()


def test_concrete_subclass(tmp_path):
    env = _Recorder()
    env.run("prog", args=["a"], env={"X": "1"}, working_dir=tmp_path)
    env.python("script.py")
    assert isinstance(env, EnvironmentABC)
    assert env.calls == [
        ("run", "prog", ["a"], {"X": "1"}, tmp_path),
        ("python", "script.py", None, None, None),
    ]


@pytest.mark.parametrize("method", ["run", "python"])
def test_abstract_bodies_raise(method):
    with pytest.raises(NotImplementedError):
        getattr(_Super(), method)("prog")
