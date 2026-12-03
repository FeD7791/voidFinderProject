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

"""Test for voidfindertk.utils.context_managers."""

# =============================================================================
# IMPORTS
# =============================================================================

import contextlib
import importlib
import os
import sys
import tempfile
import types


import pytest


from voidfindertk.utils import context_managers

# =============================================================================
# FUNCTIONS
# =============================================================================


@pytest.fixture
def temp_dir():
    """Fixture to create a temporary directory for testing."""
    with tempfile.TemporaryDirectory() as temp_dir:
        yield temp_dir


def test_chdir_with_temp_directory(temp_dir):
    # Get the original current working directory
    original_cwd = os.getcwd()

    # Use the context manager to change the directory
    with context_managers.chdir(temp_dir):
        # Assert that the current directory is now the temp directory
        assert os.getcwd() == temp_dir

    # After exiting the context manager, assert that the current directory has
    # returned to the original
    assert os.getcwd() == original_cwd


def test_custom_chdir_fallback(monkeypatch):
    # Create a fake contextlib module without chdir
    fake_contextlib = types.ModuleType("contextlib")
    fake_contextlib.AbstractContextManager = contextlib.AbstractContextManager
    # 'chdir' intentionally missing to simulate AttributeError

    # Monkeypatch sys.modules before importing the target module
    monkeypatch.setitem(sys.modules, "contextlib", fake_contextlib)

    # Now reload the module that contains your try-except chdir logic
    from voidfindertk.utils import context_managers as utils

    importlib.reload(utils)

    # Now test utils.chdir — this should be the fallback implementation
    temp = "/tmp"

    context = utils.chdir(temp)
    assert isinstance(context, contextlib.AbstractContextManager)
