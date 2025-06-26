#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Tests for voidfindertk.io.read_table"""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
import pickle
import tempfile


import pytest

from voidfindertk.core import box
from voidfindertk.io import load_from_pickle
from voidfindertk.io import read_table

# =============================================================================
# TESTS
# =============================================================================

def test_load_from_pickle(generic_void_builder):
    void = generic_void_builder(rad=30.)
    with tempfile.TemporaryDirectory() as tempdir:
        path = pathlib.Path(tempdir)/"void.pkl"
        void.to_pickle(path)
        void_loaded = load_from_pickle(path)
        assert dir(void) == dir(void_loaded)


def test_read_table_type_output(random_buffer):
    buffer = random_buffer()
    assert isinstance(read_table(buffer), box.Box)


def test_nullvalues_on_read(random_buffer):
    buffer = random_buffer(empty_row=True)
    with pytest.raises(TypeError):
        read_table(buffer)


def test_number_of_columns(random_buffer):
    buffer = random_buffer()
    with pytest.raises(ValueError):
        read_table(buffer, usecols=[1, 2, 3])
