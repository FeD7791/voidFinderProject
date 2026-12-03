#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================
import ctypes
import itertools
from unittest import mock

import pytest


from voidfindertk.zobov._zb_wrapper import (
    generate_division_combinations,
    write_input,
)

# =============================================================================
# TESTS
# =============================================================================


def test_generate_division_combinations_valid_input():
    """Test that all 3D combinations are correctly generated."""
    numdiv = 3
    result = generate_division_combinations(numdiv)
    expected = list(itertools.product(range(numdiv), repeat=3))

    # Check that output matches itertools.product behavior
    assert result == expected
    # Check the number of combinations: numdiv^3
    assert len(result) == numdiv**3
    # Check that all tuples are length 3
    assert all(len(t) == 3 for t in result)


@pytest.mark.parametrize("numdiv", [0, 1, -5])
def test_generate_division_combinations_invalid_input(numdiv):
    """Test that invalid inputs raise a ValueError."""
    with pytest.raises(ValueError, match="numdiv must be >= 2"):
        generate_division_combinations(numdiv)


def test_generate_division_combinations_minimum_valid():
    """Test behavior for the smallest valid numdiv."""
    numdiv = 2
    result = generate_division_combinations(numdiv)
    expected = list(itertools.product(range(numdiv), repeat=3))

    assert result == expected
    assert len(result) == 8  # 2^3 combinations


def test_write_input():
    mock_box = mock.MagicMock()
    params = {
        "box": mock_box,
        "path_executable": "path_executable",
        "raw_file_path": "raw_file_path",
        "txt_file_path": "txt_file_path",
    }
    clibrary = mock.MagicMock()

    with mock.patch("ctypes.CDLL") as mock_cdll:
        mock_cdll.return_value = clibrary
        write_input(**params)

    mock_cdll.assert_called_once_with(
        str(params["path_executable"]), mode=ctypes.RTLD_GLOBAL
    )
    clibrary.c_binary_writter.assert_called_once_with(
        mock_box.arr_.x,
        mock_box.arr_.y,
        mock_box.arr_.z,
        len(mock_box),
        str(params["raw_file_path"]).encode("utf-8"),
        str(params["txt_file_path"]).encode("utf-8"),
    )
