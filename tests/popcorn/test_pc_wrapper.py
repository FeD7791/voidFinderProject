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

"""Tests for voidfindertk.popcorn._pc_wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import pytest

from voidfindertk.popcorn import _pc_wrapper

# =============================================================================
# HELPERS
# =============================================================================

CONFIG = """TRSFILE=tracers.dat
FORMAT=ASCII
MINRADIUS=5
MAXRADIUS=100
DENSTH=-0.9
"""


@pytest.fixture
def config(tmp_path):
    path = tmp_path / "vars.conf"
    path.write_text(CONFIG)
    return path


def _read(path):
    return dict(
        line.split("=", 1) for line in path.read_text().splitlines() if line
    )


# =============================================================================
# TESTS
# =============================================================================


def test_modify_parameter(config):
    _pc_wrapper.read_and_modify_config(
        config_file_path=config, parameter="MINRADIUS", new_value="7.5"
    )
    values = _read(config)
    assert values["MINRADIUS"] == "7.5"
    # the other lines are kept, in order
    assert list(values) == [
        "TRSFILE",
        "FORMAT",
        "MINRADIUS",
        "MAXRADIUS",
        "DENSTH",
    ]
    assert values["DENSTH"] == "-0.9"


def test_modify_parameter_case_insensitive(config):
    _pc_wrapper.read_and_modify_config(
        config_file_path=str(config), parameter="maxRadius", new_value="80"
    )
    values = _read(config)
    # the original key spelling is kept
    assert values["MAXRADIUS"] == "80"
    assert "maxRadius" not in values


def test_modify_parameter_twice(config):
    for value in ("1", "2"):
        _pc_wrapper.read_and_modify_config(
            config_file_path=config, parameter="FORMAT", new_value=value
        )
    assert _read(config)["FORMAT"] == "2"
    assert config.read_text().count("FORMAT=") == 1


def test_missing_parameter(config):
    before = config.read_text()
    with pytest.raises(KeyError, match="NOTAKEY"):
        _pc_wrapper.read_and_modify_config(
            config_file_path=config, parameter="NOTAKEY", new_value="1"
        )
    # the file is not touched
    assert config.read_text() == before


def test_sections_and_spaces_are_normalised(tmp_path):
    path = tmp_path / "old.conf"
    path.write_text(
        "[INPUT_PARAMS]\n"
        "TRSFILE = /data/tracers.dat\n"
        "\n"
        "  MINRADIUS=5  \n"
        "EXPR=a=b\n"
    )
    _pc_wrapper.read_and_modify_config(
        config_file_path=path, parameter="minradius", new_value="9"
    )
    assert path.read_text() == (
        "TRSFILE=/data/tracers.dat\nMINRADIUS=9\nEXPR=a=b\n"
    )


def test_non_string_value(config):
    _pc_wrapper.read_and_modify_config(
        config_file_path=config, parameter="DENSTH", new_value=-0.8
    )
    assert _read(config)["DENSTH"] == "-0.8"
