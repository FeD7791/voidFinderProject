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

"""Tests for voidfindertk.revolver._revolver_postprocess."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

import pandas as pd

from voidfindertk.revolver import _revolver_postprocess as postprocess

# =============================================================================
# HELPERS
# =============================================================================

COLUMNS = [
    "id",
    "x",
    "y",
    "z",
    "radius",
    "delta_min",
    "delta_avg",
    "lambda_v",
    "dens_ratio",
]

# Revolver catalogue: two header lines, then whitespace separated rows
CATALOGUE = """# Void ID, XYZ, R_eff, delta_min, delta_avg, lambda_v, DensRatio
# (comment line)
0  10.5  20.0  30.0   12.3  -0.91  -0.45  -3.2  1.8
7  50.0  60.5  70.25  8.0   -0.85  -0.30  -1.1  2.5
12 1.0   2.0   3.0    20.0  -0.95  -0.60  -6.0  1.2
"""


# =============================================================================
# TESTS
# =============================================================================


def test_get_revolver_properties(tmp_path):
    path = tmp_path / "voxel-voids_cat.txt"
    path.write_text(CATALOGUE)
    props = postprocess.get_revolver_properties(path)
    assert isinstance(props, pd.DataFrame)
    assert list(props.columns) == COLUMNS
    assert len(props) == 3
    assert props["id"].tolist() == [0, 7, 12]
    np.testing.assert_allclose(
        props[["x", "y", "z"]].to_numpy(),
        [[10.5, 20.0, 30.0], [50.0, 60.5, 70.25], [1.0, 2.0, 3.0]],
    )
    np.testing.assert_allclose(props["radius"], [12.3, 8.0, 20.0])
    np.testing.assert_allclose(props["dens_ratio"], [1.8, 2.5, 1.2])
    assert props["id"].dtype.kind == "i"


def test_get_revolver_properties_tabs_and_str_path(tmp_path):
    path = tmp_path / "cat.txt"
    path.write_text("h1\nh2\n1\t2\t3\t4\t5\t6\t7\t8\t9\n")
    props = postprocess.get_revolver_properties(str(path))
    assert props.iloc[0].tolist() == list(range(1, 10))


def test_get_revolver_properties_only_header(tmp_path):
    path = tmp_path / "cat.txt"
    path.write_text("h1\nh2\n")
    props = postprocess.get_revolver_properties(path)
    assert len(props) == 0
    assert list(props.columns) == COLUMNS
