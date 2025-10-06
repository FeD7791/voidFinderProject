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

"""Tests for the voidfindertk.core.vfinder_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import tempfile


import numpy as np


from voidfindertk.core.vfinder_abc import FileBasedVoidFinderABC, VoidFinderABC

# =============================================================================
# TESTS
# =============================================================================


def test_vfinderabc(mkbox):
    box = mkbox(seed=42)

    class TestVFinder(VoidFinderABC):
        def preprocess(self, box):
            return box

        def model_find(self, preprocess_parameters):
            return preprocess_parameters

        def build_voids(self, model_find_parameters):
            tracers_in_voids = [1, 2, 3]
            centers = [[0, 0, 0]]
            extra = {"extra": "extra"}

            return tracers_in_voids, centers, extra

    finder = TestVFinder()

    # no copy
    voids = finder.find(box, box_copy=False)
    assert voids.method == "TestVFinder"
    assert voids.box == box
    assert voids.tracers_in_voids_ == tuple([1, 2, 3])
    assert np.array_equal(voids.centers_, np.array([[0, 0, 0]]))
    assert voids.extra_ == {"extra": "extra"}


def test_filebasedvfinderabc(mkbox):
    box = mkbox(seed=42)

    class TestFileBasedVFinder(FileBasedVoidFinderABC):
        def preprocess(self, box):
            return box

        def model_find(self, preprocess_parameters):
            return preprocess_parameters

        def build_voids(self, model_find_parameters):
            tracers_in_voids = [1, 2, 3]
            centers = [[0, 0, 0]]
            extra = {"extra": "extra"}

            return tracers_in_voids, centers, extra

        def _recover_files(self):
            pass

    finder = TestFileBasedVFinder()
    with tempfile.TemporaryDirectory() as tempdir:
        finder2 = TestFileBasedVFinder(workdir=tempdir)

    # no copy
    voids = finder.find(box, box_copy=False, to_pickle=False)
    assert voids.method == "TestFileBasedVFinder"
    assert finder._run_work_dir.parent == finder._workdir
    assert finder2._run_work_dir.parent == finder2._workdir
    assert voids.box == box
    assert voids.tracers_in_voids_ == tuple([1, 2, 3])
    assert np.array_equal(voids.centers_, np.array([[0, 0, 0]]))
    assert voids.extra_ == {"extra": "extra"}
