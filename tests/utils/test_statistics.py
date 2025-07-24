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

"""utils.statistics module tests."""


# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np

from voidfindertk.utils import statistics


# =============================================================================
# TESTS
# =============================================================================

def test_jackknife_1d():
    rng = np.random.default_rng(seed=42)
    matrix = rng.random((254, 20))

    estimator = statistics.estimator_wrapper(estimator=np.mean, axis=0)


    cov = statistics.jackknife_1d(
        matrix=matrix, n_batches=15, estimator=estimator
        )
    assert np.all(estimator(matrix)==np.mean(matrix, axis=0))
    assert cov.shape==(20,20)
    
    import ipdb;ipdb.set_trace()