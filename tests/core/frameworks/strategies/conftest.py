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

"""Shared fixtures for the tests of the framework strategies."""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.core.voids.periodic import VoidsEnsemble, VoidsSingle
from voidfindertk.core.voids.properties import GlobalProperties, Radius

# =============================================================================
# HELPERS
# =============================================================================

BOX_SIZE = 100.0


def _periodic_dist(xyz, center, size=BOX_SIZE):
    d = np.asarray(xyz) - np.asarray(center)
    d -= size * np.round(d / size)
    return np.linalg.norm(d, axis=1)


def _carved_voids(
    seed=0, n_tracers=20_000, n_voids=6, velocities=True, r_range=(8, 12)
):
    """Uniform periodic box with empty spheres carved around the centers.

    The carved radius goes to ``extra_.radius``; the tracers get random
    (seeded) velocities unless ``velocities`` is False.
    """
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, BOX_SIZE, (n_tracers, 3))
    centers = rng.uniform(0, BOX_SIZE, (n_voids, 3))
    carved = rng.uniform(*r_range, n_voids)
    keep = np.ones(len(xyz), bool)
    for c, r in zip(centers, carved):
        keep &= _periodic_dist(xyz, c) > r
    xyz = xyz[keep]
    v = rng.normal(0, 300, xyz.shape) if velocities else None
    box = Box(
        size=BOX_SIZE,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None if v is None else v[:, 0],
        vy=None if v is None else v[:, 1],
        vz=None if v is None else v[:, 2],
        mass=None,
    )
    return VoidsSingle(
        method="carved",
        box=box,
        centers_=centers,
        extra_={"radius": carved},
    )


def _with_radius(voids, radius):
    """The sample with only the given radius as property."""
    props = GlobalProperties()
    props.radius = Radius(radius=np.asarray(radius, dtype=float))
    return attrs.evolve(voids, properties_=props)


@attrs.define
class _Source:
    voids: VoidsSingle

    def load(self):
        return self.voids


def _ensemble(members):
    return VoidsEnsemble.from_sources([_Source(m) for m in members])


# =============================================================================
# FIXTURES
# =============================================================================


@pytest.fixture
def carved_voids():
    """Factory of carved-void samples (see ``_carved_voids``)."""
    return _carved_voids


@pytest.fixture
def with_radius():
    """Function giving a sample only the given radius as property."""
    return _with_radius


@pytest.fixture
def periodic_dist():
    """Periodic (minimum image) distance from ``center`` to ``xyz``."""
    return _periodic_dist


@pytest.fixture
def make_ensemble():
    """Function building a VoidsEnsemble from VoidsSingle members."""
    return _ensemble


@pytest.fixture(scope="session")
def small_voids():
    """A carved sample shared (read-only) by the strategy tests."""
    return _carved_voids(seed=7)


@pytest.fixture(scope="session")
def small_voids_carved_radius(small_voids):
    """``small_voids`` with its carved radius as property."""
    return _with_radius(small_voids, small_voids.extra_.radius)
