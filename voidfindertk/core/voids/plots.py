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

"""Plots of a void sample, by property (``voids.plot.<property>``).

The plots live as functions in the ``plots.py`` of each property; this
accessor passes them the data of the sample they need (the property itself,
the centers, the box, the volume), so only the plot arguments are left::

    voids.plot.centers.slice(min, max)
    voids.plot.tracers.slice(min, max)
    voids.plot.geometry.slice(min, max)
    voids.plot.velocity.slice(min, max)

The plots of the distributions are ``voids.distribution.plot``.

The slab plots (``slice``) take the same voids, those whose center lies in
the slab ``min <= c . n < max``, with ``n`` given by ``direction``
(``"x"``, ``"y"``, ``"z"`` (default) or a 3D vector, e.g. ``(0, 1, 1)``),
so they can be drawn on the same axes, together with
``voids.box.plot.slice(min, max, direction=...)``. They need a box: they
are available for a ``VoidsSingle``, not for a ``VoidsEnsemble``.
"""

# =============================================================================
# IMPORTS
# =============================================================================

from functools import partial

import attrs

from .properties.centers import plots as centers_plots
from .properties.geometry import plots as geometry_plots
from .properties.tracers import plots as tracers_plots
from .properties.velocity import plots as velocity_plots
from ...utils import format_outputs
from ...utils.format_outputs import Namespace

# =============================================================================
# PLOTTER
# =============================================================================


@attrs.define(repr=False, eq=False)
class VoidsPlotter:
    """Plots of a void sample (``voids.plot``), one namespace per property.

    Each attribute is a namespace with the plots of that property, with the
    data of the sample already given; see the module docs.
    """

    _voids: object = attrs.field()

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    @property
    def centers(self):
        """``slice(min, max, ax=None, direction="z", **scatter_kws)``."""
        return Namespace(
            slice=partial(centers_plots.slice, self._voids.centers_),
        )

    @property
    def tracers(self):
        """``slice(min, max, ax=None, direction="z", **scatter_kws)``."""
        voids = self._voids
        return Namespace(
            slice=partial(
                tracers_plots.slice,
                voids.properties_.tracers,
                voids.centers_,
                voids.box,
            ),
        )

    @property
    def geometry(self):
        """``slice(min, max, ax=None, direction="z", **polygon_kws)``."""
        voids = self._voids
        return Namespace(
            slice=partial(
                geometry_plots.slice,
                voids.properties_.geometry,
                voids.centers_,
                box_size=voids.box.size,
            ),
        )

    @property
    def velocity(self):
        """``slice(min, max, ax=None, direction="z", **quiver_kws)``."""
        voids = self._voids
        return Namespace(
            slice=partial(
                velocity_plots.slice,
                voids.properties_.velocity,
                voids.centers_,
            ),
        )
