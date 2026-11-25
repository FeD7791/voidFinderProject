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

"""Framework: the set of strategies that gives voids their properties.

Usage::

    framework = Framework(
        radius=IntegratedDeltaRadius(r_max=200, delta=-0.8),
        denv=EntropyDenv(radial_bins=bins),
        tracers=TracersWithinRadius(),
        velocity=MeanVelocityInShell(radius_range=(0.8, 1.2)),
        geometry=SphereGeometry(),
    )
    voids_id = framework(voids, batches=5)
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs


from .strategies.not_available import NotAvailable
from ..voids.properties import GlobalProperties
from ..voids.voids_abc import FrameworkInfo, VoidsABC
from ...utils import format_outputs, validators


# =============================================================================
# FRAMEWORK
# =============================================================================


@attrs.define
class Framework:
    """The set of strategies that gives voids their properties.

    One strategy per property; the ones not given are "not available"
    (:class:`NotAvailable`). Applying the framework calls each strategy in
    the order its field is defined below (radius, denv, tracers, velocity,
    geometry), on a sample that holds the properties computed so far: later
    strategies may use earlier properties (e.g. the radius).

    It returns a new sample of the same kind, with only the properties of
    the framework: properties the input already had are not kept (apply
    the framework first, then add any other property). The input is not
    modified.

    The name of a framework is the union of the names of its strategies;
    it is recorded, with the parameters of every strategy, in the processed
    sample (``voids.framework``).

    Parameters
    ----------
    radius, denv, tracers, velocity, geometry : StrategyABC, optional
        The strategy of each property.
    """

    radius = attrs.field(factory=lambda: NotAvailable("radius"))
    denv = attrs.field(factory=lambda: NotAvailable("denv"))
    tracers = attrs.field(factory=lambda: NotAvailable("tracers"))
    velocity = attrs.field(factory=lambda: NotAvailable("velocity"))
    geometry = attrs.field(factory=lambda: NotAvailable("geometry"))

    def __repr__(self):
        return format_outputs.repr(self_class=self)

    # ---- description ------------------------------------------------------
    @property
    def strategies(self):
        """The strategy of each property, in the order they are computed."""
        return {
            field.name: getattr(self, field.name)
            for field in attrs.fields(type(self))
        }

    @property
    def name(self):
        """Union of the names of its strategies, e.g.
        ``IntegratedDeltaRadius+EntropyDenv+...``."""
        return "+".join(type(s).__name__ for s in self.strategies.values())

    def info(self):
        """:class:`FrameworkInfo` recorded in the processed sample."""
        return FrameworkInfo(
            name=self.name,
            parameters={
                prop: {
                    "strategy": type(strategy).__name__,
                    "parameters": strategy.parameters(),
                }
                for prop, strategy in self.strategies.items()
            },
        )

    # ---- application ------------------------------------------------------
    def __call__(self, voids, batches=1):
        """Apply the framework: a new sample with the properties.

        Parameters
        ----------
        voids : VoidsABC
            ``VoidsSingle`` or ``VoidsEnsemble``. It is not modified.
        batches : int, default 1
            Number of batches for the pair searches of every strategy (per
            catalogue, for an ensemble).
        """
        validators.isinstance_of(value=voids, obj=VoidsABC)

        # The properties are computed from scratch. ``current`` shares the
        # registry being filled, so each strategy sees the properties
        # computed before it (e.g. the new radius).
        properties = GlobalProperties()
        current = attrs.evolve(voids, properties_=properties)
        for prop, strategy in self.strategies.items():
            setattr(properties, prop, strategy(current, batches=batches))

        return attrs.evolve(
            voids, properties_=properties, framework=self.info()
        )