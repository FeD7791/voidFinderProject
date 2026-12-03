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

A strategy is a function ``strategy(voids, batches=1, **kwargs)`` that
returns one property. The strategy pattern is built with functions only:

* :data:`STRATEGIES` is the context: for every property, the strategies
  available, by name.
* :data:`PRESETS` are predefined frameworks: a strategy per property and
  default settings.
* :func:`framework` is what the user calls (through
  ``voids.to_framework``): one strategy NAME per property and a single set
  of settings (``**kwargs``) shared by all of them; each strategy takes the
  settings it knows and ignores the rest.
* :func:`_framework` applies the strategy functions themselves.

Usage::

    voids_id = voids.to_framework(
        radius="integrated_delta",
        denv="entropy",
        tracers="radius_tracers",
        batches=10,
        r_max=200,                       # used by integrated_delta
        k_bins=np.arange(1, 3, 0.01),    # used by entropy
    )
"""

# =============================================================================
# IMPORTS
# =============================================================================

import inspect

import attrs

import numpy as np

from .strategies import _from_extra, _not_available
from .strategies.denv import _entropy
from .strategies.geometry import _sphere, _voronoi_hull
from .strategies.radius import _integrated_delta
from .strategies.tracers import _radius_tracers
from .strategies.velocity import _shell_velocity
from ..binning import BinArray, BinsScheeme
from ..voids.framework_info import FrameworkInfo
from ..voids.properties import GlobalProperties
from ...utils import validators

# =============================================================================
# CONTEXT
# =============================================================================

#: Strategies shared by every property.
_GENERIC = {
    "not_available": _not_available.not_available,
    "from_extra": _from_extra.from_extra,
}

#: Available strategies of each property, by name, in the order the
#: properties are computed.
STRATEGIES = {
    "radius": {
        **_GENERIC,
        "integrated_delta": _integrated_delta.integrated_delta,
    },
    "denv": {
        **_GENERIC,
        "entropy": _entropy.entropy,
    },
    "tracers": {
        **_GENERIC,
        "radius_tracers": _radius_tracers.radius_tracers,
    },
    "velocity": {
        **_GENERIC,
        "shell_velocity": _shell_velocity.shell_velocity,
    },
    "geometry": {
        **_GENERIC,
        "sphere": _sphere.sphere,
        "voronoi_hull": _voronoi_hull.voronoi_hull,
    },
}

#: Predefined frameworks: the strategy of each property (a property not
#: listed is "not available") and default settings, which the settings
#: given by the user override.
PRESETS = {
    "spherical_integrated_density": {
        "strategies": {
            "radius": "integrated_delta",
            "denv": "entropy",
            "tracers": "radius_tracers",
            "velocity": "shell_velocity",
            "geometry": "sphere",
        },
        "settings": {"r_max": 100},
    },
}


# =============================================================================
# FRAMEWORK
# =============================================================================


def framework(
    voids,
    batches=1,
    *,
    preset=None,
    radius=None,
    denv=None,
    tracers=None,
    velocity=None,
    geometry=None,
    **kwargs,
):
    """Apply a framework given by the names of its strategies.

    This is what ``VoidsSingle.to_framework`` and
    ``VoidsEnsemble.to_framework`` call.

    Without ``preset``, each property uses the strategy given for it, or
    ``"not_available"``. With ``preset``, the framework starts from the
    preset (see :data:`PRESETS`): its strategies and its settings. Then the
    strategies given for particular properties replace those of the
    preset, and the settings in ``kwargs`` replace its settings.

    Examples
    --------
    >>> voids.to_framework(preset="spherical_integrated_density")
    >>> # the preset, with another geometry and a larger search
    >>> voids.to_framework(
    ...     preset="spherical_integrated_density",
    ...     geometry="voronoi_hull",
    ...     r_max=200,
    ... )

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``. It is not modified.
    batches : int, default 1
        Number of batches for the pair searches of every strategy (per
        catalogue, for an ensemble).
    preset : str, optional
        Name of a predefined framework (see :data:`PRESETS`).
    radius, denv, tracers, velocity, geometry : str, optional
        Name of the strategy of each property (see :data:`STRATEGIES`).
        When given, it replaces the one of the preset.
    **kwargs
        Settings of the strategies, shared by all of them (e.g.
        ``r_max=200`` for ``integrated_delta``). They replace those of the
        preset.

    Returns
    -------
    VoidsABC
        A new sample of the same kind, with the properties of the framework.
    """
    given = {
        "radius": radius,
        "denv": denv,
        "tracers": tracers,
        "velocity": velocity,
        "geometry": geometry,
    }
    base = select_preset(preset)
    names = {
        prop: (
            name
            if name is not None
            else base["strategies"].get(prop, "not_available")
        )
        for prop, name in given.items()
    }
    settings = {**base["settings"], **kwargs}

    strategies = {
        prop: select_strategy(prop, name) for prop, name in names.items()
    }
    return _framework(voids, batches, **strategies, **settings)


def select_preset(name):
    """The preset called ``name``.

    No preset (``None``) has no strategies and no settings.
    """
    if name is None:
        return {"strategies": {}, "settings": {}}
    if name not in PRESETS:
        raise ValueError(
            f"Unknown framework preset {name!r}; available: "
            f"{', '.join(PRESETS)}."
        )
    return PRESETS[name]


def select_strategy(prop, name):
    """The strategy function called ``name`` of property ``prop``."""
    available = STRATEGIES[prop]
    if name not in available:
        raise ValueError(
            f"Unknown {prop} strategy {name!r}; available: "
            f"{', '.join(available)}."
        )
    return available[name]


def _framework(
    voids,
    batches=1,
    *,
    radius=_not_available.not_available,
    denv=_not_available.not_available,
    tracers=_not_available.not_available,
    velocity=_not_available.not_available,
    geometry=_not_available.not_available,
    **kwargs,
):
    """Apply a framework given by its strategy functions.

    The strategies are called in the order of the parameters (radius,
    denv, tracers, velocity, geometry), on a sample that holds the
    properties computed so far: later strategies may use earlier properties
    (e.g. the radius). The properties the input already had are not kept;
    the input is not modified.

    Every strategy is called as ``strategy(current, batches=batches,
    property_name=<property>, **kwargs)``: ``property_name`` lets generic
    strategies (``not_available``, ``from_extra``) know which property they
    compute; the others ignore it.

    The name of the framework (the names of its strategies joined by
    ``+``) and the settings each strategy used are recorded in the
    processed sample (``voids.framework``).

    Parameters
    ----------
    voids : VoidsABC
        ``VoidsSingle`` or ``VoidsEnsemble``. It is not modified.
    batches : int, default 1
        Number of batches for the pair searches of every strategy (per
        catalogue, for an ensemble).
    radius, denv, tracers, velocity, geometry : callable, optional
        The strategy function of each property. Default
        ``not_available``.
    **kwargs
        Settings of the strategies, shared by all of them (e.g.
        ``r_max=200`` for ``integrated_delta``).

    Returns
    -------
    VoidsABC
        A new sample of the same kind, with the properties of the framework.
    """
    validators.integer_validator(value=batches, name="batches")

    strategies = {
        "radius": radius,
        "denv": denv,
        "tracers": tracers,
        "velocity": velocity,
        "geometry": geometry,
    }

    # The properties are computed from scratch. ``current`` shares the
    # registry being filled, so each strategy sees the properties computed
    # before it (e.g. the new radius).
    properties = GlobalProperties()
    current = attrs.evolve(voids, properties_=properties)
    for prop, strategy in strategies.items():
        settings = {**kwargs, "property_name": prop}
        setattr(properties, prop, strategy(current, batches, **settings))

    return attrs.evolve(
        voids,
        properties_=properties,
        framework=framework_info(strategies, kwargs),
    )


# =============================================================================
# DESCRIPTION
# =============================================================================


def framework_info(strategies, kwargs):
    """:class:`FrameworkInfo` recorded in the processed sample.

    Parameters
    ----------
    strategies : dict
        The strategy (function) of each property.
    kwargs : dict
        Settings given to the framework.
    """
    return FrameworkInfo(
        name="+".join(s.__name__ for s in strategies.values()),
        parameters={
            prop: {
                "strategy": strategy.__name__,
                "parameters": strategy_settings(strategy, prop, kwargs),
            }
            for prop, strategy in strategies.items()
        },
    )


def strategy_settings(strategy, prop, kwargs):
    """Settings used by a strategy: its keyword-only parameters.

    Settings a strategy used: its keyword-only parameters, with the value given
    in ``kwargs`` (or ``property_name``) or else its default.
    """
    given = {**kwargs, "property_name": prop}
    return {
        name: _to_json(given.get(name, param.default))
        for name, param in inspect.signature(strategy).parameters.items()
        if param.kind is inspect.Parameter.KEYWORD_ONLY
    }


# =============================================================================
# UTILS
# =============================================================================


def _to_json(value):
    """Convert a strategy setting to JSON types."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (np.ndarray, BinArray)):
        return np.asarray(value).tolist()
    if isinstance(value, (list, tuple)):
        return [_to_json(v) for v in value]
    if isinstance(value, BinsScheeme):
        return {
            "radial_bins": _to_json(value.radial_bins),
            "mu_s_bins": _to_json(value.mu_s_bins),
            "sigma_pi_bins": _to_json(value.sigma_pi_bins),
        }
    raise TypeError(
        f"Cannot describe strategy setting of type {type(value).__name__}."
    )
