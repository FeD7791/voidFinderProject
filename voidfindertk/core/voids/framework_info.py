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

"""FrameworkInfo: framework and settings that gave a sample its properties.

Every void sample carries one in its ``framework`` field.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import json
from collections.abc import Mapping

import attrs

# =============================================================================
# FRAMEWORK INFO
# =============================================================================


def _parameters_converter(value):
    return {} if value is None else dict(value)


@attrs.define(frozen=True)
class FrameworkInfo:
    """Which framework gave a sample its properties, and with what settings.

    Parameters
    ----------
    name : str
        Framework name (``"No Framework"`` when none was applied).
    parameters : dict
        Settings of the framework (e.g. ``{"delta": -0.8}``). Must be
        JSON-serialisable so it can be saved with the sample.
    """

    name: str = attrs.field(default="No Framework", converter=str)
    parameters: dict = attrs.field(
        factory=dict, converter=_parameters_converter
    )

    @parameters.validator
    def _check_json(self, attribute, value):
        json.dumps(value)

    def to_dict(self):
        """Return the name and a copy of the parameters as a dict."""
        return {"name": self.name, "parameters": dict(self.parameters)}


def framework_converter(value):
    """Accept None, a name, a dict or a FrameworkInfo."""
    if value is None:
        return FrameworkInfo()
    if isinstance(value, FrameworkInfo):
        return value
    if isinstance(value, str):
        return FrameworkInfo(name=value)
    if isinstance(value, Mapping):
        return FrameworkInfo(**value)
    raise TypeError(
        "framework must be a FrameworkInfo, str or dict, "
        f"got {type(value).__name__}"
    )
