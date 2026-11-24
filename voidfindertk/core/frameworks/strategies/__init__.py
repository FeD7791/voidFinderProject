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

"""Strategies that compute the properties of the voids.

A framework is the set of strategies that characterises it: one per
property. Each property has its own subpackage, one module per method:

* radius: how the radius of each void is found;
* denv: how the environment density contrast is found;
* tracers: which tracers belong to each void;
* velocity: how the velocity of each void is found;
* geometry: which shape each void is given.
"""
