#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Void accessors: Analysis tools for void catalogs."""

# This module contains all accessor tools for analyzing void catalogs
# Accessors are registered on the Voids class and provide additional
# functionality like cleaning, profiling, estimators, etc.

from .void_stacking import VoidStacking, BinsScheeme, BinArray

__all__ = ["VoidStacking", "BinsScheeme", "BinArray"]
