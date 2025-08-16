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

"""Format Outputs Module."""

# =============================================================================
# IMPORTS
# =============================================================================

import types

# =============================================================================
# FUNCTIONS
# =============================================================================


class Namespace(types.SimpleNamespace):
    def __repr__(self):
        names = ", ".join(vars(self).keys())
        return f"<Outputs: {names}>"