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

"""Module for effective radius and Void Size Calculation."""

# =============================================================================
# IMPORTS
# =============================================================================

from functools import wraps

import numpy as np


# =============================================================================
# VSF
# =============================================================================


def log_binning_and_log_output(bins_arg="bins"):
    """
    Decorator to:
    - Convert the `bins` argument from linear to log-spaced bins.
    - Apply np.log10 to the function's output.
    """

    def decorator(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            """Wrapper for void size function bin inputs.

            Mamps input bins to logscale.
            """
            # Handle bins passed as a keyword argument
            if bins_arg in kwargs:
                bins = kwargs[bins_arg]
                if isinstance(bins, (list, np.ndarray)):
                    # Replace bins with log-spaced bins
                    min_bin = np.min(bins)
                    max_bin = np.max(bins)
                    num_bins = len(bins) - 1
                    kwargs[bins_arg] = np.logspace(
                        np.log10(min_bin), np.log10(max_bin), num_bins + 1
                    )
                elif isinstance(bins, int):
                    kwargs[bins_arg] = np.logspace(
                        np.log10(0.5),
                        np.log10(np.max(kwargs["radius"])),
                        bins + 1,
                    )
            else:
                raise ValueError(
                    f"'{bins_arg}' argument must be provided as a keyword \
                        argument"
                )

            # Call the original function
            radius, counts = func(*args, **kwargs)

            # Return the log10 of the result, we guard for infinity values
            return (
                np.log10(radius),
                np.where(counts>0., np.log10(counts), np.nan)
                )

        return wrapper

    return decorator


@log_binning_and_log_output(bins_arg="bins")
def simple_vsf(
    *,
    radius,
    boxsize,
    bins,
):
    """Void Size Function calculator.

    Parameters
    ----------
        radius: numpy.ndarray
            Radius value of each void.
        boxsize: float
            Size of the box, used to compute the volume and density.
        bins: list, numpy,ndarray, int
            Values of bins to elaborate the histogram. Input bins if array or
            list must not be logarithmic, since bins are mapped to log scale.
    """
    # Volume of the simulation (Box volume)
    vol = boxsize ** 3

    # Histogram calculation
    counts, bin_edges = np.histogram(radius, bins=bins)

    # Mid values of the histogram
    mids = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    # Differential number density
    n = counts / (vol * np.diff(bin_edges))

    return mids, n

