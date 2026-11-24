#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# all rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Distribution of the radius: the void size function (VSF).

``VoidSizeFunction`` is what ``Radius.distribution`` returns; ``simple_vsf`` and
``find_shot_noise_radius`` back ``Radius.analysis_distribution`` (VSF with the
shot-noise radius from a power law + Schechter fit).
"""

# =============================================================================
# IMPORTS
# =============================================================================

from functools import wraps
import warnings


import attrs

import numpy as np

from scipy.optimize import curve_fit, minimize_scalar

from .plots import plot_vsf
from ....binning import BinArray
from voidfindertk.utils import format_outputs


# =============================================================================
# VSF
# =============================================================================


def log_binning_and_log_output(bins_arg="bins"):
    """Decorator to:
    - Convert the `bins` argument from linear to log-spaced bins.
    - apply np.log10 to the function's output.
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
            vsf = np.where(counts > 0.0, counts, np.nan)

            # Return the log10 of the result, we guard for infinity values
            return (
                np.log10(radius),
                np.log10(vsf),
            )

        return wrapper

    return decorator


@log_binning_and_log_output(bins_arg="bins")
def simple_vsf(
    *,
    radius,
    catalogue_volume,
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
    vol = catalogue_volume

    # Histogram calculation
    counts, bin_edges = np.histogram(radius, bins=bins)
    # Mid values of the histogram
    mids = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    # Differential number density
    n = counts / (vol * (np.log10(bin_edges[1:]) - np.log10(bin_edges[:-1])))

    return mids, n


# =============================================================================
# SHOT NOISE RaDIUS FINDER
# =============================================================================


def find_shot_noise_radius(
    vsf, radius, n_top=0, n_tail=5, remove_first_n=0, tol=0.01
):
    """
    Computes the shot-noise radius by fitting a power-law + Schechter model
    to the void size function (VSF) and finding their intersection.

    Parameters
    ----------
    vsf : array_like
        Void size function values (can contain NaNs; these are ignored).
    radius : array_like
        Corresponding void radii (same length as `vsf`).
    tol : float
        tolerance for "intersection".

    Returns
    -------
    Namespace
        a types.SimpleNamespace containing:
        - shot_noise_rad : float
            Estimated shot-noise radius from the intersection.
        - power_law : array
            Fitted power-law model evaluated at input radii.
        - schechter : array
            Fitted Schechter function evaluated at input radii.
        - radius : array
            Cleaned radii (NaNs removed).

    Notes
    -----
    This function performs:
    1. Initial estimation of power-law parameters from small-radius VSF points.
    2. Fits a power-law to radii <= threshold and a Schechter to radii > \
        threshold.
    3. Finds the intersection of the two fitted models to define the \
        shot-noise radius.
    """

    # Clean variables
    vsf_ = vsf[~np.isnan(vsf)]
    rad_ = radius[~np.isnan(vsf)]

    vsf_ = vsf_[remove_first_n:]
    rad_ = rad_[remove_first_n:]

    def shot_noise_radius_wrapper(r_thresh):
        return _shot_noise_radius_estimation_error(
            rad_=rad_, vsf_=vsf_, r_thresh=r_thresh, n_tail=n_tail, n_top=n_top
        )

    res = minimize_scalar(
        shot_noise_radius_wrapper, bounds=(rad_[0], rad_[-1]), method="bounded"
    )

    out = _shot_noise_radius_estimation(
        rad_=rad_, vsf_=vsf_, r_thresh=res.x, n_top=n_top, n_tail=n_tail
    )

    params_ = list(out.pwl_popt) + list(out.sch_popt)

    delta = 0.1
    shot_noise_radius = _pwr_law_schechter_intersection(
        res.x, delta, *params_, tol=tol
    )

    return format_outputs.Namespace(
        shot_noise_rad=shot_noise_radius,
        power_law=_power_law(rad_, *out.pwl_popt),
        schechter=_schechter_radius(rad_, *out.sch_popt),
        radius=rad_,
        vsf=vsf_,
    )


# =============================================================================
# UTILS
# =============================================================================


# SCHECHTER FUNCTION
def _schechter_radius(log10r, n_star, r_star, alpha):
    """
    Schechter-like function for void radius distribution in log-space.

    Parameters
    ----------
    log10r : array_like
        Void radius values in log10(R).
    n_star : float
        Normalization factor.
    r_star : float
        Characteristic radius.
    alpha : float
        Slope parameter for small-radius behavior.

    Returns
    -------
    log10_sch : array_like
        Log10 of the Schechter function evaluated at `log10r`.

    Notes
    -----
    Implements the algebraic form:
        n(R) dR = (n* / R*) * (R / R*)^alpha * exp(-R / R*) dR

    The function returns log10(n(R)) for fitting in log-space.
    """
    r = 10**log10r
    sch = (n_star / r_star) * (r / r_star) ** alpha * np.exp(-r / r_star)
    return np.log10(sch)


def _schechter_initial_estimation(rad, vsf, n_tail=5):
    """
    Estimate initial parameters (n_star, r_star, alpha) for the Schechter
    function.

    Parameters
    ----------
    rad : array_like
        Radii in log10(R).
    vsf : array_like
        VSF values in log10(n).
    n_tail : int, optional
        Number of points from the high-radius tail to use (default=5).

    Returns
    -------
    n_star : float
        Initial estimate of normalization.
    r_star : float
        Initial estimate of characteristic radius.
    alpha : float
        Initial estimate of slope.
    """
    # work in linear space for radius
    r = 10**rad
    # n = 10**vsf

    # use the last n_tail points
    r_tail = r[-n_tail:]
    vsf_tail = vsf[-n_tail:]

    # estimate slope alpha from tail points (log-log slope)
    alpha_, _ = np.polyfit(np.log10(r_tail), vsf_tail, 1)

    # guess r_star around median of tail radii
    r_star_ = np.median(r_tail)

    # pick one point to estimate n_star
    ri, ni = r_tail[len(r_tail) // 2], 10 ** vsf_tail[len(vsf_tail) // 2]
    n_star_ = ni * r_star_ * (r_star_ / ri) ** alpha_ * np.exp(ri / r_star_)

    return n_star_, r_star_, alpha_


# POWER LaW
def _power_law(logr, a, alpha):
    """
    Power-law function in log-space.

    Parameters
    ----------
    logr : array_like
        Log10 of radius values.
    a : float
        Normalization coefficient of the power law.
    alpha : float
        Slope of the power law.

    Returns
    -------
    log10_pw : array_like
        Log10 of the power-law evaluated at `logr`.
    """

    x = 10**logr

    pw_law = a * (x**alpha)
    return np.log10(pw_law)


def _power_law_initial_estimation(rad, vsf, n=4):
    """
    Provides an initial estimation for power-law parameters
    using selected points from the VSF.

    Parameters
    ----------
    rad : array_like
        Radius values.
    vsf : array_like
        Void size function values.
    n : int, optional
        Offset index to select which VSF points to use (default 0).

    Returns
    -------
    a_ : float
        Initial estimate of normalization.
    alpha_ : float
        Initial estimate of slope.

    Notes
    -----
    By default, it uses the 3rd and 5th points of VSF (indices 3 and 5).
    The offset `n` allows selecting other points.
    """
    y2 = rad[n + 2]
    y1 = rad[n]
    logr2 = vsf[n + 2]
    logr1 = vsf[n]
    alpha = (y2 - y1) / (logr2 - logr1)
    loga = y1 - alpha * logr1
    a = 10**loga
    return a, alpha


def _shot_noise_radius_estimation(rad_, vsf_, r_thresh, n_tail, n_top):
    """
    Fits a power-law and Schechter function to the VSF
    separated by the threshold radius.

    Parameters
    ----------
    rad_ : array_like
        Cleaned radius values.
    vsf_ : array_like
        Cleaned VSF values.
    r_thresh : float
        Threshold radius separating small-radius (power-law)
        and large-radius (Schechter) fitting regions.

    Returns
    -------
    Namespace
        Contains fitted parameters and covariances:
        - pwl_popt, pwl_pcov : parameters and covariance of power-law fit
        - sch_popt, sch_pcov : parameters and covariance of Schechter fit
    """

    a_, alpha_ = _power_law_initial_estimation(rad=rad_, vsf=vsf_, n=n_top)

    schechter_initial_params = _schechter_initial_estimation(
        rad=rad_, vsf=vsf_, n_tail=n_tail
    )

    idx0 = np.where(rad_ <= r_thresh)[0]
    idx1 = np.where(rad_ > r_thresh)[0]

    pwl_popt, pwl_pcov = curve_fit(
        _power_law,
        xdata=rad_[idx0],
        ydata=vsf_[idx0],
        p0=(a_, alpha_),
        maxfev=10000,
    )
    sch_popt, sch_pcov = curve_fit(
        _schechter_radius,
        xdata=rad_[idx1],
        ydata=vsf_[idx1],
        p0=schechter_initial_params,
        maxfev=10000,
    )
    return format_outputs.Namespace(
        pwl_popt=pwl_popt,
        pwl_pcov=pwl_pcov,
        sch_popt=sch_popt,
        sch_pcov=sch_pcov,
    )


def _shot_noise_radius_estimation_error(rad_, vsf_, r_thresh, n_top, n_tail):
    """
    Computes an error metric for the shot-noise radius estimation.

    Parameters
    ----------
    rad_ : array_like
        Radius values.
    vsf_ : array_like
        VSF values.
    r_thresh : float
        Threshold radius separating fitting regions.

    Returns
    -------
    error : float
        Sum of square roots of diagonals of covariance matrices
        of both fits (used as objective for minimization).
    """
    out = _shot_noise_radius_estimation(
        rad_=rad_, vsf_=vsf_, r_thresh=r_thresh, n_top=n_top, n_tail=n_tail
    )

    return np.max(
        np.concatenate(
            (np.sqrt(np.diag(out.pwl_pcov)), np.sqrt(np.diag(out.sch_pcov)))
        )
    )


def _pwr_law_schechter_intersection(
    rad, delta, a, alpha_pwr, n_star, r_star, alpha_sch, tol
):
    """
    Computes the approximate intersection between a power-law and a Schechter
    function.

    Parameters
    ----------
    rad : float
        approximate radius near intersection.
    delta : float
        Interval width to search for intersection.
    a, alpha_pwr : float
        Power-law parameters.
    n_star, r_star, alpha_sch : float
        Schechter parameters.
    tol : float
        tolerance for "intersection".

    Returns
    -------
    x_intersect : float
        Radius at which the two functions are closest (difference < tolerance
        if possible).
    """

    def diff_func(x):
        diff_ = _diff_pwr_law_schechter(
            x=x,
            a=a,
            alpha_pwr=alpha_pwr,
            n_star=n_star,
            r_star=r_star,
            alpha_sch=alpha_sch,
        )
        return diff_**2  # minimize squared difference

    # define search interval
    r_min = max(rad - delta, 0.0)
    r_max = rad + delta

    # minimize the squared difference
    res = minimize_scalar(diff_func, bounds=(r_min, r_max), method="bounded")

    x_intersect = res.x
    diff_best = np.abs(
        _diff_pwr_law_schechter(
            x=x_intersect,
            a=a,
            alpha_pwr=alpha_pwr,
            n_star=n_star,
            r_star=r_star,
            alpha_sch=alpha_sch,
        )
    )

    if diff_best > tol:
        # Optional: warn that intersection is approximate
        warnings.warn(
            f"No exact intersection found near rad={rad:.3f}. "
            f"Closest approach: x={x_intersect:.5f}, diff={diff_best:.5f}"
        )

    return x_intersect


def _diff_pwr_law_schechter(x, a, alpha_pwr, n_star, r_star, alpha_sch):
    """
    Difference between a power-law and a Schechter function at given radii.

    Parameters
    ----------
    x : array_like
        Radius values.
    a, alpha_pwr : float
        Power-law parameters.
    n_star, r_star, alpha_sch : float
        Schechter parameters.

    Returns
    -------
    diff : array_like
        Difference: power-law - Schechter.

    Notes
    -----
    This is used to find the intersection for the shot-noise radius.
    """
    return _power_law(x, a, alpha_pwr) - _schechter_radius(
        x, n_star, r_star, alpha_sch
    )


# =============================================================================
# VOID SIZE FUNCTION
# =============================================================================


@attrs.define
class VoidSizeFunction:
    _vsf = attrs.field()
    _err_pos = attrs.field()
    _err_neg = attrs.field()
    _bins = attrs.field()

    @property
    def vsf(self):
        return self._vsf
    @property
    def err_pos(self):
        return self._err_pos
    @property
    def err_neg(self):
        return self._err_neg
    @property
    def bins(self):
        """Centers of the valid (masked) radial bins."""
        return self._bins

    def plot(self, ax=None, **plot_kws):
        return plot_vsf(self, ax=ax, **plot_kws)

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)


def _vsf(hist_counts, volume_catalog, radial_bins: BinArray):
    radial_bins = BinArray(radial_bins)
    edges = radial_bins.values
    vsf = hist_counts / (
        volume_catalog * (np.log10(edges[1:]) - np.log10(edges[:-1])))
    error = vsf / np.sqrt(hist_counts)
    error_neg = np.log10(vsf) - np.log10(vsf - error)
    error_pos = np.log10(vsf + error) - np.log10(vsf)
    mask = (
    (vsf > 0.0) &
    (error_pos > 0.0) &
    (error_neg > 0.0) &
    np.isfinite(vsf) &
    np.isfinite(error_pos) &
    np.isfinite(error_neg)
    )

    return VoidSizeFunction(
        vsf=np.log10(vsf[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        bins=radial_bins.mids[mask],
    )
