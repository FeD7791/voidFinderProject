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

"""Distribution of the radius: the void size function (VSF).

``vsf(radius, bins, volume)`` returns a ``Namespace`` with the VSF and its
errors in the valid radius bins. With ``shot_noise=True`` (see
``with_shot_noise``) it also has the power law + Schechter fit and the
shot-noise radius where they intersect.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import warnings
from functools import wraps

import numpy as np

from scipy.optimize import curve_fit, minimize_scalar

from ..properties_abc import check_volume
from ....binning import BinArray
from .....utils import format_outputs

# =============================================================================
# SHOT NOISE RADIUS
# =============================================================================


#: Errors of a shot-noise fit that does not converge: ``curve_fit`` not
#: converging (RuntimeError), fewer points than parameters (TypeError),
#: too few bins for the initial estimates (IndexError), invalid values
#: (ValueError) or a singular system (LinAlgError).
_FIT_ERRORS = (
    RuntimeError,
    TypeError,
    IndexError,
    ValueError,
    np.linalg.LinAlgError,
)


def with_shot_noise(func):
    """Add the shot-noise radius to a VSF (keyword ``shot_noise=True``).

    The decorated function returns the ``Namespace`` of ``_vsf``. With
    ``shot_noise=True`` a power law (small radii) and a Schechter function
    (large radii) are fitted to ``log10(vsf)`` vs ``log10(bins)``, splitting
    the bins where the fit errors are smallest, and the output also has:

    - ``shot_noise_radius``: radius where both fits intersect, in the units
      of ``bins``.
    - ``power_law``, ``schechter``: ``log10`` of both fits at ``bins``.
    - ``power_law_params``: ``(a, alpha)``.
    - ``schechter_params``: ``(n_star, r_star, alpha)``.

    If the fit does not converge, the VSF is returned anyway, with a
    warning and all these fields set to ``None``.

    Keyword arguments of the fit, used only with ``shot_noise=True``:
    ``n_top`` (first bin of the power-law initial estimate, default 0),
    ``n_tail`` (last bins of the Schechter initial estimate, default 5),
    ``remove_first_n`` (bins left out of the fit, default 0) and ``tol``
    (tolerance of the intersection, default 0.01).
    """

    @wraps(func)
    def wrapper(
        *args,
        shot_noise=False,
        n_top=0,
        n_tail=5,
        remove_first_n=0,
        tol=0.01,
        **kwargs,
    ):
        out = func(*args, **kwargs)
        if not shot_noise:
            return out

        log_r = np.log10(out.bins)
        result = out.copy()
        # The fit does not always converge (few bins, degenerate VSF): then
        # the VSF is returned with the shot-noise fields set to None. This
        # is the only accepted ``try`` (besides brentq -> NaN in entropy.py).
        try:
            fit = find_shot_noise_radius(
                vsf=out.vsf,
                radius=log_r,
                n_top=n_top,
                n_tail=n_tail,
                remove_first_n=remove_first_n,
                tol=tol,
            )
        except _FIT_ERRORS as err:
            warnings.warn(
                f"Shot-noise radius not found ({type(err).__name__}: {err}); "
                "the shot-noise fields are None."
            )
            result.shot_noise_radius = None
            result.power_law = None
            result.schechter = None
            result.power_law_params = None
            result.schechter_params = None
            return result

        result.shot_noise_radius = 10**fit.shot_noise_rad
        result.power_law = _power_law(log_r, *fit.power_law_params)
        result.schechter = _schechter_radius(log_r, *fit.schechter_params)
        result.power_law_params = fit.power_law_params
        result.schechter_params = fit.schechter_params
        return result

    return wrapper


def find_shot_noise_radius(
    vsf, radius, n_top=0, n_tail=5, remove_first_n=0, tol=0.01
):
    """Compute the shot-noise radius from the void size function.

    Computes the shot-noise radius by fitting a power-law + Schechter model to
    the void size function (VSF) and finding their intersection.

    Parameters
    ----------
    vsf : array_like
        ``log10`` of the void size function (valid bins only).
    radius : array_like
        ``log10`` of the corresponding void radii (same length as `vsf`).
    n_top : int
        First bin used for the power-law initial estimate.
    n_tail : int
        Number of last bins used for the Schechter initial estimate.
    remove_first_n : int
        Number of first bins left out of the fit.
    tol : float
        tolerance for "intersection".

    Returns
    -------
    Namespace
        - shot_noise_rad : float
            ``log10`` of the shot-noise radius (intersection of both fits).
        - power_law_params : ndarray
            ``(a, alpha)`` of the power law.
        - schechter_params : ndarray
            ``(n_star, r_star, alpha)`` of the Schechter function.

    Notes
    -----
    This function performs:
    1. Initial estimation of power-law parameters from small-radius VSF points.
    2. Fits a power-law to radii <= threshold and a Schechter to radii > \
        threshold, with the threshold that minimises the fit errors.
    3. Finds the intersection of the two fitted models to define the \
        shot-noise radius.
    """
    vsf_ = np.asarray(vsf)[remove_first_n:]
    rad_ = np.asarray(radius)[remove_first_n:]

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
        power_law_params=out.pwl_popt,
        schechter_params=out.sch_popt,
    )


# =============================================================================
# UTILS
# =============================================================================


# SCHECHTER FUNCTION
def _schechter_radius(log10r, n_star, r_star, alpha):
    """Schechter-like function for void radius distribution in log-space.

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
    """Estimate initial Schechter parameters (n_star, r_star, alpha).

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
    """Power-law function in log-space.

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
    """Initial estimation of the power-law parameters from the VSF.

    Provides an initial estimation for power-law parameters using selected
    points from the VSF.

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
    """Fit a power-law and a Schechter function to the VSF.

    Fits a power-law and Schechter function to the VSF separated by the
    threshold radius.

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
    """Computes an error metric for the shot-noise radius estimation.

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
    """Approximate intersection of a power-law and a Schechter function.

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
    """Difference between a power-law and a Schechter function at given radii.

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


@with_shot_noise
def vsf(radius, bins, volume):
    """Void size function: ``dN / (V dlog10 R)`` in each radius bin.

    Parameters
    ----------
    radius : array_like
        Radius of each void (e.g. ``voids.properties_.radius``).
    bins : iterable
        Radius bin edges, at least 2 (any iterable or ``BinArray``).
    volume : float
        Volume of the sample the radii come from, e.g. ``voids.volume``
        (summed over catalogues for an ensemble).
    shot_noise : bool, default=False
        Add the shot-noise radius (see ``with_shot_noise``, which also
        lists the keyword arguments of the fit).

    Returns
    -------
    Namespace
        See ``_vsf`` (and ``with_shot_noise`` for ``shot_noise=True``).
    """
    bins = BinArray(bins)
    counts, _ = np.histogram(np.asarray(radius), bins=bins.values)
    return _vsf(counts, check_volume(volume), bins)


def _vsf(hist_counts, volume_catalog, radial_bins):
    """VSF of histogram counts, in the valid bins.

    Returns a ``Namespace`` with, for the bins with a positive VSF and
    finite errors:

    - ``bins``: centers of the bins.
    - ``vsf``: ``log10`` of the VSF.
    - ``err_pos``, ``err_neg``: Poisson errors of ``vsf`` (in dex).
    - ``counts``: number of voids in each bin.
    - ``edges``: all the bin edges (also of the bins left out).
    - ``mask``: which bins (of all ``edges``) are kept.
    """
    radial_bins = BinArray(radial_bins)
    edges = radial_bins.values
    vsf = hist_counts / (
        volume_catalog * (np.log10(edges[1:]) - np.log10(edges[:-1]))
    )
    error = vsf / np.sqrt(hist_counts)
    error_neg = np.log10(vsf) - np.log10(vsf - error)
    error_pos = np.log10(vsf + error) - np.log10(vsf)
    mask = (
        (vsf > 0.0)
        & (error_pos > 0.0)
        & (error_neg > 0.0)
        & np.isfinite(vsf)
        & np.isfinite(error_pos)
        & np.isfinite(error_neg)
    )

    return format_outputs.Namespace(
        bins=radial_bins.mids[mask],
        vsf=np.log10(vsf[mask]),
        err_pos=error_pos[mask],
        err_neg=error_neg[mask],
        counts=np.asarray(hist_counts)[mask],
        edges=edges,
        mask=mask,
    )
