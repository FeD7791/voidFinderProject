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

"""Plots of void profiles.

Every :class:`~voidfindertk.core.voids.stats.profiles.Profiles` object has a
``plot`` attribute, a :class:`ProfilePlots`, with one method per profile::

    result = VoidStatistics(bins_scheeme)(voids)

    # Stacked by property: one curve per property bin, coloured by the bin.
    stacked = result.stacked(BinsProperties(radius=BinArray([10, 20, 30])))
    stacked.radius.plot.integrated_density()
    stacked.radius.plot.integrated_density(kind="2d")  # map + contours

    # Individual voids: one plain line per void (all, or some of them).
    single = result.single()
    single.plot.diff_density(index=[0, 5, 10])

Two kinds of plot are available for the 1D profiles:

* ``kind="1d"`` (default). For stacked profiles, one curve per property bin
  coloured by the bin centre, with a colorbar. For single profiles, one
  line per void, without colorbar.
* ``kind="2d"`` (stacked profiles only). A filled contour map with the
  profile bins on x, the property bins on y and the profile value on the
  colorbar.

All plots use the paper style of :func:`paper_style`: large fonts
(:func:`set_paper_rc`), inward ticks on every side and the profile symbol
in the upper right corner.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import functools

import attrs

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

import numpy as np


# =============================================================================
# STYLE
# =============================================================================


def set_paper_rc():
    """Set the matplotlib font sizes used for paper figures.

    Updates the global ``matplotlib.rcParams`` (font, axis label and tick
    label sizes), so later figures keep this style. Use
    ``matplotlib.rc_context()`` around your code to keep it local.
    """
    mpl.rcParams.update({
        "font.size": 20,
        "axes.labelsize": 35,
        "xtick.labelsize": 20,
        "ytick.labelsize": 20,
    })


def paper_style(label=None):
    """Decorate a plotting function that returns an ``Axes``.

    The decorated function:

    1. calls :func:`set_paper_rc` before plotting,
    2. sizes the axis labels and tick labels with those rcParams (also when
       the user passes an ``ax`` created before),
    3. draws major and minor ticks pointing inwards on every side,
    4. writes ``label`` in the upper right corner of the axes.

    Parameters
    ----------
    label : str, optional
        Default text written inside the axes. ``None`` writes nothing.

    Returns
    -------
    callable
        The decorator. The decorated function accepts an extra keyword
        ``text`` that replaces ``label`` (``text=None`` hides it).

    Examples
    --------
    >>> @paper_style(r"$\\xi(r)$")
    ... def my_plot(ax):
    ...     ax.plot([0, 1], [0, 1])
    ...     return ax
    >>> my_plot(ax)                 # with the default label
    >>> my_plot(ax, text="custom")  # replace the label
    """
    def decorator(method):
        @functools.wraps(method)
        def wrapper(*args, text=label, **kwargs):
            set_paper_rc()
            ax = method(*args, **kwargs)
            ax.xaxis.label.set_size(mpl.rcParams["axes.labelsize"])
            ax.yaxis.label.set_size(mpl.rcParams["axes.labelsize"])
            ax.minorticks_on()
            ax.tick_params(
                axis="both", which="major", direction="in",
                length=10, width=1.5, top=True, right=True,
                labelsize=mpl.rcParams["xtick.labelsize"])
            ax.tick_params(
                axis="both", which="minor", direction="in",
                length=5, width=1.0, top=True, right=True)
            if text:
                ax.text(
                    0.97, 0.97, text, transform=ax.transAxes,
                    ha="right", va="top", fontsize=30)
            return ax
        return wrapper
    return decorator


# =============================================================================
# AXIS LABELS
# =============================================================================

_R_LABEL = r"Distance, $r$ [Mpc/h]"
_R_NORM_LABEL = r"Distance, $r/R_V$"
_S_LABEL = r"Distance, $s$ [Mpc/h]"

# Label of the property used for the stacking, by ``BinsProperties`` name.
# Used on the colorbar (kind="1d") or on the y axis (kind="2d").
_PROPERTY_LABELS = {
    "radius": r"Void radius, $R_V$ [Mpc/h]",
    "denv": r"Environment, $\Delta_{\rm env}$",
    "velocity": r"Void velocity, $v_V$ [km/s]",
    "ellipticity": r"Ellipticity, $e$",
}


# =============================================================================
# PLOTS
# =============================================================================

@attrs.define
class ProfilePlots:
    """Plotter of a :class:`Profiles` object, available as ``profiles.plot``.

    Parameters
    ----------
    stacked_profiles : Profiles
        Profiles to plot. Created automatically by ``Profiles``; there is
        no need to build a ``ProfilePlots`` by hand.

    Notes
    -----
    **Profiles methods.** ``integrated_density``, ``diff_density``,
    ``obs_frame_radial_velocity``, ``void_frame_radial_velocity``,
    ``obs_frame_velocity_z_dispersion``, ``void_frame_velocity_z_dispersion``,
    ``monopole_moment``, ``dipole_moment`` and ``quadrupole_moment``. All of
    them accept the same arguments:

    kind : {"1d", "2d"}, default "1d"
        ``"1d"`` draws one curve per row of the profile. ``"2d"`` draws a
        contour map of the whole profile matrix (stacked profiles only).
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. Defaults to ``plt.gca()``.
    xlabel, ylabel : str, optional
        Axis labels. Each method has a default ``"<description>, <symbol>"``.
        With ``kind="2d"`` the y axis shows the stacking property and
        ``ylabel`` goes to the colorbar.
    text : str or None, optional
        Text in the upper right corner; ``None`` hides it.

    Only with ``kind="1d"``:

    index : array-like of int, optional
        Rows to plot (property bins or voids). Defaults to all of them.
    cmap : str, default "RdBu_r"
        Colormap of the stacked curves.
    colorbar_label : str, optional
        Label of the colorbar. Defaults to the stacking property.
    normalize : bool, default False
        Divide the x values of each curve by the centre of its property bin
        (``r / R_V`` when stacking by radius).
    **plot_kws
        Any other keyword goes to ``Axes.plot`` (``lw``, ``ls``, ...).

    Only with ``kind="2d"``:

    levels : int or array-like, default 10
        Contour levels.
    label : str, optional
        Colorbar label. Defaults to ``ylabel``.

    All methods return the ``Axes`` they drew on.

    **Correlation maps.** ``xi_sigma_pi_map`` and ``xi_mu_s_map`` draw the
    2D correlation function of one stacked group.

    **Stacked or single.** The mode comes from the ``Profiles`` object:
    ``VoidStatisticsResult.stacked`` and ``stack`` give stacked profiles,
    ``VoidStatisticsResult.single`` gives one profile per void. Single
    profiles have no multipoles and no correlation maps.

    Examples
    --------
    >>> stacked = result.stacked(BinsProperties(denv=BinArray(edges))).denv
    >>> fig, axes = plt.subplots(1, 2, figsize=(22, 10))
    >>> stacked.plot.integrated_density(ax=axes[0], lw=2)
    >>> stacked.plot.integrated_density(kind="2d", ax=axes[1], levels=12)

    >>> single = result.single()
    >>> single.plot.obs_frame_radial_velocity(index=[0, 1, 2], text=None)
    """

    _stacked_profiles = attrs.field()


    def _cbar_1d(self, profile, mids, index=None, ax=None, **plot_kws):
        """Curves of ``profile`` against ``mids`` (``_cbar_1d_interface``)."""
        return _cbar_1d_interface(
            profile=profile,
            mids=mids,
            property_binning=self._stacked_profiles.property_binning,
            index=index,
            ax=ax,
            **plot_kws)

    def _cbar_2d(self, profile, mids, ax=None, levels=10, label=None):
        """Contour map of a stacked profile.

        x = ``mids`` (profile bins), y = property bins, colour = profile.
        """
        return _correlation_maps(
            a_mids=mids,
            b_mids=self._stacked_profiles.property_binning.mids,
            xi=profile,
            levels=levels,
            ax=ax,
            label=label,
            kind=None,
        )

    def _preamble_interface(
            self, profile, xlabel, ylabel, kind="1d", bins=None, **plot_kws):
        """Common path of the profile methods.

        Picks the x bins (radial by default), sets the property label on the
        colorbar (``"1d"``) or on the y axis (``"2d"``), draws with
        ``_cbar_1d`` or ``_cbar_2d`` and writes the axis labels.
        """
        bins = (
            self._stacked_profiles.bins_scheeme.radial_bins.mids
            if bins is None else bins
        )
        prop_label = _PROPERTY_LABELS.get(
            self._stacked_profiles.property_name)
        if kind == "1d":
            plot_kws.setdefault("colorbar_label", prop_label)
            if plot_kws.get("normalize") and xlabel == _R_LABEL:
                xlabel = _R_NORM_LABEL
        else:
            # 2d: the profile goes to the colorbar, the property to y.
            plot_kws.setdefault("label", ylabel)
            ylabel = prop_label
        plotter = {"1d": self._cbar_1d, "2d": self._cbar_2d}[kind]
        ax = plotter(profile=profile, mids=bins, **plot_kws)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        return ax

    @paper_style(r"$\Delta(r)$")
    def integrated_density(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the integrated density contrast, $\Delta(r)$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault(
            "ylabel", r"Integrated density contrast, $\Delta(r)$")
        profile = self._stacked_profiles.integrated_density
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$\delta(r)$")
    def diff_density(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the differential density contrast, $\delta(r)$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault("ylabel", r"Density contrast, $\delta(r)$")
        profile = self._stacked_profiles.diff_density
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$v_r^{\rm obs}$")
    def obs_frame_radial_velocity(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the radial velocity, observer frame, $v_r^{\rm obs}$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault(
            "ylabel", r"Radial velocity, $v_r^{\rm obs}$ [km/s]")
        profile = self._stacked_profiles.obs_frame_radial_velocity
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$v_r^{\rm void}$")
    def void_frame_radial_velocity(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the radial velocity, void frame, $v_r^{\rm void}$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault(
            "ylabel", r"Radial velocity, $v_r^{\rm void}$ [km/s]")
        profile = self._stacked_profiles.void_frame_radial_velocity
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$\sigma_z^{\rm void}$")
    def void_frame_velocity_z_dispersion(
            self, kind="1d", ax=None, **plot_kws):
        r"""Plot the z velocity dispersion, void frame, $\sigma_z^{\rm void}$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault(
            "ylabel", r"Velocity dispersion, $\sigma_z^{\rm void}$ [km/s]")
        profile = self._stacked_profiles.void_frame_velocity_z_dispersion
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$\sigma_z^{\rm obs}$")
    def obs_frame_velocity_z_dispersion(
            self, kind="1d", ax=None, **plot_kws):
        r"""Plot the z velocity dispersion, obs. frame, $\sigma_z^{\rm obs}$.

        The x axis uses the radial bins, ``r``. See :class:`ProfilePlots`
        for ``kind``, ``ax``, labels and ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _R_LABEL)
        plot_kws.setdefault(
            "ylabel", r"Velocity dispersion, $\sigma_z^{\rm obs}$ [km/s]")
        profile = self._stacked_profiles.obs_frame_velocity_z_dispersion
        return self._preamble_interface(
            profile=profile, kind=kind, ax=ax, **plot_kws)

    @paper_style(r"$\xi_0(s)$")
    def monopole_moment(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the monopole of the correlation function, $\xi_0(s)$.

        The x axis uses the ``s`` bins of ``mu_s_bins``.

        Only for stacked profiles (single profiles have no multipoles).
        See :class:`ProfilePlots` for ``kind``, ``ax``, labels and
        ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _S_LABEL)
        plot_kws.setdefault("ylabel", r"Monopole, $\xi_0(s)$")
        profile = self._stacked_profiles.monopole_moment
        return self._preamble_interface(
            profile=profile,
            kind=kind,
            bins=self._stacked_profiles.bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)

    @paper_style(r"$\xi_1(s)$")
    def dipole_moment(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the dipole of the correlation function, $\xi_1(s)$.

        The x axis uses the ``s`` bins of ``mu_s_bins``.

        Only for stacked profiles (single profiles have no multipoles).
        See :class:`ProfilePlots` for ``kind``, ``ax``, labels and
        ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _S_LABEL)
        plot_kws.setdefault("ylabel", r"Dipole, $\xi_1(s)$")
        profile = self._stacked_profiles.dipole_moment
        return self._preamble_interface(
            profile=profile,
            kind=kind,
            bins=self._stacked_profiles.bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)

    @paper_style(r"$\xi_2(s)$")
    def quadrupole_moment(self, kind="1d", ax=None, **plot_kws):
        r"""Plot the quadrupole of the correlation function, $\xi_2(s)$.

        The x axis uses the ``s`` bins of ``mu_s_bins``.

        Only for stacked profiles (single profiles have no multipoles).
        See :class:`ProfilePlots` for ``kind``, ``ax``, labels and
        ``**plot_kws``.

        Returns
        -------
        matplotlib.axes.Axes
        """
        plot_kws.setdefault("xlabel", _S_LABEL)
        plot_kws.setdefault("ylabel", r"Quadrupole, $\xi_2(s)$")
        profile = self._stacked_profiles.quadrupole_moment
        return self._preamble_interface(
            profile=profile,
            kind=kind,
            bins=self._stacked_profiles.bins_scheeme.mu_s_bins[1].mids,
            ax=ax, **plot_kws)

    @paper_style()
    def xi_sigma_pi_map(self, index, ax=None, **plt_kws):
        r"""Plot the correlation map $\xi(\sigma, \pi)$ of one stacked group.

        The quarter computed in ``(sigma, pi)`` is mirrored on both axes, so
        the map is symmetric around the origin.

        Parameters
        ----------
        index : int
            Stacked group (property bin) to plot.
        ax : matplotlib.axes.Axes, optional
            Axes to draw on. Defaults to ``plt.gca()``.
        levels : int, default 10
            Number of contour levels between ``vmin`` and ``vmax``.
        vmin, vmax : float, default -1, 1
            Range of the colour scale.
        xlim, ylim : tuple, optional
            Axis limits.
        xlabel, ylabel : str, optional
            Axis labels.
        text : str, optional
            Text in the upper right corner (none by default).

        Returns
        -------
        matplotlib.axes.Axes
        """
        plt_kws.setdefault(
            "xlabel", r"Perpendicular distance, $\sigma$ [Mpc/h]")
        plt_kws.setdefault("ylabel", r"Parallel distance, $\pi$ [Mpc/h]")
        sigma_bins = self._stacked_profiles.bins_scheeme.sigma_pi_bins[0]
        pi_bins = self._stacked_profiles.bins_scheeme.sigma_pi_bins[1]


        plt_kws.setdefault("levels", 10)
        plt_kws.setdefault("xlim", None)
        plt_kws.setdefault("ylim", None)
        plt_kws.setdefault("vmin", -1)
        plt_kws.setdefault("vmax", 1)

        xi = self._stacked_profiles.xi_sigma_pi_map
        norm = Normalize(
            vmin=plt_kws["vmin"],
            vmax=plt_kws["vmax"]
            )
        
        plt_kws.update({
            "levels": np.linspace(
                plt_kws["vmin"],
                plt_kws["vmax"],
                plt_kws["levels"],
            )
        })




            
        ax_ = _correlation_interface(
            xi=xi[index].T,
            ax=ax,
            a_bins=sigma_bins,
            b_bins=pi_bins,
            kind="symmetric",
            label=r"$\xi(\sigma, \pi)$",
            norm=norm,
            **plt_kws
        )
        ax_.set_xlim(plt_kws["xlim"])
        ax_.set_ylim(plt_kws["ylim"])
        ax_.set_xlabel(plt_kws["xlabel"])
        ax_.set_ylabel(plt_kws["ylabel"])

        
        return ax_
    
    @paper_style()
    def xi_mu_s_map(self, index, ax=None, **plt_kws):
        r"""Plot the correlation map $\xi(\mu, s)$ of one stacked group.

        Parameters
        ----------
        index : int
            Stacked group (property bin) to plot.
        ax : matplotlib.axes.Axes, optional
            Axes to draw on. Defaults to ``plt.gca()``.
        levels : int, default 10
            Number of contour levels between ``vmin`` and ``vmax``.
        vmin, vmax : float, default -1, 1
            Range of the colour scale.
        xlim, ylim : tuple, optional
            Axis limits.
        xlabel, ylabel : str, optional
            Axis labels.
        text : str, optional
            Text in the upper right corner (none by default).

        Returns
        -------
        matplotlib.axes.Axes
        """
        plt_kws.setdefault("xlabel", r"Cosine to line of sight, $\mu$")
        plt_kws.setdefault("ylabel", _S_LABEL)
        mu_bins = self._stacked_profiles.bins_scheeme.mu_s_bins[0]
        s_bins = self._stacked_profiles.bins_scheeme.mu_s_bins[1]


        plt_kws.setdefault("levels", 10)
        plt_kws.setdefault("xlim", None)
        plt_kws.setdefault("ylim", None)
        plt_kws.setdefault("vmin", -1)
        plt_kws.setdefault("vmax", 1)


        xi = self._stacked_profiles.xi_mu_s_map

        norm = Normalize(
            vmin=plt_kws["vmin"],
            vmax=plt_kws["vmax"]
            )
        
        plt_kws.update({
            "levels": np.linspace(
                plt_kws["vmin"],
                plt_kws["vmax"],
                plt_kws["levels"],
            )
        })


            
        ax_ = _correlation_interface(
            xi=xi[index].T,
            ax=ax,
            a_bins=mu_bins,
            b_bins=s_bins,
            label=r"$\xi(\mu, s)$",
            kind=None,
            norm=norm,
            **plt_kws
        )

        ax_.set_xlim(plt_kws["xlim"])
        ax_.set_ylim(plt_kws["ylim"])
        ax_.set_xlabel(plt_kws["xlabel"])
        ax_.set_ylabel(plt_kws["ylabel"])


            
        return ax_


# =============================================================================
# CBAR 1D
# =============================================================================


def _cbar_1d_interface(
        profile, mids, property_binning, index=None, ax=None, **plot_kws):
    """Draw the rows of ``profile`` against ``mids``.

    With ``property_binning`` (stacked profiles) each row is coloured by its
    property bin and a colorbar is added (see ``_colorbar_plot``). Without
    it (single profiles) each row is a plain line. ``index`` selects rows.
    """
    cmap = plot_kws.pop("cmap", "RdBu_r")
    colorbar_label = plot_kws.pop("colorbar_label", "property")
    normalize = plot_kws.pop("normalize", False)

    index = np.arange(len(profile)) if index is None else np.asarray(index)
    ax = plt.gca() if ax is None else ax

    # Single profiles: no property binning, plot each selected void.
    if property_binning is None:
        for idx in index:
            ax.plot(mids, profile[idx], **plot_kws)
        return ax

    return _colorbar_plot(
        profile=profile,
        property_binning=property_binning,
        index=index,
        ax=ax,
        cmap=cmap,
        colorbar_label=colorbar_label,
        mids=mids,
        normalize=normalize,
        **plot_kws)


def _colorbar_plot(
    profile,
    property_binning,
    index,
    ax,
    cmap,
    colorbar_label,
    mids,
    normalize,
    **plot_kws
    ):
        """Draw one curve per selected row, coloured by its property bin.

        The colour scale spans the centres of all property bins, so a subset
        of ``index`` keeps the same colours. With ``normalize`` the x values
        of each curve are divided by the centre of its bin.
        """
        prop_mids = property_binning.mids

        # 1. Get cmap
        cmap = plt.get_cmap(cmap)

        # 2. Build Normalization
        norm = plt.Normalize(vmin=min(prop_mids), vmax=max(prop_mids))

        # 3. Plot profiles
        for idx in index:
            ax.plot(
                mids / prop_mids[idx] if normalize else mids,
                profile[idx], color=cmap(norm(prop_mids[idx])), **plot_kws)

        # 4. Colorbar
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        ax.figure.colorbar(sm, ax=ax, label=colorbar_label)

        # 5 Return values
        return ax

# =============================================================================
# CORRELATION UTILS
# =============================================================================


def _correlation_interface(
    xi,
    ax,
    levels,
    label,
    a_bins,
    b_bins,
    kind,
    norm,
    **plt_kws
    ):
    """Call ``_correlation_maps`` with the centres of two ``BinArray``."""
    return _correlation_maps(
            a_mids=a_bins.mids,
            b_mids=b_bins.mids,
            xi=xi,
            levels=levels,
            ax=ax,
            label=label,
            kind=kind,
            norm=norm,
            **plt_kws
    )



def _correlation_maps(
    a_mids,
    b_mids,
    xi,
    levels,
    ax=None,
    label=r"$\xi(\mu, s)$",
    kind="symmetric",
    norm=None,
    **plt_kws
):
    """Filled contour map of ``xi`` with contour lines and a colorbar.

    ``xi`` has shape ``(len(b_mids), len(a_mids))``: ``a`` on x, ``b`` on y.
    With ``kind="symmetric"`` the map is mirrored on both axes (see
    ``_xi_full``).
    """
    ax = plt.gca() if ax is None else ax

    x, y = np.meshgrid(a_mids, b_mids)


    if kind=="symmetric":
        x, y = np.meshgrid(
        np.concatenate((-a_mids[::-1], a_mids)),
        np.concatenate((-b_mids[::-1], b_mids)),
        )
        z = _xi_full(xi=xi)
    else:
        z = xi

    cf = ax.contourf(x, y, z, levels=levels, cmap="RdBu_r", norm=norm)
    cs = ax.contour(x, y, z)


    ax.clabel(cs, inline=True, fontsize=8, colors="black")
    cbar = ax.figure.colorbar(cf, ax=ax)
    cbar.set_label(label)

    return ax



def _xi_full(xi):
    """Mirror a quarter map on both axes into the full map."""
    xi_full = np.hstack(
            (  # Mirror now along the y axis
                np.flip(
                    # Stack the two 1/4s row-wise (Vertical stack)
                    np.vstack(
                        (
                            # mirroring 1/4 from IV quadrant to I quadrant
                            # This is mirroring along the x axis
                            np.flip(xi, axis=0),
                            # Original 1/4 in the IV quadrant
                            xi,
                        )
                    ),
                    axis=1,
                ),
                np.vstack((np.flip(xi, axis=0), xi)),
            )
        )
    return xi_full