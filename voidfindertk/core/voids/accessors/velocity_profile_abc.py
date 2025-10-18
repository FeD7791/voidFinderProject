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

"""Abstract Base Class for Velocity Profile analysis in cosmological voids."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC, abstractmethod

import attrs

from . import velocity_plot
from ....utils import format_outputs


# =============================================================================
# FUNCTIONS
# =============================================================================


@attrs.define(repr=False)
class VelocityProfile(ABC):
    """
    Abstract Base Class for velocity profile analysis around cosmological \
    voids.

    This class defines the standard interface for calculating and analyzing
    velocity profiles in void environments. It provides the foundational
    structure that concrete implementations must follow, ensuring consistency
    across different velocity profile calculation methods.

    Parameters
    ----------
    _counts : array-like
        Particle counts in radial bins around voids.
    _radius : array-like
        Radial distance values for profile calculation.
    _v_mean : array-like
        Mean velocity values in radial bins.

    Attributes
    ----------
    counts : property
        Returns the particle counts in radial bins.
    radius : property
        Returns the radial distance values.
    v_mean : property
        Returns the mean velocity values.
    plot : plot_acc.VelocityProfilePlotter
        Plotting accessor for velocity profile visualization.

    Methods
    -------
    differential_profile()
        Calculate differential velocity profile (abstract).
    cummulative_profile()
        Calculate cumulative velocity profile (abstract).
    stacked_profile()
        Calculate stacked velocity profile across multiple voids (abstract).
    velocity_dispersion()
        Calculate velocity dispersion profile (abstract).

    Notes
    -----
    This is an abstract base class (ABC) and cannot be instantiated directly.
    Concrete subclasses must implement all abstract methods.

    The velocity profiles are typically calculated as:
    - Differential: v(r) at specific radial bins
    - Cumulative: integrated velocity profile
    - Stacked: average profile across multiple voids
    - Dispersion: velocity spread around the mean

    Examples
    --------
    >>> # Example of implementing a concrete subclass
    >>> class FixedScaleVelocityProfile(VelocityProfile):
    ...     def differential_profile(self, bins, range=None):
    ...         # Implementation for fixed scale differential profile
    ...         pass
    ...
    ...     def cummulative_profile(self, bins, range=None):
    ...         # Implementation for fixed scale cumulative profile
    ...         pass
    ...
    ...     def stacked_profile(self, bins, range=None, n_batches=None):
    ...         # Implementation for fixed scale stacked profile
    ...         pass
    ...
    ...     def velocity_dispersion(self, bins, range=None):
    ...         # Implementation for fixed scale velocity dispersion
    ...         pass

    See Also
    --------
    plot_acc.VelocityProfilePlotter : Plotting utilities for velocity profiles
    format_outputs : Utility functions for output formatting

    References
    ----------
    .. [1] Hamaus, N., et al. "Universal density profile for cosmic voids."
           Physical Review Letters 117.9 (2016): 091302.
    .. [2] Paz, D., et al. "Velocity profiles of cosmic voids."
           Monthly Notices of the Royal Astronomical Society 414.4 (2011):
           2029-2037.

    Implementation Details
    ----------------------
    The class uses the `attrs` library for concise class definitions with
    automatic initialization and validation. The `plot` attribute provides
    a convenient interface for visualization through the
    VelocityProfilePlotter accessor pattern.
    """

    _counts = attrs.field()
    _radius = attrs.field()
    _v_mean = attrs.field()

    @property
    def counts(self):
        """
        Particle counts in radial bins.

        Returns
        -------
        array-like
            Number of particles in each radial bin around voids.

        Examples
        --------
        >>> profile.counts
        array([150, 145, 138, ..., 12, 8, 3])
        """
        return self._counts

    @property
    def radius(self):
        """
        Radial distance values for profile calculation.

        Returns
        -------
        array-like
            Radial distances from void centers in appropriate units
            (Mpc/h for FixedScale, R_v for ScaledRadius).

        Examples
        --------
        >>> profile.radius
        array([0.1, 0.2, 0.3, ..., 4.8, 4.9, 5.0])
        """
        return self._radius

    @property
    def v_mean(self):
        """
        Mean velocity values in radial bins.

        Returns
        -------
        array-like
            Mean radial velocity in each bin, typically in km/s.

        Examples
        --------
        >>> profile.v_mean
        array([-125.3, -118.7, -95.4, ..., 45.2, 52.8, 61.3])
        """
        return self._v_mean

    # Plot accessor
    plot: "velocity_plot.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: velocity_plot.VelocityProfilePlotter(self),
            takes_self=True,
        ),
    )

    @abstractmethod
    def differential_profile(self):
        """
        Calculate differential velocity profile.

        This method should compute the velocity profile v(r) as a function
        of radius, showing the local velocity at each radial bin.

        Returns
        -------
        object
            A data object containing at least:
            - radius: array of radial values
            - profile: array of velocity values
            - Additional implementation-specific attributes

        Notes
        -----
        The differential profile represents the local velocity field
        around voids and is essential for understanding the immediate
        dynamical environment.

        Raises
        ------
        NotImplementedError
            This is an abstract method and must be implemented by subclasses.
        """
        pass

    @abstractmethod
    def cummulative_profile(self):
        """
        Calculate cumulative velocity profile.

        This method should compute the integrated velocity profile,
        providing information about the overall velocity field within
        a given radius.

        Returns
        -------
        object
            A data object containing at least:
            - radius: array of radial values
            - profile: array of cumulative velocity values
            - Additional implementation-specific attributes

        Notes
        -----
        Cumulative profiles are useful for understanding the total
        velocity effect within different radial scales.

        Raises
        ------
        NotImplementedError
            This is an abstract method and must be implemented by subclasses.
        """
        pass

    @abstractmethod
    def stacked_profile(self):
        """
        Calculate stacked velocity profile across multiple voids.

        This method should compute the average velocity profile by
        stacking results from multiple voids, reducing noise and
        revealing universal patterns.

        Returns
        -------
        object
            A data object containing at least:
            - radius: array of radial values
            - profile: array of stacked velocity values
            - cov: covariance matrix of the stacked profile (optional)
            - Additional implementation-specific attributes

        Notes
        -----
        Stacked profiles are crucial for identifying universal void
        properties and reducing sample variance.

        Raises
        ------
        NotImplementedError
            This is an abstract method and must be implemented by subclasses.
        """
        pass

    @abstractmethod
    def velocity_dispersion(self):
        """
        Calculate velocity dispersion profile.

        This method should compute the velocity dispersion σ‖(r) as a
        function of radius, typically normalized by the global velocity
        dispersion.

        Returns
        -------
        object
            A data object containing at least:
            - radius: array of radial values
            - disp: array of velocity dispersion values
            - Additional implementation-specific attributes

        Notes
        -----
        Velocity dispersion profiles help understand the random motion
        component around voids and are often used to normalize peculiar
        velocity measurements.

        Raises
        ------
        NotImplementedError
            This is an abstract method and must be implemented by subclasses.
        """
        pass

    def __repr__(self):
        """
        Return a formatted string representation of the VelocityProfile \
        instance.

        Returns
        -------
        str
            Formatted string representation showing the class name and
            key attributes.

        Examples
        --------
        >>> profile
        <VelocityProfile: counts_shape=(100,), radius_range=[0.1, 5.0]>
        """
        repr = format_outputs.repr(self_class=self)
        return repr
