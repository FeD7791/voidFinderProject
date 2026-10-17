from abc import ABC, abstractmethod
from types import SimpleNamespace

import attrs

import numpy as np

import matplotlib.pyplot as plt

import scipy
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import quad

import seaborn as sns

from ....utils import validators

# =============================================================================
# CORRFUNC
# =============================================================================

@attrs.define
class CorrFuncPlotter:
    
    _corrfunc = attrs.field()
    
    def _multipole_plotter(self, multipole, ax, **plt_kws):
        ax = plt.gca() if ax is None else ax
        sns.lineplot(x=self._corrfunc.s, y=multipole, ax=ax, **plt_kws)
        return ax
    
    def monopole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._monopole, ax=ax, **kwargs
        )
        
    def dipole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._dipole, ax=ax, **kwargs
        )
    
    def quadrupole(self, ax=None, **kwargs):
        return self._multipole_plotter(
            multipole=self._corrfunc._quadrupole, ax=ax, **kwargs
        )


@attrs.define
class SurveyCorrFunc:
    
    _s:np.ndarray = attrs.field()
    _monopole:np.ndarray = attrs.field()
    _dipole:np.ndarray = attrs.field()
    _quadrupole:np.ndarray = attrs.field()
    
    plot:CorrFuncPlotter = attrs.field(
        init=False,
        default=attrs.Factory(CorrFuncPlotter, takes_self=True)
    )
    
    @property
    def s(self):
        return self._s
    @property
    def monopole(self):
        return self._monopole
    @property
    def dipole(self):
        return self._dipole
    @property
    def quadrupole(self):
        return self._quadrupole
    

# =============================================================================
# LOS Handlers
# =============================================================================



@attrs.define
class LosHandler:
    _disp_vector:np.ndarray = attrs.define()
    _voids_centers:np.ndarray = attrs.define()
    _counts_xyz:list = attrs.define()


    @property
    def disp_vector(self):
        return self._disp_vector
    @property
    def voids_centers(self):
        return self._voids_centers
    @property
    def counts_xyz(self):
        return self._counts_xyz

    @property
    def los_void_center(self):
        """Returns void centre positions as LOS"""
        old_center_positions = self.voids_centers - self.disp_vector
        
        los=(
            old_center_positions / np.linalg.norm(
                old_center_positions, axis=1
                    )[:, None]
        )
        return los

    
    @property
    def midpoint(self):
        """Returns midpoint LOS between tracer and void centre."""

        void_centers = self.voids_centers - self.disp_vector
        
        los_ = []
        for center, xyz in zip(void_centers, self._counts_xyz):
            los = center + 0.5 * xyz
            los_.append(los / np.linalg.norm(los, axis=1)[:, None])

        return los_
    
    def los(self, kind):
        validators.string_options_validator(
            str_value=kind,
            str_options=["midpoint", "void_centers"]
            )

        if kind=="midpoint":
            return self.midpoint
        
        if kind=="void_centers":
            return self.los_void_center






# =============================================================================
# METHODS
# =============================================================================


def vgcf_interface(
        dd_mu:list,
        dd_s:list,
        dr_mu:list,
        dr_s:list,
        mu_bins:np.ndarray,
        s_bins:np.ndarray,
        n_data:int,
        n_ran:int
        ):
    
    dd_counts = get_counts(
        mu=dd_mu, s=dd_s, mu_bins=mu_bins, s_bins=s_bins
        )
    
    dr_counts = get_counts(
        mu=dr_mu, s=dr_s, mu_bins=mu_bins, s_bins=s_bins
    )
    
    s_mu_map = mu_s_correlation_func(
        dd_counts,
        dr_counts,
        n_data=n_data,
        n_ran=n_ran
        )

    mu_mids = (mu_bins[1:] + mu_bins[:-1]) / 2

    s_mids = (s_bins[1:] + s_bins[:-1]) / 2

    
    multipoles = {}
    multipoles["s"] = s_mids
    for i , name in enumerate(["monopole", "dipole", "quadrupole"]):
        multipole, _ = _xi_s_multipoles(
            xi=s_mu_map.T, mu=mu_mids, s=s_mids, n=i
            )
        multipoles[name] = multipole
    
    return SurveyCorrFunc(**multipoles)








def _xi_s_multipoles(xi, mu, s, n):

    xi_interp = RegularGridInterpolator(
        (mu, s),
        xi,
        method="cubic",
        bounds_error=False,
        fill_value=None,
    )

    pol =  scipy.special.legendre(n)

    xi_l_s = np.array([
        (2 * n + 1) / 2
        * quad(lambda mu_i: xi_interp((mu_i, s_i)) * pol(mu_i), -1, 1)[0]
        for s_i in s
    ])

    return xi_l_s, s




def mu_s_correlation_func(dd_counts, dr_counts, n_data, n_ran):
    
    """Calculates correlation function as DD/DR -1. The method casts
    nan elements to zero for interpolation safety in posterior steps.

    """
    
    dd = (dd_counts * n_ran)
    dr = (dr_counts * n_data)
    
    xi = np.divide(
        dd,
        dr,
        out=np.full_like(dd_counts, 0., dtype=float),
        where=dr != 0,
    )

    xi = xi - 1

    return xi





def get_counts(mu, s, mu_bins, s_bins):

    counts = np.zeros((len(s_bins) - 1, len(mu_bins) - 1))

    for s_, mu_ in zip(s, mu):

        hist, _, _ = np.histogram2d(
            s_,
            mu_,
            bins=(s_bins, mu_bins)
        )

        counts += hist
    return counts
