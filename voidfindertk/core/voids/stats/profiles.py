from functools import wraps
from collections.abc import Iterable
import pickle


import attrs

import numpy as np

import scipy


from ...binning import BinArray
from .void_stacking import VoidStacking
from .plots import ProfilePlotter
from ....utils import format_outputs





def compute_stacked_profiles(void_stacking:VoidStacking, catalog_mean_dens:float, rv=None):
    integrated_density = []
    differential_density = []

    void_frame_radial_velocity = []
    obs_frame_radial_velocity = []

    void_frame_velocity_x_dispersion = []
    obs_frame_velocity_x_dispersion = []
    void_frame_velocity_y_dispersion = []
    obs_frame_velocity_y_dispersion = []
    void_frame_velocity_z_dispersion = []
    obs_frame_velocity_z_dispersion = []

    monopole_moment = []
    dipole_moment = []
    quadrupole_moment = []

    xi_mu_s_map = []
    xi_sigma_pi_map = []

    # Stacked profiles



    for vs_u in void_stacking._update_stacked_properties:
        integrated_density.append(
            _integrated_density_profile(
                n_tracers=vs_u._n_tracers,
                radial_bins=(
                    void_stacking._bins_scheeme._radial_bins),
                catalog_mean_dens=catalog_mean_dens,
                n_voids=vs_u.n_voids,
                rv_norm=rv if rv is not None else 0.
            )
        )

        differential_density.append(
            _differential_density_profile(
                n_tracers=vs_u._n_tracers,
                radial_bins=(
                    void_stacking._bins_scheeme._radial_bins),
                catalog_mean_dens=catalog_mean_dens,
                n_voids=vs_u.n_voids,
                rv_norm=rv if rv is not None else 0.
            )
        )

        void_frame_radial_velocity.append(
            _radial_velocity_profile(
                n_tracers=vs_u._n_tracers,
                sum_radial_v=vs_u._vf_sum_rad_v
            )
        )
        obs_frame_radial_velocity.append(
            _radial_velocity_profile(
                n_tracers=vs_u._n_tracers,
                sum_radial_v=vs_u._obs_sum_rad_v
            )
        )
        vf_dipersion = _velocity_dispersion_profile(
                n_tracers=vs_u._n_tracers,
                sum_vx=vs_u._vf_sum_vx,
                sum_vy=vs_u._vf_sum_vy,
                sum_vz=vs_u._vf_sum_vz,
                sum_vx_2=vs_u._vf_sum_vx_2,
                sum_vy_2=vs_u._vf_sum_vy_2,
                sum_vz_2=vs_u._vf_sum_vz_2
            )
        void_frame_velocity_x_dispersion.append(vf_dipersion[0])
        void_frame_velocity_y_dispersion.append(vf_dipersion[1])
        void_frame_velocity_z_dispersion.append(vf_dipersion[2])


        obs_dipersion = _velocity_dispersion_profile(
                n_tracers=vs_u._n_tracers,
                sum_vx=vs_u._obs_sum_vx,
                sum_vy=vs_u._obs_sum_vy,
                sum_vz=vs_u._obs_sum_vz,
                sum_vx_2=vs_u._obs_sum_vx_2,
                sum_vy_2=vs_u._obs_sum_vy_2,
                sum_vz_2=vs_u._obs_sum_vz_2
            )
        obs_frame_velocity_x_dispersion.append(obs_dipersion[0])
        obs_frame_velocity_y_dispersion.append(obs_dipersion[1])
        obs_frame_velocity_z_dispersion.append(obs_dipersion[2])



        xi_mu_s = _xi_mu_s(
            n_voids=vs_u._n_voids,
            n_tracers=vs_u._n_tracers_mu_s,
            mu_s_bins=void_stacking._bins_scheeme.mu_s_bins,
            catalog_mean_dens=catalog_mean_dens,
            rv_norm=rv if rv is not None else 0.
            )
        
        xi_sigma_pi = _xi_sigma_pi(
            n_voids=vs_u._n_voids,
            n_tracers=vs_u._n_tracers_sigma_pi,
            sigma_pi_bins=(
                void_stacking._bins_scheeme.sigma_pi_bins),
            catalog_mean_dens=catalog_mean_dens,
            rv_norm=rv if rv is not None else 0.
        )


        if xi_mu_s is not None:
            xi_mu_s = np.where(np.isfinite(xi_mu_s), xi_mu_s, 0.0)
        if xi_sigma_pi is not None:
            xi_sigma_pi = np.where(np.isfinite(xi_sigma_pi), xi_sigma_pi, 0.0)


        xi_mu_s_map.append(xi_mu_s)
        xi_sigma_pi_map.append(xi_sigma_pi)

        monopole_moment.append(
            _xi_multipoles(
                n=0,
                xi=xi_mu_s,
                mu_s_bins=void_stacking._bins_scheeme.mu_s_bins
                )
            )

        dipole_moment.append(
            _xi_multipoles(
                n=1,
                xi=xi_mu_s,
                mu_s_bins=void_stacking._bins_scheeme.mu_s_bins
                )
        )

        quadrupole_moment.append(
            _xi_multipoles(
                n=2,
                xi=xi_mu_s,
                mu_s_bins=void_stacking._bins_scheeme.mu_s_bins
                )
        )



    return StackedProfiles(
        integrated_density=integrated_density,
        diff_density=differential_density,
        void_frame_radial_velocity=void_frame_radial_velocity,
        obs_frame_radial_velocity=obs_frame_radial_velocity,
        void_frame_velocity_x_dispersion=void_frame_velocity_x_dispersion,
        void_frame_velocity_y_dispersion=void_frame_velocity_y_dispersion,
        void_frame_velocity_z_dispersion=void_frame_velocity_z_dispersion,
        obs_frame_velocity_x_dispersion=obs_frame_velocity_x_dispersion,
        obs_frame_velocity_y_dispersion=obs_frame_velocity_y_dispersion,
        obs_frame_velocity_z_dispersion=obs_frame_velocity_z_dispersion,
        monopole_moment=monopole_moment,
        dipole_moment=dipole_moment,
        quadrupole_moment=quadrupole_moment,
        xi_mu_s_map=xi_mu_s_map,
        xi_sigma_pi_map=xi_sigma_pi_map,
        bins_scheeme=void_stacking._bins_scheeme,
    )
    





def compute_single_profiles(void_stacking: VoidStacking, catalog_mean_dens: float, rv=None):
    """Density and velocity profiles only. Used for individual void statistics."""
    integrated_density = []
    differential_density = []
    void_frame_radial_velocity = []
    obs_frame_radial_velocity = []
    void_frame_velocity_x_dispersion = []
    void_frame_velocity_y_dispersion = []
    void_frame_velocity_z_dispersion = []
    obs_frame_velocity_x_dispersion = []
    obs_frame_velocity_y_dispersion = []
    obs_frame_velocity_z_dispersion = []

    rv_norm = rv if rv is not None else 0.

    for vs_u in void_stacking._update_stacked_properties:
        integrated_density.append(
            _integrated_density_profile(
                n_tracers=vs_u._n_tracers,
                radial_bins=void_stacking._bins_scheeme._radial_bins,
                catalog_mean_dens=catalog_mean_dens,
                n_voids=vs_u.n_voids,
                rv_norm=rv_norm,
            )
        )
        differential_density.append(
            _differential_density_profile(
                n_tracers=vs_u._n_tracers,
                radial_bins=void_stacking._bins_scheeme._radial_bins,
                catalog_mean_dens=catalog_mean_dens,
                n_voids=vs_u.n_voids,
                rv_norm=rv_norm,
            )
        )
        void_frame_radial_velocity.append(
            _radial_velocity_profile(
                n_tracers=vs_u._n_tracers,
                sum_radial_v=vs_u._vf_sum_rad_v,
            )
        )
        obs_frame_radial_velocity.append(
            _radial_velocity_profile(
                n_tracers=vs_u._n_tracers,
                sum_radial_v=vs_u._obs_sum_rad_v,
            )
        )
        vf_disp = _velocity_dispersion_profile(
            n_tracers=vs_u._n_tracers,
            sum_vx=vs_u._vf_sum_vx, sum_vy=vs_u._vf_sum_vy, sum_vz=vs_u._vf_sum_vz,
            sum_vx_2=vs_u._vf_sum_vx_2, sum_vy_2=vs_u._vf_sum_vy_2, sum_vz_2=vs_u._vf_sum_vz_2,
        )
        void_frame_velocity_x_dispersion.append(vf_disp[0])
        void_frame_velocity_y_dispersion.append(vf_disp[1])
        void_frame_velocity_z_dispersion.append(vf_disp[2])

        obs_disp = _velocity_dispersion_profile(
            n_tracers=vs_u._n_tracers,
            sum_vx=vs_u._obs_sum_vx, sum_vy=vs_u._obs_sum_vy, sum_vz=vs_u._obs_sum_vz,
            sum_vx_2=vs_u._obs_sum_vx_2, sum_vy_2=vs_u._obs_sum_vy_2, sum_vz_2=vs_u._obs_sum_vz_2,
        )
        obs_frame_velocity_x_dispersion.append(obs_disp[0])
        obs_frame_velocity_y_dispersion.append(obs_disp[1])
        obs_frame_velocity_z_dispersion.append(obs_disp[2])

    return StackedProfiles(
        integrated_density=integrated_density,
        diff_density=differential_density,
        void_frame_radial_velocity=void_frame_radial_velocity,
        obs_frame_radial_velocity=obs_frame_radial_velocity,
        void_frame_velocity_x_dispersion=void_frame_velocity_x_dispersion,
        void_frame_velocity_y_dispersion=void_frame_velocity_y_dispersion,
        void_frame_velocity_z_dispersion=void_frame_velocity_z_dispersion,
        obs_frame_velocity_x_dispersion=obs_frame_velocity_x_dispersion,
        obs_frame_velocity_y_dispersion=obs_frame_velocity_y_dispersion,
        obs_frame_velocity_z_dispersion=obs_frame_velocity_z_dispersion,
        bins_scheeme=void_stacking._bins_scheeme,
        # xi_mu_s_map, xi_sigma_pi_map, multipolos → None (default)
    )







def _none_arguments_helper(elements):
    args_ = []
    for arg in elements:
        if isinstance(arg, BinArray):
            args_.append(arg.values)
        else:
            args_.append(arg)
    return args_


def none_cheking(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        if any(x is None for x in _none_arguments_helper(elements=args)):
            return None
        if any(
            x is None for x in _none_arguments_helper(elements=kwargs.values())):
            return None
        else:
            return func(*args, **kwargs)
    return wrapper






@none_cheking
def _integrated_density_profile(
        n_tracers, radial_bins, catalog_mean_dens, n_voids, rv_norm):
    
    volume = np.cumsum(radial_bins.linear_volume) if isinstance(
        rv_norm, float | np.float64 | np.float32
        ) else np.cumsum(radial_bins.rv_linear_volume(radius=rv_norm)) / len(rv_norm)

    rho = np.cumsum(n_tracers) / volume
    rho_med = catalog_mean_dens
    return (rho / n_voids) / rho_med - 1


@none_cheking
def _differential_density_profile(
        n_tracers, radial_bins, catalog_mean_dens, n_voids, rv_norm):
    
    volume = radial_bins.linear_volume if isinstance(
        rv_norm, float | np.float64 | np.float32
        ) else radial_bins.rv_linear_volume(radius=rv_norm) / len(rv_norm)
    rho = n_tracers / volume
    rho_med = catalog_mean_dens
    return (rho / n_voids) / rho_med - 1


@none_cheking
def _radial_velocity_profile(n_tracers, sum_radial_v):
    return np.array(sum_radial_v) / n_tracers

@none_cheking
def _velocity_dispersion_profile(
    n_tracers, sum_vx, sum_vy, sum_vz, sum_vx_2, sum_vy_2, sum_vz_2):

    dispersion_x = np.sqrt(sum_vx_2 / n_tracers - (sum_vx / n_tracers)**2)
    dispersion_y = np.sqrt(sum_vy_2 / n_tracers - (sum_vy / n_tracers)**2)
    dispersion_z = np.sqrt(sum_vz_2 / n_tracers - (sum_vz / n_tracers)**2)

    return dispersion_x, dispersion_y, dispersion_z


@none_cheking
def _xi_mu_s(n_voids, n_tracers, mu_s_bins, catalog_mean_dens, rv_norm):
    
    volume = mu_s_bins.spherical_volume if isinstance(
        rv_norm, float | np.float64 | np.float32
        ) else mu_s_bins.rv_spherical_volume(radius=rv_norm) / len(rv_norm)
    
    dr = n_voids*volume*catalog_mean_dens
    return n_tracers / dr - 1

@none_cheking
def _xi_sigma_pi(n_voids, n_tracers, sigma_pi_bins, catalog_mean_dens, rv_norm):
    
    volume = sigma_pi_bins.cylindrical_volume if isinstance(
        rv_norm, float | np.float64 | np.float32
        ) else sigma_pi_bins.rv_cylindrical_volume(radius=rv_norm) / len(rv_norm)
    
    dr = n_voids*volume*catalog_mean_dens
    return n_tracers / dr - 1


@none_cheking
def _xi_multipoles(n, xi, mu_s_bins):
    mu_bins=mu_s_bins[0]
    s_bins=mu_s_bins[1]
    return _xi_s_multipoles(xi=xi, mu_bin=mu_bins, s_bin=s_bins, n=n)[0]



@none_cheking
def _xi_s_multipoles(xi, mu_bin, s_bin, n):
    s_mids = 0.5 * (s_bin[1:] + s_bin[:-1])    # (49,)
    mu_mids = 0.5 * (mu_bin[1:] + mu_bin[:-1])  # (19,)

    pol = scipy.special.legendre(n)
    integrand = xi * pol(mu_mids)[:, None]       # (19, 49)

    xi_l_s = (2*n+1)/2 * scipy.integrate.simpson(
        integrand, x=mu_mids, axis=0             # integra sobre µ → (49,)
    )
    return xi_l_s, s_mids







@attrs.define(repr=False)
class StackedProfiles:
    # Profiles
    _integrated_density = attrs.field(default=None)
    _diff_density = attrs.field(default=None)

    _obs_frame_radial_velocity = attrs.field(default=None)
    _void_frame_radial_velocity = attrs.field(default=None)

    _obs_frame_velocity_x_dispersion = attrs.field(default=None)
    _obs_frame_velocity_y_dispersion = attrs.field(default=None)
    _obs_frame_velocity_z_dispersion = attrs.field(default=None)

    _void_frame_velocity_x_dispersion = attrs.field(default=None)
    _void_frame_velocity_y_dispersion = attrs.field(default=None)
    _void_frame_velocity_z_dispersion = attrs.field(default=None)

    _monopole_moment = attrs.field(default=None)
    _dipole_moment = attrs.field(default=None)
    _quadrupole_moment = attrs.field(default=None)

    _xi_mu_s_map = attrs.field(default=None)
    _xi_sigma_pi_map = attrs.field(default=None)
    _vsf = attrs.field(default=None)
    _vef = attrs.field(default=None)
    _vsf_vef_dist = attrs.field(default=None)

    # Mids and bins
    _bins_scheeme = attrs.field(default=None)

    # color parameter
    _grid_parameter = attrs.field(default=None)



    @property
    def integrated_density(void_stacking):
        return void_stacking._integrated_density
    @property
    def diff_density(void_stacking):
        return void_stacking._diff_density

    @property
    def obs_frame_radial_velocity(void_stacking):
        return void_stacking._obs_frame_radial_velocity
    @property
    def void_frame_radial_velocity(void_stacking):
        return void_stacking._void_frame_radial_velocity


    @property
    def obs_frame_velocity_x_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_x_dispersion
    @property
    def obs_frame_velocity_y_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_y_dispersion
    @property
    def obs_frame_velocity_z_dispersion(void_stacking):
        return void_stacking._obs_frame_velocity_z_dispersion


    @property
    def void_frame_velocity_x_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_x_dispersion
    @property
    def void_frame_velocity_y_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_y_dispersion
    @property
    def void_frame_velocity_z_dispersion(void_stacking):
        return void_stacking._void_frame_velocity_z_dispersion
    

    @property
    def monopole_moment(void_stacking):
        return void_stacking._monopole_moment
    @property
    def dipole_moment(void_stacking):
        return void_stacking._dipole_moment
    @property
    def quadrupole_moment(void_stacking):
        return void_stacking._quadrupole_moment
    

    @property
    def xi_mu_s_map(void_stacking):
        return void_stacking._xi_mu_s_map
    @property
    def xi_sigma_pi_map(void_stacking):
        return void_stacking._xi_sigma_pi_map


    @property
    def vsf(void_stacking):
        return void_stacking._vsf
    @property
    def vef(void_stacking):
        return void_stacking._vef
    @property
    def vsf_vef_dist(void_stacking):
        return void_stacking._vsf_vef_dist

    @property
    def bins_scheeme(void_stacking):
        return void_stacking._bins_scheeme


    plot: "ProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda void_stacking: ProfilePlotter(void_stacking),
            takes_self=True,
        ),
    )

    def __repr__(void_stacking):
        return format_outputs.repr(self_class=void_stacking)

    def to_pickle(void_stacking, filename, **kwargs):
        """Save Void to pickle.

        Parameters
        ----------
            filename: pathlike object, str.
                Directory where the object is saved.
        Notes
        -----
            filename = path/to/dir/void.pkl
        """
        with open(filename, "wb") as f:
            pickle.dump(void_stacking, f, **kwargs)