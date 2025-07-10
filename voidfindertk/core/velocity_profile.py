import warnings


import attrs

import numpy as np


from . import plot_acc
from ..utils import box_to_grid


def _find_tracers(box, centers, max_rad, **grispy_kwargs):
    """
    Given a box of tracers and void centers this function will find the tracers
    up to a given distance from a center

    Parameters
    ----------
        box : Box
            Box with the tracers.

        centers : np.ndarray, shape (n,3)
            Array of (x,y,z) positions of void centers

        max_rad : float
            Maximun radius to perform search.

    Returns
    -------
        dist, index : tuple
        Tuple of lists of :
            - dist: distances from tracer to a particular center
            - index: indexes of the tracers that lie close to the center
    """
    grid = box_to_grid.get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.bubble_neighbors(
        centres=centers, distance_upper_bound=max_rad, sorted=True
    )

    return dist, index


def _get_radial_unitary_vectors(dist, index, box, xyz_centers):
    """
    Parameters
    ----------
        dist : list
            List of arrays of distances from tracers to void centers
        index : list
            List of arrays of indexes from tracers within a void
        box : voidfindertk.box.Box
            Box object
        xyz_centers : numpy.ndarray, (n,3)
            2D (x,y,z) positions of void centers
    """
    boxsize = box.size()
    xyz_tracers = np.column_stack((box.arr_.x, box.arr_.y, box.arr_.z))
    rho = [
        (
            (
                xyz_tracers[i_]
                - center
                - boxsize * np.round((xyz_tracers[i_] - center) / boxsize)
            ).T
            / d_
        ).T
        for d_, i_, center in zip(dist, index, xyz_centers)
    ]
    return rho


def _perform_radial_velocity_projection(rho, index, box):
    """
    Parameters
    ----------
        rho : list
            List of arrays of shape (n,3) of unitary vectors.
        index : list
            List of arrays of indexes from tracers within a void
        box : voidfindertk.box.Box
            Box object
    """
    vxvyvz_tracers = np.column_stack((box.arr_.vx, box.arr_.vy, box.arr_.vz))

    dot_product = [
        np.einsum("ij,ij->i", vxvyvz_tracers[i_], r_)
        for r_, i_ in zip(rho, index)
    ]
    return dot_product


def _jackknife_resampling(hist_matrix, n_batches):
    """
    Perform jackknife resampling over the histogram matrix.

    Parameters
    ----------
    hist_matrix : np.ndarray of shape (n_voids, n_bins)
        Histogram count matrix.
    n_batches : int
        Number of jackknife batches to use.

    Returns
    -------
    x_jack : np.ndarray of shape (n_bins,)
        Jackknife estimate of the mean profile.
    cov : np.ndarray of shape (n_bins, n_bins)
        Covariance matrix estimated via jackknife resampling.

    Raises
    ------
    ValueError
        If the number of batches is smaller than the number of bins.
    """
    # Total number of voids
    n = hist_matrix.shape[0]
    # Validator:
    if n_batches < hist_matrix.shape[1]:
        raise ValueError("n_batches should be > than number of bins")
    # Fist split indexes
    batches = np.array_split(hist_matrix, n_batches, axis=0)
    batches = np.array(batches, dtype=object)

    # Build new stochastic variable x_ : n_batches x n_bins
    x_ = np.array(
        [
            np.sum(
                np.concatenate(np.delete(batches, i, axis=0), axis=0), axis=0
            )
            * (1 / (n - len(b)))
            for i, b in enumerate(batches)
        ]
    )

    # Mean value of the new stochastic variable
    x_jack = np.mean(x_, axis=0)  # 1 x n_bins
    # Lets calculate cov-matrix
    cov = np.zeros((x_.shape[1], x_.shape[1]))
    for i, xi in enumerate(x_):
        ki = len(batches[i])
        # Weights compatible with the leaving k out
        weight = ki / ((n - ki) * n_batches)
        diff = ((xi - x_jack).reshape(-1, 1)).astype(np.float64)
        cov += weight * (diff @ diff.T)

    # Just a warning about the cov matrix
    rank = np.linalg.matrix_rank(cov)
    shape = cov.shape[1]
    if shape > rank:
        warnings.warn(
            f"Cov Matrix is singular! cause: rank is {rank} and \
            shape is: {shape}"
        )
    return x_jack, cov


def _calculate_average_velocity_single_void(
    projected_velocity, digitize_index, available_indexes
):
    mean = []
    std = []
    for i in available_indexes:
        mean.append(
            np.mean(projected_velocity[np.where(i == digitize_index)[0]])
        )
        std.append(
            np.std(projected_velocity[np.where(i == digitize_index)[0]])
        )
    return mean, std


def compute_velocity_profiles(
    box, centers, max_rad, bins, n_batches, **kwargs
):

    # Get bins
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins + 1)

    dist, index = _find_tracers(
        box=box, centers=centers, max_rad=max_rad, **kwargs
    )
    rho = _get_radial_unitary_vectors(
        dist=dist, index=index, box=box, xyz_centers=centers, max_rad=max_rad
    )
    v_projection = _perform_radial_velocity_projection(
        rho=rho, index=index, box=box
    )

    # Now we have to separate the tracers by radial distance bins
    # This will digitize by row

    index = [
        np.digitize(d_, bins=bins) - 1 for d_ in dist
    ]  # With this index starts from 0
    available_indexes = np.arange(0, len(bins) - 1)

    average_velocity_matrix = []
    std_average_matrix = []
    # For each void we will take the velocities, and their digitize index
    for v_, i_ in zip(v_projection, index):
        mean, std = _calculate_average_velocity_single_void(
            projected_velocity=v_,
            digitize_index=i_,
            available_indexes=available_indexes,
        )
        average_velocity_matrix.append(mean)
        std_average_matrix.append(std)
    average_velocity_matrix = np.nan_to_num(
        np.array(average_velocity_matrix), nan=0.0
    )
    std_average_matrix = np.nan_to_num(np.array(std_average_matrix), nan=0.0)
    # Next the mean statistic is calculated using the average_velocity_matrix
    # To perform this calculation we use jackknife
    v_mean_jack, cov = _jackknife_resampling(
        hist_matrix=average_velocity_matrix, n_batches=n_batches
    )
    mids = (bins[1:] + bins[:-1]) / 2

    return VelocityProfile(
        # Velocity profiles (Matrix) shape n_voids x n_bins
        velocity_profiles=average_velocity_matrix,
        # Error of velocities (Matrix) shape n_voids x n_bins
        velocity_profiles_std=std_average_matrix,
        # Covariance matrix of jackknife calculation (Matrix) n_bins x n_bins
        cov=cov,
        # Radius mid bins (array) shape 1 x n_bins
        radius=mids * box.x.unit,
    )


@attrs.define
class VelocityProfile:
    # Velocity profiles (Matrix) shape n_voids x n_bi
    velocity_profiles = attrs.field(default=False, converter=np.float64)
    # Error of velocities (Matrix) shape n_voids x n_bins
    velocity_profiles_std = attrs.field(default=False, converter=np.float64)
    # Covariance matrix of jackknife calculation (Matrix) n_bins x n_bins
    cov = attrs.field(default=None)
    # Radius mid bins (array) shape 1 x n_bins
    radius = attrs.field(default=None)
    # Error value of mean velocity values, (array) shape 1 x n_bins
    mean_error = attrs.field(init=False)
    # Plot accessor
    plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
        ),
    )

    # Calculate errors for profiles
    def __attrs_post_init__(self):
        std = self.velocity_profiles_std
        cov = self.cov
        # (1) Internal variance of each point (average over samples)
        internal_var = np.mean(std**2, axis=0)  # shape (n_bins,)

        # (2) Variance from the covariance matrix (diagonal)
        external_var = np.diag(cov)  # shape (n_bins,)

        # (3) Total variance ; self.velocity_profiles.shape[0] = n_voids
        total_var = (
            internal_var / self.velocity_profiles.shape[0] + external_var
        )

        # (4) Total standard deviation
        total_std = np.sqrt(total_var)  # shape (n_bins,)
        self.mean_error = total_std

    def void_velocity_profile(self, n):
        return self.velocity_profiles[n], self.velocity_profiles_std[n]

    def mean_diff_velocity(self):
        return np.mean(self.velocity_profiles, axis=0), self.mean_error
