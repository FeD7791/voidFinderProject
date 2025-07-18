import operator
import warnings


import attrs

import numpy as np


from . import plot_acc
from ..utils import box_to_grid, periodicity, statistics



def velocity_interface(box, centers, max_rad, weights,**grispy_kwargs):
    # Assume that if weights are provided, then you are normalizing by void
    # radius. In that case max_rad should be the units in void radius up to
    # the tracers are going to be searched for.
    if len(set(weights))!=1:
        max_rad = max_rad*np.max(weights)

    v_projection, dist, unit = _interface(box, centers, max_rad, weights, **grispy_kwargs)
    return VelocityProfile(radial_velocity_projections=v_projection, dist=dist, unit=unit)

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
    v_xyz = box.v_xyz_

    dot_product = [
        np.einsum("ij,ij->i", v_xyz[i_], r_)
        for r_, i_ in zip(rho, index)
    ]
    return dot_product


def _get_radial_unitary_vectors(dist, index, box, xyz_centers):

    boxsize = box.size()
    xyz_tracers = box.xyz_

    rho = []
    for index_, dist_, center in zip(index, dist, xyz_centers):

        cluster_tracers = periodicity.min_image_convention(
            arr=xyz_tracers[index_],
            box_length=boxsize,
            ref=center
        )

        # dfov = distance_from_origin_vector.
        distance_from_origin_vector = cluster_tracers - center
        # Make each vector of the distribution unitary.
        unitary_dfov = distance_from_origin_vector / dist_[:,np.newaxis]

        rho.append(unitary_dfov)

    return rho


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



def _interface(box, centers, max_rad, weights, **grispy_kwargs):

    if len(set(weights))==1:
        unit = fr"{box.x.unit} $h^{-1}$"
    else:
        unit = r"$r_{v}$"

    # In this step we will find the tracers that are within an sphere of radius
    # max_rad
    dist, index = _find_tracers(
        box=box, centers=centers, max_rad=max_rad, **grispy_kwargs
    )

    rho = _get_radial_unitary_vectors(
        dist=dist, index=index, box=box, xyz_centers=centers
    )
    v_projection = _perform_radial_velocity_projection(
        rho=rho, index=index, box=box
    )

    # Weight distances
    dist = [d_/w_ for d_,w_ in zip(dist, weights)]

    # You must return the dist also, because the binning will be in dist
    return v_projection, dist, unit

# def _calculate_average_velocity_single_void(
#     projected_velocity, digitize_index, available_indexes, logic_op
# ):
#     mean = []
#     std = []

#     for i in available_indexes:
#         indx_ = np.where(logic_op(i, digitize_index))[0]
#         mean.append(
#             np.mean(projected_velocity[indx_])
#         )
#         std.append(
#             np.std(projected_velocity[indx_])
#         )

#     return mean, std




def _build_bins_and_digitize_index(bins, dist):
    """Build bins and indexes by digitizing the distances of tracers to \
    void center.

    Parameters
    ----------
        bins : int or arraylike
            Bins to divide the distances.
        dist : list
            List of array distances.
    Returns
    -------
        bins : numpy.ndarray
            Array of bins.
        index : list
            List of digitize indexes for each void. Each index here, is a
            int value that indicates which bin the tracer belongs to.
        available_indexes : numpy.ndarray
            Array of all the posible values of indexes, if we have n bins
            then we will have indexes from 1 to n.
    """

    max_rad = np.max(np.concatenate(dist))

    # If the bins provided where int, then build them artificially
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins + 1)

    
    index = [
        np.digitize(d_, bins=bins) - 1 for d_ in dist
    ]  # With this index starts from 0
    available_indexes = np.arange(0, len(bins) - 1)

    return bins, index, available_indexes




# def _velocity_profile(*, v_projection, dist, bins, kind):

#     """Calculates the differential profile of a set of voids.

#     Parameters
#     ----------
#         v_projection : list of n_voids
#             A list of radial unitary vectors for each tracer of a void.
#         dist : list of n_voids
#             List of distances from void center to each tracer.
#         bins : int, numpy.ndarray
#             Radial distance bins.
#         kind : str , ['diff', 'cum']
#             Select if the profile is differential: 'diff' or cummulative: 'cum'

#     Returns
#     -------
#         average_velocity_matrix : numpy.ndarray , shape=(n_voids, n_bins)
#             Matrix where each (i,j) element holds the average velocity of
#             tracers of void i in the bin j.
#         std_average_matrix : numpy.ndarray, shape=(n_voids, n_bins)
#             Matrix of standard deviations.
#     """

#     if kind == 'diff':
#         op = operator.eq
#     elif kind == 'cum':
#         op = operator.ge # op(a,b) : a >= b

#     # Get the bins and digitize indexes.
#     bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)

#     average_velocity_matrix = []
#     std_average_matrix = []

#     # For each void we will take the tracers within a distance bin.
#     for v_, i_ in zip(v_projection, index):
#         # For each void, you are providing the unitary projected velocity
#         # vectors, that are going to be split using the function below by
#         # the indexes in index.
#         mean, std = _calculate_average_velocity_single_void(
#             projected_velocity=v_,
#             digitize_index=i_,
#             available_indexes=available_indexes,
#             logic_op=op
#         )

#         # Each element in mean is a mean value of velocities of elements
#         # that have the same bin index.
#         average_velocity_matrix.append(mean)
#         std_average_matrix.append(std)

#     # Build a 2D matrix, n_voids x n_bins
#     average_velocity_matrix = np.nan_to_num(
#         np.array(average_velocity_matrix), nan=0.0
#     )
#     # std Matrix of n_voids x n_bins
#     std_average_matrix = np.nan_to_num(np.array(std_average_matrix), nan=0.0)

#     return average_velocity_matrix , std_average_matrix, bins



def _calculate_average_velocity_single_void(
    projected_velocity, digitize_index, available_indexes, logic_op
):
    sum_ = []
    std_ = []
    n_tracers = []

    for i in available_indexes:
    
        indx_ = np.where(logic_op(i, digitize_index))[0]

        sum_.append(
            np.sum(projected_velocity[indx_])
        )
        std_.append(
            np.std(projected_velocity[indx_])
        )
        n_tracers.append(len(indx_))

    return sum_, n_tracers, std_


def _velocity_profile(*, v_projection, dist, bins, kind):

    if kind == 'diff':
        logic_op = operator.eq
    if kind == 'cum':
        logic_op = operator.ge # op(a,b) : a >= b

    # Get the bins and digitize indexes.
    bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)

    average_velocity_sum_matrix = []
    n_tracers_matrix = []
    std_matrix = []

    # For each void we will take the tracers within a distance bin.
    for v_, i_ in zip(v_projection, index):
        # For each void, you are providing the unitary projected velocity
        # vectors, that are going to be split using the function below by
        # the indexes in index.
        sum_, n_tracers, std_ = _calculate_average_velocity_single_void(
            projected_velocity=v_,
            digitize_index=i_,
            available_indexes=available_indexes,
            logic_op=logic_op
        )

        # Each element in mean is a mean value of velocities of elements
        # that have the same bin index.
        average_velocity_sum_matrix.append(sum_)
        n_tracers_matrix.append(n_tracers)
        std_matrix.append(std_)

    # Build a 2D matrix, n_voids x n_bins
    average_velocity_sum_matrix = np.nan_to_num(
        np.array(average_velocity_sum_matrix), nan=0.0
    )

    n_tracers_matrix = np.nan_to_num(np.array(n_tracers_matrix), nan=0.0)

    # std Matrix of n_voids x n_bins
    std_matrix = np.nan_to_num(
        np.array(std_matrix), nan=0.0
    )

    return average_velocity_sum_matrix , n_tracers_matrix, std_matrix, bins


@attrs.define
class VelocityProfile:
    radial_velocity_projections = attrs.field()
    dist = attrs.field()
    unit = attrs.field()

    # Plot accessor
    plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
        ),
    )


    def differential_profile(self, bins, n_batches=1, stacked=False):

        sum_ , n_, std_, bins = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind='diff'
            )

        if stacked:
            stacked_sum_ = np.sum(sum_, axis=0)
            stacked_n_ = np.sum(n_, axis=0)
            profile = np.nan_to_num(stacked_sum_/stacked_n_, nan=0)

            # Error asociated to the stacked profile:
            p_, cov = statistics.jackknife_velocity_profile(V=sum_, C=n_)
            # v_mean_jack, cov = statistics.matrix_block_jackknife(
            #     matrix=np.nan_to_num(sum_/n_, nan=0), n_batches=n_batches
            # )
            error = cov

        else:
            profile = np.nan_to_num(sum_/n_, nan=0)
            error = std_

        # Mids
        mids = (bins[1:] + bins[:-1]) / 2
        return profile, error, mids

    def cummulative_profile(self, bins, n_batches=1, stacked=False):

        sum_ , n_, std_, bins = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind='cum'
            )

        if stacked:
            stacked_sum_ = np.sum(sum_, axis=0)
            stacked_n_ = np.sum(n_, axis=0)
            profile = np.nan_to_num(stacked_sum_/stacked_n_, nan=0)

            # Error asociated to the stacked profile:
            p_, cov = statistics.jackknife_velocity_profile(V=sum_, C=n_)
            # v_mean_jack, cov = statistics.matrix_block_jackknife(
            #     matrix=np.nan_to_num(sum_/n_, nan=0), n_batches=n_batches
            # )
            error = cov


        else:
            profile = np.nan_to_num(sum_/n_)
            error = std_

        # Mids
        mids = (bins[1:] + bins[:-1]) / 2
        return profile, error, mids








# def _get_radial_unitary_vectors(dist, index, box, xyz_centers):
#     """
#     Parameters
#     ----------
#         dist : list
#             List of arrays of distances from tracers to void centers
#         index : list
#             List of arrays of indexes from tracers within a void
#         box : voidfindertk.box.Box
#             Box object
#         xyz_centers : numpy.ndarray, (n,3)
#             2D (x,y,z) positions of void centers
#     """
#     boxsize = box.size()
#     xyz_tracers = np.column_stack((box.arr_.x, box.arr_.y, box.arr_.z))
#     rho = [
#         (
#             (
#                 xyz_tracers[i_]
#                 - center
#                 - boxsize * np.round((xyz_tracers[i_] - center) / boxsize)
#             ).T
#             / d_
#         ).T
#         for d_, i_, center in zip(dist, index, xyz_centers)
#     ]
#     return rho




# def _jackknife_resampling(hist_matrix, n_batches):
#     """
#     Perform jackknife resampling over the histogram matrix.

#     Parameters
#     ----------
#     hist_matrix : np.ndarray of shape (n_voids, n_bins)
#         Histogram count matrix.
#     n_batches : int
#         Number of jackknife batches to use.

#     Returns
#     -------
#     x_jack : np.ndarray of shape (n_bins,)
#         Jackknife estimate of the mean profile.
#     cov : np.ndarray of shape (n_bins, n_bins)
#         Covariance matrix estimated via jackknife resampling.

#     Raises
#     ------
#     ValueError
#         If the number of batches is smaller than the number of bins.
#     """
#     # Total number of voids
#     n = hist_matrix.shape[0]
#     # Validator:
#     if n_batches < hist_matrix.shape[1]:
#         raise ValueError("n_batches should be > than number of bins")
#     # Fist split indexes
#     batches = np.array_split(hist_matrix, n_batches, axis=0)
#     batches = np.array(batches, dtype=object)

#     # Build new stochastic variable x_ : n_batches x n_bins
#     x_ = np.array(
#         [
#             np.sum(
#                 np.concatenate(np.delete(batches, i, axis=0), axis=0), axis=0
#             )
#             * (1 / (n - len(b)))
#             for i, b in enumerate(batches)
#         ]
#     )

#     # Mean value of the new stochastic variable
#     x_jack = np.mean(x_, axis=0)  # 1 x n_bins
#     # Lets calculate cov-matrix
#     cov = np.zeros((x_.shape[1], x_.shape[1]))
#     for i, xi in enumerate(x_):
#         ki = len(batches[i])
#         # Weights compatible with the leaving k out
#         weight = ki / ((n - ki) * n_batches)
#         diff = ((xi - x_jack).reshape(-1, 1)).astype(np.float64)
#         cov += weight * (diff @ diff.T)

#     # Just a warning about the cov matrix
#     rank = np.linalg.matrix_rank(cov)
#     shape = cov.shape[1]
#     if shape > rank:
#         warnings.warn(
#             f"Cov Matrix is singular! cause: rank is {rank} and \
#             shape is: {shape}"
#         )
#     return x_jack, cov



# def _calculate_average_velocity_single_void(
#     projected_velocity, digitize_index, available_indexes
# ):
#     mean = []
#     std = []
#     for i in available_indexes:
#         mean.append(
#             np.mean(projected_velocity[np.where(i == digitize_index)[0]])
#         )
#         std.append(
#             np.std(projected_velocity[np.where(i == digitize_index)[0]])
#         )
#     return mean, std


# def compute_velocity_profiles(
#     box, centers, max_rad, bins, n_batches, **kwargs
# ):

#     # Get bins
#     if isinstance(bins, int):
#         bins = np.linspace(0, max_rad, bins + 1)

#     dist, index = _find_tracers(
#         box=box, centers=centers, max_rad=max_rad, **kwargs
#     )
#     rho = _get_radial_unitary_vectors(
#         dist=dist, index=index, box=box, xyz_centers=centers, max_rad=max_rad
#     )
#     v_projection = _perform_radial_velocity_projection(
#         rho=rho, index=index, box=box
#     )

#     # Now we have to separate the tracers by radial distance bins
#     # This will digitize by row

#     index = [
#         np.digitize(d_, bins=bins) - 1 for d_ in dist
#     ]  # With this index starts from 0
#     available_indexes = np.arange(0, len(bins) - 1)

#     average_velocity_matrix = []
#     std_average_matrix = []
#     # For each void we will take the velocities, and their digitize index
#     for v_, i_ in zip(v_projection, index):
#         mean, std = _calculate_average_velocity_single_void(
#             projected_velocity=v_,
#             digitize_index=i_,
#             available_indexes=available_indexes,
#         )
#         average_velocity_matrix.append(mean)
#         std_average_matrix.append(std)
#     average_velocity_matrix = np.nan_to_num(
#         np.array(average_velocity_matrix), nan=0.0
#     )
#     std_average_matrix = np.nan_to_num(np.array(std_average_matrix), nan=0.0)
#     # Next the mean statistic is calculated using the average_velocity_matrix
#     # To perform this calculation we use jackknife
#     v_mean_jack, cov = _jackknife_resampling(
#         hist_matrix=average_velocity_matrix, n_batches=n_batches
#     )
#     mids = (bins[1:] + bins[:-1]) / 2

#     return VelocityProfile(
#         # Velocity profiles (Matrix) shape n_voids x n_bins
#         velocity_profiles=average_velocity_matrix,
#         # Error of velocities (Matrix) shape n_voids x n_bins
#         velocity_profiles_std=std_average_matrix,
#         # Covariance matrix of jackknife calculation (Matrix) n_bins x n_bins
#         cov=cov,
#         # Radius mid bins (array) shape 1 x n_bins
#         radius=mids * box.x.unit,
#     )


# @attrs.define
# class VelocityProfile:
#     # Velocity profiles (Matrix) shape n_voids x n_bi
#     velocity_profiles = attrs.field(default=False, converter=np.float64)
#     # Error of velocities (Matrix) shape n_voids x n_bins
#     velocity_profiles_std = attrs.field(default=False, converter=np.float64)
#     # Covariance matrix of jackknife calculation (Matrix) n_bins x n_bins
#     cov = attrs.field(default=None)
#     # Radius mid bins (array) shape 1 x n_bins
#     radius = attrs.field(default=None)
#     # Error value of mean velocity values, (array) shape 1 x n_bins
#     mean_error = attrs.field(init=False)
#     # Plot accessor
#     plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
#         init=False,
#         default=attrs.Factory(
#             lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
#         ),
#     )

#     # Calculate errors for profiles
#     def __attrs_post_init__(self):
#         std = self.velocity_profiles_std
#         cov = self.cov
#         # (1) Internal variance of each point (average over samples)
#         internal_var = np.mean(std**2, axis=0)  # shape (n_bins,)

#         # (2) Variance from the covariance matrix (diagonal)
#         external_var = np.diag(cov)  # shape (n_bins,)

#         # (3) Total variance ; self.velocity_profiles.shape[0] = n_voids
#         total_var = (
#             internal_var / self.velocity_profiles.shape[0] + external_var
#         )

#         # (4) Total standard deviation
#         total_std = np.sqrt(total_var)  # shape (n_bins,)
#         self.mean_error = total_std

#     def void_velocity_profile(self, n):
#         return self.velocity_profiles[n], self.velocity_profiles_std[n]

#     def mean_diff_velocity(self):
#         return np.mean(self.velocity_profiles, axis=0), self.mean_error

# def _stacked_velocity_profile(*, v_projection, dist, bins):
#     """Calculates cumulative velocity profile of voids.

#     Parameters
#     ----------
#         v_projection : list of n_voids
#             A list of radial unitary vectors for each tracer of a void.
#         dist : list of n_voids
#             List of distances from void center to each tracer.
#         bins : int, numpy.ndarray
#             Radial distance bins.

#     Returns
#     -------
#         average_arr : numpy.ndarray , shape=(1,n_bins)
#             Array where each i element of it holds the velocity mean of
#             all tracers located in bin i
#         std_arr : numpy.ndarray , shape=(1,n_bins)
#             Standard deviation.
#     """

#     # Concatenate all, like if it was a huge single void.
#     dist = np.concatenate(dist)
#     v_projection = np.vstack(v_projection)

#     # Get the bins and digitize indexes.
#     bins, index, available_indexes = _build_bins_and_digitize_index(bins, [dist])

#     average_arr, std_arr = _calculate_average_velocity_single_void(
#             projected_velocity=v_projection,
#             digitize_index=index,
#             available_indexes=available_indexes,
#         )

#     return average_arr, std_arr, bins