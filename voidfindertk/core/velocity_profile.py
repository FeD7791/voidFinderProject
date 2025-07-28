import operator


import attrs

import numpy as np


from . import plot_acc
from ..utils import box_to_grid, periodicity, statistics, counters, counter_tools


def velocity_interface(box, centers, max_rad, weights, **grispy_kwargs):
    # Assume that if weights are provided, then you are normalizing by void
    # radius. In that case max_rad should be the units in void radius up to
    # the tracers are going to be searched for.
    if len(set(weights)) != 1:
        max_rad = max_rad * np.max(weights)

    v_projection, dist, unit = _interface(
        box, centers, max_rad, weights, **grispy_kwargs
    )
    return VelocityProfile(
        radial_velocity_projections=v_projection, dist=dist, unit=unit
    )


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
        np.einsum("ij,ij->i", v_xyz[i_], r_) for r_, i_ in zip(rho, index)
    ]
    return dot_product


def _get_radial_unitary_vectors(dist, index, box, xyz_centers):

    boxsize = box.size()
    xyz_tracers = box.xyz_

    rho = []
    for index_, dist_, center in zip(index, dist, xyz_centers):

        cluster_tracers = periodicity.min_image_convention(
            arr=xyz_tracers[index_], box_length=boxsize, ref=center
        )

        # dfov = distance_from_origin_vector.
        distance_from_origin_vector = cluster_tracers - center
        # Make each vector of the distribution unitary.
        unitary_dfov = distance_from_origin_vector / dist_[:, np.newaxis]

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

    if len(set(weights)) == 1:
        unit = rf"{box.x.unit} $h^{-1}$"
    else:
        unit = r"$r_{v}$"

    counter_ = counters.GrispyBubbleCounter(
        tracers = box,
        centers = centers
    )

    # This will get counts with
    # 1. Periodicity (min image conv)
    # 2. xyz = (x,y,z) - (x_c, y_c, z_c)
    # counts has: counts.xyz, counts.dist, counts.index
    counts = counter_.get_counts(max_rad=max_rad, min_imag_conv=True, radial=True)

    # Get unitary vectors:
    rho = counter_tools.get_unitary_xyz(xyz=counts.xyz, dist=counts.dist)


    v_projection = _perform_radial_velocity_projection(
        rho=rho, index=index, box=box
    )

    # Weight distances
    dist = [d_ / w_ for d_, w_ in zip(dist, weights)]

    # You must return the dist also, because the binning will be in dist
    return v_projection, dist, unit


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


def _calculate_average_velocity_single_void(
    projected_velocity, digitize_index, available_indexes, logic_op, m_or_s
):
    # m_or_s is np.mean or np.sum
    mean_ = []
    std_ = []

    for i in available_indexes:
        # Retrieve, all the values whose distance is:
        # a) [b_i, b_i+1]
        # b) [0, b_i+1]
        # Depending on logic_op which has two options: == or <=
        indx_ = np.where(logic_op(i, digitize_index))[0]

        mean_.append(m_or_s(projected_velocity[indx_]))
        std_.append(np.std(projected_velocity[indx_]))

    return mean_,std_


def _velocity_profile(*, v_projection, dist, bins, kind, m_or_s):

    if kind == "diff":
        logic_op = operator.eq
    if kind == "cum":
        logic_op = operator.ge  # op(a,b) : a >= b

    # Get the bins and digitize indexes.
    bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)

    average_velocity_matrix = []
    std_matrix = []

    # For each void we will take the tracers within a distance bin.
    for v_, i_ in zip(v_projection, index):
        # For each void, you are providing the unitary projected velocity
        # vectors, that are going to be split using the function below by
        # the indexes in index.
        mean_, std_ = _calculate_average_velocity_single_void(
            projected_velocity=v_,
            digitize_index=i_,
            available_indexes=available_indexes,
            logic_op=logic_op,
            m_or_s=m_or_s
        )

        # Each element in mean is a mean value of velocities of elements
        # that have the same bin index.
        average_velocity_matrix.append(mean_)
        std_matrix.append(std_)

    # list to array:, n_voids x n_bins
    average_velocity_sum_matrix = np.nan_to_num(
        np.array(average_velocity_matrix), nan=0.0
    )

    # std Matrix of n_voids x n_bins
    std_matrix = np.nan_to_num(np.array(std_matrix), nan=0.0)

    return average_velocity_sum_matrix, std_matrix, bins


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

    def differential_profile(self, bins):

        mean_, std_, bins = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind="diff",
            m_or_s=np.mean
        )

        profile = np.nan_to_num(mean_, nan=0)
        error = std_

        # Mids
        mids = (bins[1:] + bins[:-1]) / 2
        return profile, error, mids

    def cummulative_profile(self, bins):

        mean_, std_, bins = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind="cum",
            m_or_s=np.mean
        )

        profile = np.nan_to_num(mean_)
        error = std_

        # Mids
        mids = (bins[1:] + bins[:-1]) / 2
        return profile, error, mids
    
    def stacked_profile(self, bins, n_batches, kind="diff"):
        v_matrix, cov, bins = _stacked_profile(
            radial_velocity_arr=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind=kind,
            n_batches=n_batches

        )
        mids = (bins[1:] + bins[:-1]) / 2
        return v_matrix, cov, mids


def _stacked_profile(*, radial_velocity_arr, dist, bins, kind, n_batches):
    """Calculates the stacked profile of radial velocities.

    Parameters
    ----------
        radial_velocity_arr : list
            List of radial velocities arrays, shape=(n,)
        dist : list
            List of arrays of distances to void centers, shape=(n,)
        bins : int, array
            Bins for digitize.
    """
    vr = radial_velocity_arr # Used for covariance


    v_r = np.concatenate(vr)
    distances_ = np.concatenate(dist)


    v_arr, _, bins_ = _velocity_profile(
        v_projection=[v_r],
        dist=[distances_],
        bins=bins,
        kind=kind,
        m_or_s=np.mean)
    
    # Covariance calculation
    # TODO : Fijarse porque las covarianzas dan tan altas.
    v_matrix_sum, _, _ = _velocity_profile(
        v_projection=vr,
        dist=dist,
        bins=bins_,
        kind=kind,
        m_or_s=np.mean)
    
    cov = statistics.jackknife_1d(
        matrix=v_matrix_sum,
        n_batches=n_batches,
        estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
        )


    return v_arr.ravel(), cov, bins_




