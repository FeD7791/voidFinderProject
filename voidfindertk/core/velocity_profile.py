import operator


import attrs

import numpy as np


from . import plot_acc
from ..utils import statistics, counters, counter_tools, coordinates


def velocity_interface(box, centers, max_rad, weights, remove_bulk, **grispy_kwargs):
    # Assume that if weights are provided, then you are normalizing by void
    # radius. In that case max_rad should be the units in void radius up to
    # the tracers are going to be searched for.
    if weights is not None:
        max_rad = max_rad * np.max(weights)

    v_projection, dist, unit = _interface(
        box=box,
        centers=centers,
        max_rad=max_rad,
        weights=weights,
        remove_bulk=remove_bulk,
        **grispy_kwargs
    )
    return VelocityProfile(
        radial_velocity_projections=v_projection, dist=dist, unit=unit
    )



def _interface(box, centers, max_rad, weights, remove_bulk, **grispy_kwargs):


    counter_ = counters.GrispyBubbleCounter(
        tracers = box,
        centers = centers
    )

    # This will get counts with
    # 1. Periodicity (min image conv)
    # 2. xyz = (x,y,z) - (x_c, y_c, z_c)
    # counts has: counts.xyz, counts.dist, counts.index
    counts = counter_.perform_counts(
        max_rad=max_rad, min_image_conv=True, radial=True, **grispy_kwargs
        )

    # Get unitary vectors:
    rho = counter_tools.get_unitary_xyz(xyz=counts.xyz, dist=counts.dist)

    if remove_bulk:
        velocity_ = counter_tools.remove_bulk(
            arr=box.v_xyz_, index=counts.index
            )
    else:
        velocity_ = counter_tools.get_property_by_index(
            arr=box.v_xyz_, index=counts.index
            )

    #Perform radial velocity Projection
    v_projection = coordinates.dot_product_2d(arr1=rho, arr2=velocity_)

    if weights is not None:
        dist = [d_ / w_ for d_, w_ in zip(counts.dist, weights)]
        unit = r"$r_{v}$"
    else:
        dist = counts.dist
        unit = rf"{box.x.unit} $h^{-1}$"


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


def _error_interface(v_projection, bins, dist, kind, n_batches):
    """Interface used to calculate Jackknife errors."""

    if kind == "diff":
        logic_op = operator.eq
    if kind == "cum":
        logic_op = operator.ge  # op(a,b) : a >= b

    bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)
    average_velocity_matrix = []
    n_items_per_bin = []

    # For each void we will take the tracers within a distance bin.
    for v_, i_ in zip(v_projection, index):
        # For each void, you are providing the unitary projected velocity
        # vectors, that are going to be split using the function below by
        # the indexes in index.
        sum_, std_, n_values_ = _calculate_average_velocity_single_void(
            projected_velocity=v_,
            digitize_index=i_,
            available_indexes=available_indexes,
            logic_op=logic_op,
            m_or_s=np.sum
        )

        # Each element in mean is a mean value of velocities of elements
        # that have the same bin index.
        average_velocity_matrix.append(sum_)
        n_items_per_bin.append(n_values_)

    stacked_n_items = np.sum(n_items_per_bin, axis=0) # shape: (n_bins,)


    # list to array:, n_voids x n_bins
    average_velocity_sum_matrix = np.nan_to_num(
        np.array(average_velocity_matrix), nan=0.0
    )

    cov = statistics.jackknife_1d(
        matrix=average_velocity_sum_matrix,
        n_batches=n_batches,
        estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
        )

    return cov , stacked_n_items



def _calculate_average_velocity_single_void(
    projected_velocity, digitize_index, available_indexes, logic_op, m_or_s
):
    # m_or_s is np.mean or np.sum
    mean_ = []
    std_ = []
    n_values = []

    for i in available_indexes:
        # Retrieve, all the values whose distance is:
        # a) [b_i, b_i+1]
        # b) [0, b_i+1]
        # Depending on logic_op which has two options: == or <=
        indx_ = np.where(logic_op(i, digitize_index))[0]

        # if len(indx_) != 0:

        mean_.append(m_or_s(projected_velocity[indx_]))
        std_.append(np.std(projected_velocity[indx_]))
        n_values.append(len(indx_))

        # else:
        #     mean_.append(0)
        #     std_.append(0)
        #     n_values.append(0)

    return mean_, std_, n_values


def _velocity_profile(*, v_projection, dist, bins, kind, m_or_s):

    if kind == "diff":
        logic_op = operator.eq
    if kind == "cum":
        logic_op = operator.ge  # op(a,b) : a >= b

    # Get the bins and digitize indexes.
    bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)

    average_velocity_matrix = []
    std_matrix = []
    n_values_matrix = []

    # For each void we will take the tracers within a distance bin.
    for v_, i_ in zip(v_projection, index):
        # For each void, you are providing the unitary projected velocity
        # vectors, that are going to be split using the function below by
        # the indexes in index.
        mean_, std_, n_values = _calculate_average_velocity_single_void(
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
        n_values_matrix.append(n_values)

    # list to array:, n_voids x n_bins
    average_velocity_sum_matrix = np.nan_to_num(
        np.array(average_velocity_matrix), nan=0.0
    )

    # std Matrix of n_voids x n_bins
    std_matrix = np.nan_to_num(np.array(std_matrix), nan=0.0)

    return average_velocity_sum_matrix, std_matrix, bins, n_values_matrix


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

    v_arr, _, bins_ , _= _velocity_profile(
        v_projection=[v_r],
        dist=[distances_],
        bins=bins,
        kind=kind,
        m_or_s=np.mean)
    
    # Covariance calculation
    # TODO : Fijarse porque las covarianzas dan tan altas.
    v_matrix_sum, _, _ , n_matrix = _velocity_profile(
        v_projection=vr,
        dist=dist,
        bins=bins_,
        kind=kind,
        m_or_s=np.sum)
    

    cov = statistics.jackknife_1d(
        matrix=v_matrix_sum,
        n_batches=n_batches,
        estimator=statistics.estimator_wrapper(estimator=np.mean, axis=0)
        )

    import ipdb; ipdb.set_trace()
    return v_arr.ravel(), np.sqrt(np.diag(cov)) / np.sum(n_matrix, axis=0), bins_




