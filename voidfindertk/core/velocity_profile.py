import operator


import attrs

import numpy as np


from . import plot_acc
from ..utils import statistics, counters, counter_tools, coordinates



def interface(counts, box, radius, void_mean_velocity, remove_bulk):

    # Get unitary vectors:
    rho = counter_tools.get_unitary_xyz(xyz=counts.xyz, dist=counts.dist)

    #Perform radial velocity Projection
    velocity_ = _remove_bulk(remove_bulk=remove_bulk, counts=counts, void_mean_velocity=void_mean_velocity, box=box)

    v_projection = coordinates.dot_product_2d(arr1=rho, arr2=velocity_)

    return VelocityProfile(
        radial_velocity_projections=v_projection, dist=counts.dist, radius=radius
    )


def _digitize(bins, dist):

    digitize_index = []
    for b_, d_ in zip(bins, dist):
        min_ = np.min(b_)
        max_ = np.max(b_)
        mask = (d_ >= min_) & (d_ < max_)

        # Apply digitize only to in-range values
        bin_indices = np.full_like(d_, fill_value=-1, dtype=int)  # -1 means "out of range"
        bin_indices[mask] = np.digitize(d_[mask], b_) - 1  # subtract 1 to make it 0-based
        digitize_index.append(bin_indices)

    # digitize_index = [
    #     np.digitize(d_, bins=b_) - 1 for d_, b_ in zip(dist, bins)
    # ]  # With this index starts from 0
    available_indexes = np.arange(0, bins.shape[1])

    return digitize_index, available_indexes



def _get_tracers_velocity_per_bins(*, digitize_index, projected_velocity, available_indexes):


    velocities_per_bin = []
    for i in available_indexes:
        index_ = np.where(digitize_index == i)[0]
        if len(index_) != 0:
            velocities_per_bin.append(projected_velocity[index_])
        else:
            velocities_per_bin.append(0)
    return velocities_per_bin



def _calculate_average_velocity_single_void_per_bin(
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

        mean_.append(m_or_s(projected_velocity[indx_]))
        std_.append(np.std(projected_velocity[indx_]))
        n_values.append(len(indx_))

    return mean_, std_, n_values


def _velocity_profile(*, v_projection, dist, bins, kind, m_or_s):

    if kind == "diff":
        logic_op = operator.eq
    if kind == "cum":
        logic_op = operator.ge  # op(a,b) : a >= b

    # Get the bins and digitize indexes.
    # bins, index, available_indexes = _build_bins_and_digitize_index(bins, dist)
    index, available_indexes = _digitize(bins=bins, dist=dist)

    average_velocity_matrix = []
    std_matrix = []
    n_values_matrix = []

    # For each void we will take the tracers within a distance bin.
    for v_, i_ in zip(v_projection, index):
        # For each void, you are providing the unitary projected velocity
        # vectors, that are going to be split using the function below by
        # the indexes in index.
        mean_, std_, n_values = _calculate_average_velocity_single_void_per_bin(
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
        average_velocity_matrix, nan=0.0
    )

    # std Matrix of n_voids x n_bins
    std_matrix = np.nan_to_num(std_matrix, nan=0.0)

    return average_velocity_sum_matrix, std_matrix, np.array(n_values_matrix)


@attrs.define
class VelocityProfile:
    _radial_velocity_projections = attrs.field()
    _dist = attrs.field()
    _radius = attrs.field()

    @property
    def radial_velocity_projections(self):
        return self._radial_velocity_projections
    @property
    def dist(self):
        return self._dist
    @property
    def radius(self):
        return self._radius

    # Plot accessor
    plot: "plot_acc.VelocityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VelocityProfilePlotter(self), takes_self=True
        ),
    )

    def differential_profile(self, bins, range=[0,1]):

        if isinstance(bins, int):
            bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        mean_, std_, _ = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind="diff",
            m_or_s=np.mean
        )

        profile = np.nan_to_num(mean_, nan=0)
        error = std_

        # Mids
        mids = _mids(bins=bins) / self.radius[:, None]
        return profile, error, mids

    def cummulative_profile(self, bins, range=[0,1]):

        if isinstance(bins, int):
            bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        mean_, std_, _ = _velocity_profile(
            v_projection=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind="cum",
            m_or_s=np.mean
        )

        profile = np.nan_to_num(mean_)
        error = std_

        # Mids
        mids = _mids(bins=bins) / self.radius[:, None]
        return profile, error, mids
    
    def stacked_profile(self, bins, n_batches, kind="diff", range=[0,1]):
        
        if isinstance(bins, int):
            bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        v_matrix, cov, bins = _stacked_profile(
            radial_velocity_arr=self.radial_velocity_projections,
            dist=self.dist,
            bins=bins,
            kind=kind,
            n_batches=n_batches

        )
        mids = _mids(bins=bins) / self.radius[:, None]
        return v_matrix, cov, mids[0]
    
    def velocity_dispersion(self, bins):

        if isinstance(bins, int):
            bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        sigma, bins = _velocity_dispersion(
            bins=bins,
            dist=self.dist,
            projected_velocity=self.radial_velocity_projections
            )
        mids = _mids(bins=bins) / self.radius[:, None]
        return sigma, mids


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

    return v_arr.ravel(), np.sqrt(np.diag(cov)) / np.sum(n_matrix, axis=0), bins_


def _velocity_dispersion(*, bins, dist, projected_velocity):

    # Ensure dist, and projected_velocity is the stacked quantities
    dist = np.concatenate(dist)
    projected_velocity = np.concatenate(projected_velocity)

    bins_, index, available_indexes = _digitize(bins, [dist])


    v_per_bin = _get_tracers_velocity_per_bins(
        digitize_index=index[0],
        projected_velocity=projected_velocity,
        available_indexes=available_indexes
        )

    sigma = []
    for v_ in v_per_bin:
        sigma.append(_sigma(velocities_in_bin=v_))
    
    # Normalize all by last sigma value For that you have to look far enough

    return sigma/sigma[-1], bins_

def _sigma(velocities_in_bin):
    v_ = velocities_in_bin
    v_mean = np.mean(v_)
    delta_v = (v_ - v_mean)**2
    return np.sqrt(np.mean(delta_v))



def _build_bins(range:tuple, n_bins:int, radius):
    range = _range(range=range, radius=radius)
    bins = _bins(range=range, bins=n_bins)
    return bins

def _bins(*, range, bins):
    bins_ = []
    for r in range:
        bins_.append(np.linspace(r[0], r[1], num=bins + 1)) # Numpy standard
    return np.array(bins_)


def _range(*, range, radius):
    if range is not None:
        min_ = range[0] * radius
        max_ = range[1] * radius
        range = np.column_stack((min_, max_))
    else:
        range = len(radius) * [None]
    return range

def _mids(*, bins:np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2
    
def _remove_bulk(remove_bulk:bool, counts, void_mean_velocity, box):
    if remove_bulk:
        # Here we perform v_tracers - v_mean_void
        velocity_ = counter_tools.remove_bulk(
            arr=box.v_xyz_, index=counts.index, mean=void_mean_velocity
            )
    else:
        velocity_ = counter_tools.get_property_by_index(
            arr=box.v_xyz_, index=counts.index
            )
    return velocity_
