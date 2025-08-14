import operator


import attrs

import numpy as np


from . import plot_acc
from ..utils import statistics, counters, counter_tools, coordinates



def interface(counts, v_xyz, radius, range):
    v_mean = _mean_velocity(v_xyz=v_xyz, dist=counts.dist, range=range, radius=radius, index=counts.index)

    counts.velocity = [v_xyz[id] for id in counts.index]

    return VelocityProfile(counts=counts, radius=radius, v_mean=v_mean)


def _mean_velocity(v_xyz, dist, range, radius, index):
    range_ = np.array([[range[0]*rv, range[1]*rv] for rv in radius])
    v_mean = [np.mean(v_xyz[idx][np.where((d_>ran[0])&(d_<= ran[1]))[0]], axis=0) for d_,ran, idx in zip(dist, range_, index)]
    return np.array(v_mean)

@attrs.define
class VelocityProfile:
    _counts = attrs.field()
    _radius = attrs.field()
    _v_mean = attrs.field()

    @property
    def counts(self):
        return self._counts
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

        # if isinstance(bins, int):
        #     bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        profile_, mids_, n_tracers_, std_ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            )


        n_tracers_[n_tracers_ == 0 ] = 1 # Avoid dividing by 0

        return mids_/self._radius[:, None], profile_/n_tracers_, std_

    def cummulative_profile(self, bins, range=[0,1]):

        # if isinstance(bins, int):
        #     bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        profile_, mids_, n_tracers_, _ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            ) # TODO : SOLVE THE APPROPIATE WAY TO PROVIDE ERROR HERE
        
        profile_ = np.cumsum(profile_, axis=1)

        n_tracers_ = np.cumsum(n_tracers_, axis=1)
        n_tracers_[n_tracers_==0] = 1

        return mids_/self._radius[:, None], profile_/n_tracers_
    
    def stacked_profile(self, bins, n_batches, range=[0,1]):
        
        # if isinstance(bins, int):
        #     bins = _build_bins(range=range, n_bins=bins, radius=self._radius)

        profile_, mids_, n_tracers_, _ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            )
        
        n_  = n_tracers_
        n_[n_==0] =1

        cov = statistics.simple_1d_jackknife(
            matrix=profile_ / n_,
            n_batches=n_batches,
            estimator=np.mean
            )


        profile_ = np.sum(profile_, axis=0)
        n_tracers_ = np.sum(n_tracers_, axis=0)
        n_tracers_[n_tracers_==0]=1


        return (mids_/self._radius[:, None])[0], profile_/n_tracers_, cov
    
    def velocity_dispersion(self, bins, range=[0,1]):

        sigma, bins = _velocity_dispersion(
            counts=self.counts,
            bins_=bins,
            v_mean=self._v_mean,
            range=range,
            r_v=self._radius
            )
        mids = _mids(bins=bins) / self._radius[:, None]

        return sigma, mids

def _mids(*, bins:np.ndarray):
    if len(bins.shape) == 2:
        return (bins[:, 1:] + bins[:, :-1]) / 2
    if len(bins.shape) == 1:
        return (bins[1:] + bins[:-1]) / 2




def _velocity_profile(counts, v_mean, bins_, r_v, range):

    dist = counts.dist

    xyz = [counts.xyz[id] /dist[id][:, None] for id in np.arange(len(dist))]
    vel = [counts.velocity[id] -  v_mean[id] for id in np.arange(len(dist))]

    bins = np.array(
        [
        np.histogram(d_, bins=bins_,
        range=[range[0]*r_ , range[1]*r_])[1] for d_, r_ in zip(dist, r_v)]
        )



    rho_vel = [np.einsum("ij,ij->i", v_, r_) for v_,r_ in zip(vel, xyz)]

    digi_idx = [np.digitize(d_, b_) - 1 for d_,b_ in zip(dist, bins)]

    available_indexes = np.arange(bins.shape[1] - 1)
    profile_sum = []
    n_tracers = []
    std = []
    for v_, id_ in zip(rho_vel, digi_idx):
        n_tracers.append(np.bincount(id_[id_ <= available_indexes[-1]]))
        profile_sum.append([np.sum(v_[id_==id]) for id in available_indexes])
        std.append([np.std(v_[id_==id]) for id in available_indexes])


    mids = np.array((bins[:,1:] + bins[:, :-1])/2)

    profile_sum = np.array(profile_sum)
    n_tracers = np.array(n_tracers)

    return np.nan_to_num(profile_sum, nan=0), mids, n_tracers, std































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
    available_indexes = np.arange(0, bins.shape[1] -1)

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


def _velocity_dispersion(*, bins_, counts, v_mean, r_v, range):


    dist = counts.dist

    xyz = [counts.xyz[id] /dist[id][:, None] for id in np.arange(len(dist))]
    vel = [counts.velocity[id] -  v_mean[id] for id in np.arange(len(dist))]

    bins = np.array(
        [
        np.histogram(d_, bins=bins_,
        range=[range[0]*r_ , range[1]*r_])[1] for d_, r_ in zip(dist, r_v)]
        )



    rho_vel = [np.einsum("ij,ij->i", v_, r_) for v_,r_ in zip(vel, xyz)]

    # Ensure dist, and projected_velocity is the stacked quantities
    dist = np.concatenate(dist)
    projected_velocity = np.concatenate(rho_vel)

    index, available_indexes = _digitize(bins, [dist])


    v_per_bin = _get_tracers_velocity_per_bins(
        digitize_index=index[0],
        projected_velocity=projected_velocity,
        available_indexes=available_indexes
        )

    sigma = []
    for v_ in v_per_bin:
        sigma.append(np.std(v_))
    
    # Normalize all by last sigma value For that you have to look far enough

    return sigma/sigma[-1], bins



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


