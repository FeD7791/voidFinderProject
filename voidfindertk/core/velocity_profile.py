from types import SimpleNamespace


import attrs

import numpy as np


from . import plot_acc
from ..utils import statistics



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

        profile_, mids_, bins_, n_tracers_, std_ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            )


        n_tracers_[n_tracers_ == 0 ] = 1 # Avoid dividing by 0

        return SimpleNamespace(
            mids = mids_/self._radius[:, None],
            profile = profile_/n_tracers_,
            bins = bins_,
            std = std_
        )

    def cummulative_profile(self, bins, range=[0,1]):



        profile_, mids_, bins_, n_tracers_, _ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            ) # TODO : SOLVE THE APPROPIATE WAY TO PROVIDE ERROR HERE
        
        profile_ = np.cumsum(profile_, axis=1)

        n_tracers_ = np.cumsum(n_tracers_, axis=1)
        n_tracers_[n_tracers_==0] = 1

        return SimpleNamespace(
            mids = mids_/self._radius[:, None],
            profile = profile_/n_tracers_,
            bins = bins_
        )

    
    def stacked_profile(self, bins, n_batches, range=[0,1]):
        


        profile_, mids_, _, n_tracers_, _ = _velocity_profile(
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

        return SimpleNamespace(
            mids = (mids_/self._radius[:, None])[0],
            profile = profile_/n_tracers_,
            cov = cov
        )
    
    def velocity_dispersion(self, bins, range=[0,1]):

        profile_, mids_, _, n_tracers_, _ = _velocity_profile(
            counts=self._counts,
            v_mean=self._v_mean,
            bins_=bins,
            r_v=self._radius,
            range=range
            )
        n_  = n_tracers_
        n_[n_==0] =1

        return SimpleNamespace(
            mids = (mids_/self._radius[:, None])[0],
            disp = np.std(profile_, axis=0),
        )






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

    return np.nan_to_num(profile_sum, nan=0), mids, bins, n_tracers, std




