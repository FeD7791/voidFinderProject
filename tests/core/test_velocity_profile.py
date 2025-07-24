import numpy as np

import pytest

from voidfindertk.core import velocity_profile


@pytest.mark.parametrize("bins", [20, np.arange(0, 40, 2)])
def test_velocity_interface(generic_void_builder, bins):
    voids = generic_void_builder(rad=30)

    n_voids = len(voids.centers)

    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
    )

    profile_c, error_c, mids_c = vvp.cummulative_profile(bins=bins)
    profile_p, error_p, mids_p = vvp.differential_profile(bins=bins)


    assert profile_c.shape == (n_voids, len(mids_c))
    assert profile_p.shape == (n_voids, len(mids_p))
    assert profile_c.shape == error_c.shape
    assert profile_p.shape == error_p.shape



@pytest.mark.parametrize("bins", [20, np.arange(0, 40, 2)])
@pytest.mark.parametrize("stacked", [True, False])
def test_velocity_profile_plots(generic_void_builder, stacked, bins):
    voids = generic_void_builder(rad=30)
    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
    )
    vvp.plot.cummulative_profile(bins=bins, n_batches=2)
    vvp.plot.differential_profile(bins=bins, n_batches=2)
