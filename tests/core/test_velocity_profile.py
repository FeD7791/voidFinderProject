import numpy as np

import pytest

from voidfindertk.core import velocity_profile


@pytest.mark.parametrize("bins", [20, np.arange(0, 40, 2)])
@pytest.mark.parametrize("stacked", [True, False])
def test_velocity_interface(generic_void_builder, stacked, bins):
    voids = generic_void_builder(rad=30)

    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
    )

    vvp.cummulative_profile(bins=bins, n_batches=1, stacked=stacked)
    vvp.differential_profile(bins=bins, n_batches=1, stacked=stacked)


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
