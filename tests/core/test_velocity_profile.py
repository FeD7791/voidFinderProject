import numpy as np

import pytest

from voidfindertk.core.voids.accessors import velocity_profile


def test_velocity_dispersion_plot(generic_void_builder):
    voids = generic_void_builder(rad=30)
    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
        remove_bulk=False,
    )
    vvp.plot.velocity_dispersion(bins=20)


def test_velocity_dispersion(generic_void_builder):
    voids = generic_void_builder(rad=30)
    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
        remove_bulk=False,
    )
    sigma, mids = vvp.velocity_dispersion(bins=20)

    assert len(sigma) == 20


@pytest.mark.parametrize("bins", [20, np.arange(0, 40, 2)])
@pytest.mark.parametrize("remove_bulk", [True, False])
# @pytest.mark.parametrize("weights", [False, np.ones(25)])
def test_velocity_interface(generic_void_builder, bins, remove_bulk):
    voids = generic_void_builder(rad=30)

    n_voids = len(voids.centers)

    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
        remove_bulk=remove_bulk,
    )

    profile_c, error_c, mids_c = vvp.cummulative_profile(bins=bins)
    profile_p, error_p, mids_p = vvp.differential_profile(bins=bins)

    assert profile_c.shape == (n_voids, len(mids_c))
    assert profile_p.shape == (n_voids, len(mids_p))
    assert profile_c.shape == error_c.shape
    assert profile_p.shape == error_p.shape


def test_stacked_velocity_profile(generic_void_builder):
    voids = generic_void_builder(rad=30)

    bins = 20

    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
    )

    v_matrix, cov, mids = vvp.stacked_profile(bins=bins, n_batches=5)

    assert v_matrix.shape == (1, bins)


@pytest.mark.parametrize("bins", [20, np.arange(0, 40, 2)])
def test_velocity_profile_plots(generic_void_builder, bins):
    voids = generic_void_builder(rad=30)
    vvp = velocity_profile.velocity_interface(
        box=voids.box,
        centers=voids.centers,
        max_rad=40,
        weights=np.ones(len(voids.centers)),
    )
    vvp.plot.cummulative_profile(bins=bins, n_batches=2)
    vvp.plot.differential_profile(bins=bins, n_batches=2)
