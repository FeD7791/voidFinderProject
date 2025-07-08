import numpy as np

from voidfindertk.core import velocity_profile


def test_compute_velocity_profiles(generic_void_builder):
    void = generic_void_builder(rad=30)
    velocity_ = velocity_profile.compute_velocity_profiles(
        box=void.box,
        max_rad=40,
        centers=void.centers_,
        bins=9,
        n_batches=len(void.centers_),
    )
    velocity_.plot.mean_diff_velocity()
    velocity_.plot.void_velocity_profile(n=1)


def test_velocity_profile_from_void(generic_void_builder):
    void = generic_void_builder(rad=30)
    velocity_ = velocity_profile.compute_velocity_profiles(
        box=void.box,
        max_rad=40,
        centers=void.centers_,
        bins=9,
        n_batches=len(void.centers_),
    )
    velocity_2 = void.void_velocity_profile(
        max_rad=40, n_batches=len(void.centers_), bins=9
    )
    assert np.all(velocity_.velocity_profiles == velocity_2.velocity_profiles)
    assert np.all(
        velocity_.velocity_profiles_std == velocity_2.velocity_profiles_std
    )
    assert np.all(velocity_.radius == velocity_2.radius)
    assert np.all(velocity_.cov == velocity_2.cov)
    assert np.all(velocity_.mean_error == velocity_2.mean_error)
