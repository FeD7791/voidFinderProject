import numpy as np

from voidfindertk.core import density_profile

def test_compute_density_profiles(generic_void_builder):

    n_bins = 9
    void = generic_void_builder(rad=30)

    density_ = density_profile.compute_density_profiles(
        box=void.box,
        max_rad=100,
        centers=void.centers_,
        weights=np.ones(len(void.centers_)),
        bins=n_bins,
        n_batches=len(void.centers_),
        profile_type="cumulative",
        )

    assert density_.density.shape == (len(n_bins, n_bins))

def test_compute_density_profiles_void_interface(generic_void_builder):

    n_bins = 9
    void = generic_void_builder(rad=30)
    density_ = void.void_density_profile(
        max_rad=100,
        normalize=False,
        bins=n_bins,
        profile_type="cumulative",
        n_batches=len(void.centers_),
        )
    import ipdb; ipdb.set_trace()
    assert density_.cov.shape == (len(n_bins, n_bins))
    assert density_.density.shape == (len(void.center, n_bins))
