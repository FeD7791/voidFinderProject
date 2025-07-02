import numpy as np


from voidfindertk.core import density_profile


def test_plot_cov_matrix(generic_void_builder):
    # Inputs
    max_rad = 80
    bins0 = 50
    void = generic_void_builder(rad=30)
    vdp = density_profile.VoidsDensityProfile.from_normalized_distance_counts(
        box=void.box,
        bins=bins0,
        centers=void.centers,
        max_rad=max_rad,
        weights=np.ones(len(void.centers)),
        n_batches=5,
    )
    vdp.plot.cov()


def test_vol_norm(generic_void_builder):
    # Inputs
    max_rad = 80
    bins0 = 50
    void = generic_void_builder(rad=30)
    vdp = density_profile.VoidsDensityProfile.from_normalized_distance_counts(
        box=void.box,
        bins=bins0,
        centers=void.centers,
        max_rad=max_rad,
        weights=np.ones(len(void.centers)),
        n_batches=5,
    )

    assert np.all(vdp.vol_norm == np.ones(len(void.centers)))


def test_density_profile(generic_void_builder):

    # Inputs
    max_rad = 80
    bins0 = 50
    bins1 = np.linspace(0, max_rad, 50)
    len_bin1_edges = len(bins1) - 1
    void = generic_void_builder(rad=30)
    vdp = density_profile.VoidsDensityProfile.from_normalized_distance_counts(
        box=void.box,
        bins=bins0,
        centers=void.centers,
        max_rad=max_rad,
        weights=np.ones(len(void.centers)),
        n_batches=5,
    )

    vdp1 = density_profile.VoidsDensityProfile.from_normalized_distance_counts(
        box=void.box,
        bins=bins1,
        centers=void.centers,
        max_rad=max_rad,
        weights=np.ones(len(void.centers)),
        n_batches=5,
    )

    assert vdp.single_.diff.shape == (len(void.centers), bins0)
    assert vdp.single_.cum.shape == (len(void.centers), bins0)
    assert vdp.stacked_.diff.shape == (bins0,)
    assert vdp.stacked_.cum.shape == (bins0,)
    assert vdp.unit == f"{void.box.x.unit}"

    assert vdp1.single_.diff.shape == (len(void.centers), len_bin1_edges)
    assert vdp1.single_.cum.shape == (len(void.centers), len_bin1_edges)
    assert vdp1.stacked_.diff.shape == (len_bin1_edges,)
    assert vdp1.stacked_.cum.shape == (len_bin1_edges,)
    assert vdp1.unit == f"{void.box.x.unit}"

    # Test covariances
    assert vdp.single_.cov_diff.shape == (bins0, bins0)
    assert vdp.single_.cov_cum.shape == (bins0, bins0)
    assert vdp.stacked_.std_diff.shape == (bins0,)
    assert vdp.stacked_.std_cum.shape == (bins0,)

    assert vdp.single_.cov_diff.shape == (
        len_bin1_edges + 1,
        len_bin1_edges + 1,
    )
    assert vdp.single_.cov_cum.shape == (
        len_bin1_edges + 1,
        len_bin1_edges + 1,
    )
    assert vdp.stacked_.std_diff.shape == (len_bin1_edges + 1,)
    assert vdp.stacked_.std_cum.shape == (len_bin1_edges + 1,)


def test_void_interface(generic_void_builder):
    void = generic_void_builder(rad=30)
    # parameters
    max_rad = 40
    bins = 10
    n_batches = 12
    profile = void.void_density_profile(
        max_rad=max_rad,
        bins=bins,
        n_batches=n_batches,
        normalize=True,
        N_cells=32,
    )  # <-- a grispy kwargs

    assert profile.max_rad == max_rad
    assert profile.n_batches == n_batches

    assert profile.single_.diff.shape == (len(void.centers), bins)
    assert profile.single_.cum.shape == (len(void.centers), bins)
    assert profile.stacked_.diff.shape == (bins,)
    assert profile.stacked_.cum.shape == (bins,)


def test_setters(generic_void_builder):
    void = generic_void_builder(rad=30)
    # Inputs
    max_rad = 80
    bins = 50
    void = generic_void_builder(rad=30)
    vdp = density_profile.VoidsDensityProfile.from_normalized_distance_counts(
        box=void.box,
        bins=bins,
        centers=void.centers,
        max_rad=max_rad,
        weights=np.ones(len(void.centers)),
        n_batches=5,
    )
    # Bins
    assert np.all(
        vdp.bins
        == density_profile._compute_bin_edges(bins=bins, max_rad=max_rad)
    )

    vdp.bins = np.linspace(0, max_rad, 40)
    assert np.all(vdp.bins == np.linspace(0, max_rad, 40))

    vdp.bins = 30
    assert np.all(
        vdp.bins
        == density_profile._compute_bin_edges(bins=30, max_rad=max_rad)
    )

    # Batches
    assert vdp.n_batches == 5
    vdp.n_batches = 10
    assert vdp.n_batches == 10

    # Ensure new changes are impacting in the profiles
    assert vdp.single_.diff.shape[1] == len(vdp.bins) - 1
    assert vdp.stacked_.diff.shape[0] == len(vdp.bins) - 1


def test_plot_elements(generic_void_builder):
    void = generic_void_builder(rad=30)
    # parameters
    max_rad = 40
    bins = 10
    n_batches = 12
    profile = void.void_density_profile(
        max_rad=max_rad,
        bins=bins,
        n_batches=n_batches,
        normalize=True,
        N_cells=32,
    )  # <-- a grispy kwargs
    profile.plot.profiles_single(n=0, ax=None)
    profile.plot.profiles_stacked(ax=None)


def test_covariance_matrix(generic_void_builder):
    void = generic_void_builder(rad=30)
    # parameters
    max_rad = 40
    bins = 10
    n_batches = 12
    profile = void.void_density_profile(
        max_rad=max_rad,
        bins=bins,
        n_batches=n_batches,
        normalize=True,
        N_cells=32,
    )  # <-- a grispy kwargs

    assert profile.single_.cov_diff.shape == (bins, bins)
    assert profile.single_.cov_cum.shape == (bins, bins)
