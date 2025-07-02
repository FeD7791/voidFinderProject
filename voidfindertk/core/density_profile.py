from types import SimpleNamespace

import attrs

import numpy as np

from . import plot_acc
from ..utils import box_to_grid


@attrs.define(repr=False)
class VoidsDensityProfile:
    """
    Class to compute and store the differential and cumulative density profiles
    of cosmic voids based on normalized tracer distances.

    This class supports both per-void and stacked profiles, along with their
    covariance matrices computed via jackknife resampling. Profiles are
    automatically updated when binning or batch parameters are modified.

    Parameters
    ----------
    counts : list of ndarray
        A list of length `n_voids`, where each element is a 1D array of
        normalized tracer distances from a void center.
    mean_density : float
        Mean tracer number density in the simulation box, used for profile
        normalization.
    max_rad : float
        Maximum physical search radius used to extract tracer distances.
    n_voids : int
        Number of voids used in the profile.
    unit : str
        String describing the unit of the radial coordinate (e.g., `"Mpc/h"`
        or `"r_v"`).
    vol_norm : array_like
        A list or array of volume normalization factors, one per void.
    bins : int or array_like
        Bin specification: number of uniform bins or array of bin edges.
    n_batches : int
        Number of jackknife batches to use for uncertainty estimation.

    Attributes
    ----------
    stacked_ : types.SimpleNamespace
        Contains the stacked profile quantities:
        - `diff`: Stacked differential density profile (shape: `(n_bins,)`)
        - `cum`: Stacked cumulative density profile (shape: `(n_bins,)`)
        - `std_diff`: Standard deviation of the differential profile from
        covariance.
        - `std_cum`: Standard deviation of the cumulative profile from
        covariance.
    single_ : types.SimpleNamespace
        Contains full profile information for each void, as returned by
        `_compute_profile()`.
    plot : VoidsDensityProfilePlotter
        Accessor object for plotting the density profiles.

    Properties
    ----------
    counts : list of ndarray
        See `counts` parameter.
    mean_density : float
        See `mean_density` parameter.
    max_rad : float
        See `max_rad` parameter.
    n_voids : int
        See `n_voids` parameter.
    unit : str
        See `unit` parameter.
    vol_norm : array_like
        See `vol_norm` parameter.
    bins : array_like
        Bin edges used for profile computation.
    n_batches : int
        Number of jackknife batches.

    Methods
    -------
    from_normalized_distance_counts(...)
        Construct a `VoidsDensityProfile` instance from a simulation box and
        void center positions, using a neighbor search and optional weights.

    Notes
    -----
    - The differential and cumulative density profiles are computed for each
    void, and the stacked profile is obtained by averaging over all voids.
    - Covariance matrices for the profiles are estimated using block jackknife
    resampling.
    - Binning and jackknife settings are reactive: changing them recomputes
    the profile.

    Examples
    --------
    >>> profile = VoidsDensityProfile.from_normalized_distance_counts(
    ...     box=my_box, centers=void_centers, max_rad=3.0,
    ...     weights=np.ones(len(void_centers)), bins=20, n_batches=10
    ... )
    >>> profile.stacked_.diff  # stacked differential profile
    >>> profile.plot.stacked()  # plot stacked profile with error bars
    """

    # Inizialization values
    _normalized_distance_counts = attrs.field(alias="counts")
    _box_mean_dens = attrs.field(alias="mean_density")
    _max_rad = attrs.field(alias="max_rad")
    _n_voids = attrs.field(alias="n_voids")
    _unit = attrs.field(alias="unit")
    _vol_norm = attrs.field(alias="vol_norm")

    # Calculated values
    stacked_ = attrs.field(init=False)
    single_ = attrs.field(init=False)

    # Setter values
    _bins = attrs.field()
    _n_batches = attrs.field()

    # Plot accessor
    plot: "plot_acc.VoidsDensityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VoidsDensityProfilePlotter(self),
            takes_self=True,
        ),
    )

    @property
    def vol_norm(self):
        return self._vol_norm

    @property
    def unit(self):
        return self._unit

    @property
    def counts(self):
        return self._normalized_distance_counts

    @property
    def bins(self):
        return self._bins

    @property
    def mean_density(self):
        return self._box_mean_dens

    @property
    def max_rad(self):
        return self._max_rad

    @property
    def n_voids(self):
        return self._n_voids

    @property
    def n_batches(self):
        return self._n_batches

    @bins.setter
    def bins(self, new_bin):
        self._bins = _compute_bin_edges(new_bin, max_rad=self.max_rad)
        self._compute_profile()

    @n_batches.setter
    def n_batches(self, new_n_batches):
        self._n_batches = new_n_batches
        # Update profiles
        self._compute_profile()

    @classmethod
    def from_normalized_distance_counts(
        cls, box, centers, max_rad, weights, bins, n_batches, **grispy_kwargs
    ):

        # Set unit and max radius search
        if len(set(weights)) == 1:
            unit = f"{box.x.unit}"
            max_radius_search = max_rad
            vol_norm_values = np.ones(len(weights))
        else:
            unit = r"$r_{v}$"
            max_radius_search = max_rad * np.max(weights)
            vol_norm_values = weights**3

        # Find tracers (using grispy)
        dist, index = _find_tracers(
            box=box,
            centers=centers,
            max_rad=max_radius_search,
            **grispy_kwargs,
        )

        # Normalize distances
        norm_dist_ = [d_ / w_ for d_, w_ in zip(dist, weights)]

        # Initialize _normalized_distance_counts
        return cls(
            counts=norm_dist_,
            mean_density=len(box) / (box.size() ** 3),
            max_rad=max_radius_search,
            n_voids=len(centers),
            bins=_compute_bin_edges(bins=bins, max_rad=max_rad),
            n_batches=n_batches,
            unit=unit,
            vol_norm=vol_norm_values,
        )

    def __attrs_post_init__(self):
        self._compute_profile()

    def _compute_profile(self):
        """
        Compute and store the single and stacked density profiles along with
        their associated uncertainties and covariance matrices.

        This method performs the following operations:
        1. Computes the differential and cumulative density profiles for each
        void using normalized tracer distances.
        2. Aggregates the individual profiles to compute the stacked profiles
        by averaging over all voids.
        3. Calculates the standard deviations from the diagonal of the
        covariance matrices for both differential and cumulative profiles.
        4. Stores the resulting profiles and uncertainties in the `single_`
        and `stacked_` attributes.

        Updates
        -------
        self.single_ : types.SimpleNamespace
            Contains:
            - `diff`: (n_voids, n_bins) differential density profile array
            - `cum`: (n_voids, n_bins) cumulative density profile array
            - `cov_diff`: (n_bins, n_bins) covariance matrix (differential)
            - `cov_cum`: (n_bins, n_bins) covariance matrix (cumulative)

        self.stacked_ : types.SimpleNamespace
            Contains:
            - `diff`: (n_bins,) stacked differential profile
            - `cum`: (n_bins,) stacked cumulative profile
            - `std_diff`: (n_bins,) standard deviation (differential)
            - `std_cum`: (n_bins,) standard deviation (cumulative)

        Notes
        -----
        - Called automatically after initialization or when `bins` or
        `n_batches` are updated.
        - Uses `_compute_profile` to calculate per-void results and `numpy`
        operations for stacking and uncertainty estimation.
        """
        self.single_ = _compute_profile(
            n_d_counts=self._normalized_distance_counts,
            bins=self.bins,
            max_rad=self._max_rad,
            mean_dens=self.mean_density,
            n_batches=self._n_batches,
            v_norm=self._vol_norm,
        )

        # Stacked profile
        diff_stacked = np.sum(self.single_.diff, axis=0) / self.n_voids
        cum_stacked = np.sum(self.single_.cum, axis=0) / self.n_voids

        # Get covariances
        cov_diff = self.single_.cov_diff
        std_diff = np.sqrt(np.diag(cov_diff))
        cov_cum = self.single_.cov_cum
        std_cum = np.sqrt(np.diag(cov_cum))

        self.stacked_ = SimpleNamespace(
            diff=diff_stacked,
            cum=cum_stacked,
            std_diff=std_diff,
            std_cum=std_cum,
        )

    def __repr__(self) -> str:
        return f"<Density Profile. N profiles: {self.n_voids}>"


# =============================================================================
# UTILS
# =============================================================================
def _compute_bin_edges(bins, max_rad):
    """Converter for bin edges."""
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins + 1)
    return bins


def assimplenamespace(f):
    """Wrapper for output of _compute_profile."""

    def _wrapper(*args, **kwargs):
        diff, cumulative, cov_diff, cov_cum = f(*args, **kwargs)
        return SimpleNamespace(
            diff=diff,
            cum=cumulative,
            cov_diff=cov_diff,
            cov_cum=cov_cum,
        )

    return _wrapper


@assimplenamespace
def _compute_profile(n_d_counts, bins, max_rad, mean_dens, n_batches, v_norm):
    """
    Compute the differential and cumulative density profiles, along with their
    covariance matrices using jackknife resampling.

    Parameters
    ----------
    n_d_counts : list
        Array of normalized distances counts from void centers to tracers.
        This is a list where each element belongs to the distance counts from
        each void.
    bins : int or array_like
        If int, defines the number of uniform bins between 0 and `max_rad`.
        If array_like, specifies the bin edges directly.
    max_rad : float
        Maximum radius to consider for the profile.
    mean_dens : float
        Mean density of the box (used to normalize the density profiles).
    n_batches : int
        Number of jackknife batches for covariance estimation.
    v_norm : array_like
        Volume normalization factors (per-void or stacked), used to normalize
        the histogram counts.

    Returns
    -------
    diff_density : list
        Differential density profile, normalized by `mean_dens`. The list is
        of lenght n_void, and each element is an array of shape (n_bins,).
    cumm_density : list
        Cumulative density profile, normalized by `mean_dens`. The list is
        of lenght n_void, and each element is an array of shape (n_bins,).
    cov_diff : ndarray, Shape: (n_bins, n_bins).
        Covariance matrix of the differential density profile.
    cov_cum : ndarray, Shape: (n_bins, n_bins).
        Covariance matrix of the cumulative density profile.

    Notes
    -----
    - The function internally computes histogram counts, then converts them to
      density profiles using differential and cumulative volume shells.
    - Jackknife resampling is used to estimate the uncertainties.
    - The profiles are returned normalized by the provided mean density.

    See Also
    --------
    _hist_array : Computes histogram and bin midpoints.
    _diff_density_profile : Converts histogram to differential density.
    _cummulative_density_profile : Converts histogram to cumulative density.
    _block_jackknife : Computes jackknife covariance matrices.
    """
    # Compute Histrogram
    hist_, bins_, mids_ = _hist_array(
        dist=n_d_counts, bins=bins, max_range=max_rad
    )
    # Compute density profiles and volumes
    diff_denisty_, vol_diff = _diff_density_profile(
        hist=hist_, bins=bins_, vol_norm=v_norm
    )
    cummulative_density_, vol_cum = _cummulative_density_profile(
        hist=hist_, bins=bins_, vol_norm=v_norm
    )

    # Compute cov matrix
    theta_jack_diff, cov_diff = _block_jackknife(
        hist_matrix=diff_denisty_, n_batches=n_batches
    )
    theta_jack_cum, cov_cum = _block_jackknife(
        hist_matrix=cummulative_density_, n_batches=n_batches
    )

    diff_denisty_ = diff_denisty_ / mean_dens
    cummulative_density_ = cummulative_density_ / mean_dens

    return (diff_denisty_, cummulative_density_, cov_diff, cov_cum)


def _hist_array(dist, bins, max_range):
    """
    Compute binned histograms for a list of distance arrays.

    Parameters
    ----------
    dist : list of np.ndarray
        List of distance arrays, one for each void.
    bins : array-like
        Bin edges to use for the histogram.

    Returns
    -------
    hist_matrix : np.ndarray
        2D array of histogram counts with shape (n_voids, n_bins).
    bin_mids : np.ndarray
        Midpoints of the histogram bins.
    """
    hist_matrix = []
    for d_ in dist:
        hist, bins_ = np.histogram(d_, bins=bins, range=(0, max_range))
        hist_matrix.append(hist)

    bin_mids = (bins_[1:] + bins_[:-1]) / 2
    return hist_matrix, bins_, bin_mids


def _diff_density_profile(hist, bins, vol_norm):
    """
    Compute the differential density profile from histogram counts.

    Parameters
    ----------
    hist : list of ndarray
        A list of length `n_void`, where each element is a 1D array of shape
        `(n_bins,)` containing the histogram counts for a given void.
    bins : array_like
        Bin edges used to compute the histogram. Should be a 1D array of length
        `n_bins + 1`.
    vol_norm : array_like
        Volume normalization factors for each void.

    Returns
    -------
    density_ : ndarray
        A 2D array of shape `(n_void, n_bins)` containing the differential
        density profiles for each void, normalized by volume and the input
        normalization factors.
    volumes : ndarray
        A 1D array of shape `(n_bins,)` giving the spherical shell volumes
        associated with each radial bin.

    Notes
    -----
    - The differential density is computed as the normalized count per shell
    volume:
        ρ(r) = (hist / vol_norm) / V_shell
    - The volume of each spherical shell is calculated as:
        V_shell = (4/3) * π * (r_outer^3 - r_inner^3)
    - This function assumes the radial bins are defined in physical units
    (e.g., Mpc/h).
    """
    volumes = (4 / 3) * np.pi * (bins[1:] ** 3 - bins[:-1] ** 3)
    hist_norm = [h / v for h, v in zip(hist, vol_norm)]
    # Diff density Matrix
    density_ = hist_norm / volumes
    return density_, volumes


def _cummulative_density_profile(hist, bins, vol_norm):
    """
    Compute the cumulative density profile for a set of radial bins.


    Parameters
    ----------
    hist : list
        Binned counts of tracers around each void, for each radial bin.
        The list has lenght n_voids, and contains numpy.ndarray of shape
        (n_bins,)

    bins : ndarray of shape (n_bins + 1,)
        Bin edges defining the spherical shells.

    vol_norm : ndarray of shape (n_voids,)
        Per-void radius normalization factors r^{3}

    Returns
    -------
    density_ : ndarray of shape (n_voids, n_bins)
        Cumulative number density of tracers around each void,
        normalized by volume and the per-void normalization factor.

    volumes : ndarray of shape (n_bins,)
        Cumulative volume of each spherical shell, computed as:

            V_i = (4/3) * pi * (r_i^3 - r_{i-1}^3)

        and summed cumulatively across bins.
    """
    # Cumulative volumes
    volumes = np.cumsum((4 / 3) * np.pi * (bins[1:] ** 3 - bins[:-1] ** 3))
    hist_cumsum = np.cumsum(hist, axis=1)
    hist_norm = [h / v for h, v in zip(hist_cumsum, vol_norm)]
    density_ = hist_norm / volumes
    return density_, volumes


def _find_tracers(box, centers, max_rad, **grispy_kwargs):
    """
    Given a box of tracers and void centers this function will find the tracers
    up to a given distance from a center

    Parameters
    ----------
        box : Box
            Box with the tracers.

        centers : np.ndarray, shape (n,3)
            Array of (x,y,z) positions of void centers

        max_rad : float
            Maximun radius to perform search.

    Returns
    -------
        dist, index : tuple
        Tuple of lists of :
            - dist: distances from tracer to a particular center
            - index: indexes of the tracers that lie close to the center
    """

    grid = box_to_grid.get_grispy_grid_from_box(box=box, **grispy_kwargs)
    dist, index = grid.bubble_neighbors(
        centres=centers, distance_upper_bound=max_rad, sorted=True
    )

    return dist, index


# Block Jacknife
def _block_jackknife(hist_matrix, n_batches):
    """
    Perform block jackknife resampling to estimate the covariance.

    This function divides the input data into `n_batches` blocks (along axis 0
    ), computes leave-one-block-out estimates (`theta_i`), and then estimates
    the jackknife mean (`theta_jack`) and covariance matrix of the statistic.

    Parameters
    ----------
    hist_matrix : list
        A list of lenght n_void of numpy.ndarray of shape (n_bins,).
        Each elements represents a void and its tracers distance counts.

    n_batches : int
        The number of batches (blocks) to split `hist_matrix` into for
        jackknife resampling.

    Returns
    -------
    theta_jack_2d : ndarray of shape (1, n_bins)
        The mean jackknife estimate of the binned statistic, reshaped as 2D.

    covariance : ndarray of shape (n_bins, n_bins)
        The covariance matrix estimated from the jackknife resampling.
    """
    n_bins = len(hist_matrix[0])
    # hist matrix is a np.ndarray shape (n_voids, n_bins)
    # 1. Split the matrix in n_batches, it returns a list
    batches = np.array_split(hist_matrix, n_batches, axis=0)

    # 2. Built theta_i removing a batch at a time
    # theta_i is a list of arrays
    theta_i = _theta_i(batches=batches, n_voids=len(hist_matrix))

    # 3. Calculate theta_jack
    theta_jack = (1 / n_batches) * np.sum(theta_i, axis=0)

    # 4. Cast theta_jack from 1xn_bins to 2D
    theta_jack_2d = theta_jack.reshape(-1, n_bins)

    # 5. Var Jack
    covariance = ((n_batches - 1) / n_batches) * (
        theta_jack_2d.T @ theta_jack_2d
    )

    return theta_jack_2d, covariance


def _theta_i(batches, n_voids):
    """
    Compute leave-one-batch-out estimates.

    This function calculates the theta(i) for a block jackknife resampling.

    Parameters
    ----------
    batches : list of lists
        List where each element is a list of k (k may vary from list to list)
        numpy.ndarray of shape (n_bin,). The total number of arrays in batches
        is equal to n_voids.

    n_voids : int
        Total number of voids across all batches, i.e., sum of all `n_i`.

    Returns
    -------
    theta_i : list of ndarray
        List of arrays, each corresponding to the statistic computed by
        removing one batch from the full set.

    Notes
    -----
    This function is used in the context of a block jackknife calculation.
    """
    # Get the full sum of the batches.
    full_sum = np.sum(np.concatenate(batches), axis=0)
    theta_i = []
    for batch in batches:
        # "Remove" batch
        # This is equivalent to remove its contribution to the total sum
        sum_without_single_batch = full_sum - np.sum(batch, axis=0)
        factor = 1 / (n_voids - len(batch))
        theta_i.append(factor * sum_without_single_batch)
    return theta_i
