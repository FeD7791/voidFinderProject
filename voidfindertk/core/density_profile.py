
import warnings

import attrs

import numpy as np

from ..utils import box_to_grid

from . import plot_acc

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
    dist, index = grid.bubble_neighbors(centres=centers, distance_upper_bound=max_rad, sorted=True)

    return dist, index



def _jackknife_resampling(hist_matrix, n_batches):
    """
    Perform jackknife resampling over the histogram matrix.

    Parameters
    ----------
    hist_matrix : np.ndarray of shape (n_voids, n_bins)
        Histogram count matrix.
    n_batches : int
        Number of jackknife batches to use.

    Returns
    -------
    x_jack : np.ndarray of shape (n_bins,)
        Jackknife estimate of the mean profile.
    cov : np.ndarray of shape (n_bins, n_bins)
        Covariance matrix estimated via jackknife resampling.

    Raises
    ------
    ValueError
        If the number of batches is smaller than the number of bins.
    """
    # Total number of voids
    n = hist_matrix.shape[0]
    # Validator:
    if n_batches < hist_matrix.shape[1]:
        raise ValueError("n_batches should be > than number of bins")
    # Fist split indexes
    batches = np.array_split(hist_matrix, n_batches, axis=0)
    batches = np.array(batches, dtype=object)
    
    # Build new stochastic variable x_ : n_batches x n_bins
    x_ = np.array([
        np.sum(
            np.concatenate(np.delete(batches,i, axis=0), axis=0),axis=0
            ) * (1/(n - len(b))) for i,b in enumerate(batches)
            ])
    
    # Mean value of the new stochastic variable
    x_jack = np.mean(x_, axis=0) # 1 x n_bins
    # Lets calculate cov-matrix
    cov = np.zeros((x_.shape[1], x_.shape[1]))
    for i, xi in enumerate(x_):
        ki = len(batches[i])
        # Weights compatible with the leaving k out
        weight = ki / ((n - ki) * n_batches)
        diff = ((xi - x_jack).reshape(-1, 1)).astype(np.float64)
        cov += weight * (diff @ diff.T)

    
    # Just a warning about the cov matrix
    rank = np.linalg.matrix_rank(cov)
    shape = cov.shape[1]
    if shape > rank:
        warnings.warn(
            f"Cov Matrix is singular! cause: rank is {rank} and shape is: {shape}"
            )
    return x_jack, cov




def compute_density_profiles(box, max_rad, centers, weights, bins, n_batches, profile_type,**kwargs):
    """
    Compute void density profiles and estimate covariance using jackknife resampling.

    Parameters
    ----------
    box : Box
        Box containing the tracer distribution.
    max_rad : float
        Maximum radius to consider for the profile.
    centers : np.ndarray of shape (n_voids, 3)
        Coordinates of void centers.
    weights : list or np.ndarray
        Normalization factors for distances per void.
    bins : int or array-like
        Number of bins or bin edges to use for the profile.
    n_batches : int
        Number of jackknife batches.
    profile_type : {"diff", "cumulative"}
        Type of density profile to compute.
    **kwargs : dict
        Additional arguments passed to `_find_tracers`.

    Returns
    -------
    VoidsDensityProfile
        An object containing the histogram counts, density profiles, mean density,
        covariance matrix, bin midpoints, and original box.
    """
    dist, index = _find_tracers(box, centers, max_rad, **kwargs)

    # Normalize distances
    norm_dist_ = [d_/w_ for d_, w_ in zip(dist, weights)]

    # Get bins
    if isinstance(bins, int):
        bins = np.linspace(0, max_rad, bins+1)

    hist_matrix, mids = _hist_array(dist=norm_dist_, bins=bins)

    if profile_type=="diff":
        # Differentiated void volumes
        volumes = (4/3)*np.pi*(bins[1:]**3 - bins[:-1]**3)
        # Diff density Matrix
        density_ = hist_matrix / volumes
    if profile_type=="cumulative":
        # Cumulative volumes
        volumes = np.cumsum((4/3)*np.pi*(bins[1:]**3 - bins[:-1]**3))
        density_ = np.cumsum(hist_matrix, axis=1) / volumes

    box_mean_density = len(box)/(box.size()**3)

    # Perform jackknife for cumulative variance
    x_jack, cov = _jackknife_resampling(hist_matrix=density_, n_batches=n_batches)

    #x_jack/cum_volumes == integrated_density

    return VoidsDensityProfile(
        density=density_/box_mean_density,
        cov=cov/box_mean_density,
        radius=mids*box.x.unit,
        )



@attrs.define
class VoidsDensityProfile:
    """
    Data class holding void density profile statistics and metadata.

    Attributes
    ----------
    hist_counts : np.ndarray
        Histogram counts (n_voids x n_bins).
    density : np.ndarray
        Density per void (n_voids x n_bins).
    mean_density : np.ndarray
        Mean density profile (1 x n_bins).
    cov : np.ndarray
        Covariance matrix (n_bins x n_bins).
    radius : np.ndarray
        Midpoints of bins (1 x n_bins).
    box : Box
        The box object used for tracer data.
    plot : VoidsDensityProfilePlotter
        Plotting accessor.
    """
    # Outputs
    density = attrs.field(default=True) # Density -Per void (row) - (Matrix) n_voids x n_bins
    cov = attrs.field(default=None) # Covariance (Matrix) n_bins x n_bins
    radius = attrs.field(default=None) # Mid values of bins (Array): 1 x n_bins

    # Classmethod init variables
    normalized_distance_counts = attrs.field(init=False)

    # Dynamic variables
    bins = attrs.field(default=None)
    void_stacking = attrs.field(default=True)
    profile_type = attrs.field(default="cumulative")

    # Plot accessor
    plot: "plot_acc.VoidsDensityProfilePlotter" = attrs.field(
        init=False,
        default=attrs.Factory(lambda self: plot_acc.VoidsDensityProfilePlotter(self), takes_self=True)
    )

    @classmethod
    def get_normalized_distance_counts(self, box, centers, max_rad, weights, **grispy_kwargs):
        dist, index = _find_tracers(box=box, centers=centers, max_rad=max_rad, **grispy_kwargs)
        # Normalize distances
        norm_dist_ = [d_/w_ for d_, w_ in zip(dist, weights)]
        # Initialize normalized_distance_counts
        self.normalized_distance_counts = norm_dist_





    def void_density_profile(self, n):
        """
        Return normalized density profile for a single void.

        Parameters
        ----------
        n : int
            Index of the void.

        Returns
        -------
        np.ndarray
            Density profile normalized by the mean density of the box.
        """
        return self.density[n]
    
    def void_mean_density_profile(self):
        """
        Return normalized mean density profile and its standard deviation.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray)
            - Normalized mean density profile.
            - Standard deviation from the diagonal of the covariance matrix.
        """
        return (
            np.mean(self.density, axis=0),
            np.sqrt(np.diag(self.cov)) # std
            )

# =============================================================================
# UTILS
# =============================================================================

    
def _perform_void_stacking(dist:list, bins):
    """Performs void stacking.
    Parameters
    ----------
        dist: list
            List of void distances from the void centre.
    Returns
    -------
        h, b: ndarray (1,)
    h is a histogram of the distances. b is the bins.
    """
    # Stack the distances array
    stacked_distances = np.concatenate(dist)
    # Perform 1d histogram
    h, b = np.histogram(a=stacked_distances, bins=bins)
    return h, b


def _hist_array(dist, bins):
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
    hist_matrix = np.array(
        [np.histogram(d_, bins=bins)[0] for d_ in dist]
    )

    bin_mids = (bins[1:] + bins[:-1])/2

    return hist_matrix, bin_mids