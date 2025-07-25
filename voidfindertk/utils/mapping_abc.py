from abc import ABC, abstractmethod


import attrs



@attrs.define
class Mapping(ABC):
    """
    Abstract base class for coordinate mappings of normalized distance vectors.

    This class defines the interface for computing two coordinate mappings,
    commonly referred to as alpha and beta, from normalized distance vectors.
    Subclasses must implement the `_alpha_mapping` and `_beta_mapping` methods
    to define how these coordinates are computed.

    Attributes
    ----------
    normalized_distance_vectors : list of np.ndarray, optional
        List of arrays containing normalized (x, y, z) distance vectors
        from void centers to tracers.

    alpha_ : list of numpy.ndarray. len(alpha_) = n_voids
        List of alpha coordinates per void. Each element of the list is an
        array of tracers in alpha coordinates for a particular void.

    beta_ : list of numpy.ndarray. len(beta_) = n_voids
        List of beta coordinates per void. Each element of the list is an
        array of tracers in beta coordinates for a particular void.

    Methods
    -------
    _alpha_mapping()
        Abstract method. Should be implemented to compute the alpha coordinates
        for the normalized distance vectors.

    _beta_mapping()
        Abstract method. Should be implemented to compute the beta coordinates
        for the normalized distance vectors.

    """

    # This are the distance vector from void center to box
    normalized_distance_vectors = attrs.field(default=None)

    alpha_ = attrs.field(init=False)
    beta_ = attrs.field(init=False)

    def __attrs_post_init__(self):
        self.alpha_ = self._alpha_mapping()  # list of 1d arrays of alpha
        self.beta_ = self._beta_mapping()  # list of 1d arrays of beta

    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass