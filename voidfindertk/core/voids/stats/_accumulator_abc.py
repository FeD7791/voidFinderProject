from abc import ABC, abstractmethod


class StatisticsAccumulator(ABC):
    """
    Base for objects that consume a void batch (post-NN-search)
    and accumulate statistics incrementally.
    Each concrete subclass defines its own indexing scheme and
    output format.
    """

    @abstractmethod
    def update(self, voids) -> None:
        """
        Called once per batch, after NN search is complete.
        Must accumulate state without returning anything.
        """
        raise NotImplementedError

    @abstractmethod
    def profiles(self, **kwargs):
        """
        Compute and return profiles from all accumulated data.
        Called once after all batches are processed.
        """
        raise NotImplementedError