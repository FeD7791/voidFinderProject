#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Pair searches shared by the properties of a framework.

A framework whose properties come from the same pair search builds a
``SharedCounts`` for one sample: the search runs once and every property
takes what it needs from its results. ``FrameworksABC.__call__`` builds one
per application (``framework.shared_counts``) and passes it to every
property method; a property method called on its own builds its own.
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

from tqdm.auto import tqdm


from ..voids.voids_abc import VoidsABC


# =============================================================================
# SHARED COUNTS
# =============================================================================


@attrs.define
class SharedCounts:
    """Pair search shared by the properties of one framework application.

    It is built for ONE sample and number of batches. The search runs
    lazily, the first time a property asks for it, and only once; its
    results (not the raw counts) are kept until this object is discarded.

    Subclasses implement :meth:`_run` (the search over ``self.voids``) and
    one method per property returning what that property needs from the
    results (``radius``, ``denv``, ``tracers``...). Turning those results
    into properties is the job of the framework.

    Parameters
    ----------
    voids : VoidsABC
        The sample searched.
    batches : int, default 1
        Number of batches for the search (per catalogue, for an ensemble).
    progress : bool, default False
        Show a progress bar over the batches searched
        (see :meth:`progress_bar`).
    """

    voids: VoidsABC = attrs.field()
    batches: int = attrs.field(default=1)
    progress: bool = attrs.field(default=False, kw_only=True)
    _results: object = attrs.field(
        init=False, default=None, repr=False, eq=False
    )

    @voids.validator
    def _check_voids(self, attribute, value):
        if not isinstance(value, VoidsABC):
            raise TypeError(
                "voids must be a VoidsSingle or VoidsEnsemble, "
                f"got {type(value).__name__}"
            )

    def check(self, voids):
        """Raise ``ValueError`` if these counts belong to another sample."""
        if voids is not self.voids:
            raise ValueError(
                "These SharedCounts were built for another sample."
            )

    @property
    def done(self):
        """Whether the search already ran."""
        return self._results is not None

    def results(self):
        """Results of the search, running it the first time."""
        if self._results is None:
            self._results = self._run()
        return self._results

    def progress_bar(self, desc=None):
        """A tqdm bar over the batches of the search (hidden unless
        ``self.progress``). Update it by hand, ``bar.update(1)`` after each
        batch, and close it: wrapping the batch generator would keep the
        previous batch and its counts alive during the next search.
        """
        return tqdm(
            total=self.voids.n_batches(self.batches),
            desc=desc or type(self).__name__,
            unit="batch",
            disable=not self.progress,
        )

    def _run(self):
        """Run the search over ``self.voids``; return what properties need."""
        raise NotImplementedError
