#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

import attrs

import matplotlib.pyplot as plt

import numpy as np

from ...utils import plot_utils


@attrs.define
class CataloguePlotter:
    _catalogue: object = attrs.field()

    def slice(self, min, max, ax=None, direction="z", **plt_kws):  # noqa: A003
        return _plot_slice(
            xyz=self._catalogue.xyz_,
            min=min,
            max=max,
            ax=ax,
            direction=direction,
            **plt_kws,
        )


@attrs.define
class BoxPlotter:
    _box: object = attrs.field()

    def slice(self, min, max, ax=None, direction="z", **plt_kws):  # noqa: A003
        return _plot_slice(
            xyz=self._box.xyz_,
            min=min,
            max=max,
            ax=ax,
            direction=direction,
            **plt_kws,
        )


# =============================================================================
# UTILS
# =============================================================================


@plot_utils.paper_style()
@plot_utils.slab_axes
def _plot_slice(xyz, min, max, ax=None, direction="z", **plot_kws):
    """Points in the slab ``min <= p . n < max``, in the axes of its plane.

    ``direction`` is the normal ``n``: ``"x"``, ``"y"``, ``"z"`` or a 3D
    vector (see ``plot_utils.slab_frame``).
    """
    frame = plot_utils.slab_frame(direction)
    xyz = np.asarray(xyz)
    xy = xyz[plot_utils.in_slab(xyz, min, max, frame)] @ frame[:2].T

    ax = plt.gca() if ax is None else ax
    plot_kws.setdefault("alpha", 0.5)
    plot_kws.setdefault("s", 0.5)
    ax.scatter(xy[:, 0], xy[:, 1], **plot_kws)
    return ax
