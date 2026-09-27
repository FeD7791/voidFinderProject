import matplotlib.pyplot as plt

import attrs


@attrs.define
class CataloguePlotter:
    _catalogue:object = attrs.field()
    
    def slice(self, min, max, ax, **plt_kws):
        return _plot_slice(
            xyz=self._catalogue.xyz_,
            min=min,
            max=max,
            ax=ax,
            **plt_kws
        )


@attrs.define
class BoxPlotter:
    _box:object = attrs.field()
    
    def slice(self, min, max, ax, **plt_kws):
        return _plot_slice(
            xyz=self._box.xyz_,
            min=min,
            max=max,
            ax=ax,
            **plt_kws
        )


# =============================================================================
# UTILS
# =============================================================================


def _plot_slice(xyz, min, max, ax=None, **plot_kws):

    mask = (xyz[:, 2] > min ) & (xyz[:, 2] < max)

    ax = plt.gca() if ax is None else ax

    ax.scatter(
        xyz[mask][:, 0], xyz[mask][:, 1], alpha=0.5, s=0.5, **plot_kws
        )


    return ax