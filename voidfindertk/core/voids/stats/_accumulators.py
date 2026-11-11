import attrs
import numpy as np

from ._accumulator_abc import StatisticsAccumulator
from .void_stacking import VoidStacking
from .profiles import StackedProfiles
from ....utils import format_outputs
from .profiles import compute_single_profiles, compute_stacked_profiles


# ---------------------------------------------------------------------------
# Single
# ---------------------------------------------------------------------------

@attrs.define
class SingleAccumulator(StatisticsAccumulator):
    """
    Tracks statistics treating each void individually.
    Creates one VoidStacking per batch and stacks them at profile time.
    """

    _bins_scheeme: object = attrs.field()
    _cumulator: list = attrs.field(init=False, factory=list)

    def _make_voidstacking(self, n_voids: int) -> VoidStacking:
        return VoidStacking(
            bins_scheeme=self._bins_scheeme,
            init_indexes=n_voids,
        )

    def update(self, voids) -> None:
        stats = self._make_voidstacking(n_voids=len(voids))

        stats.update(
            voids=voids,
            voids_indexes=[[i] for i in np.arange(len(voids))],
        )

        self._cumulator.append(stats)

    def profiles(self, rv=None, catalog_mean_dens=None) -> StackedProfiles:
        empty = StackedProfiles()
        collector = {
            key.strip("_"): []
            for key, _ in attrs.asdict(empty, recurse=False).items()
        }

        for vs in self._cumulator:
            prof = compute_single_profiles(
                void_stacking=vs,
                rv=rv,
                catalog_mean_dens=catalog_mean_dens
                )
            for key, value in attrs.asdict(prof, recurse=False).items():
                stripped = key.strip("_")
                if stripped in collector:
                    collector[stripped].append(value)

        # Remove non-numeric / non-profile fields
        for field in ("plot", "vsf", "vef", "vsf_vef_dist", "grid_parameter"):
            collector.pop(field, None)

        merged = {
            key: np.vstack(list(map(np.vstack, values)))
            for key, values in collector.items()
            if values and None not in values and key != "bins_scheeme"
        }

        return StackedProfiles(**merged)


# ---------------------------------------------------------------------------
# Stacked
# ---------------------------------------------------------------------------

@attrs.define
class StackedAccumulator(StatisticsAccumulator):
    """
    Groups voids by bins of a given property and stacks statistics
    per bin across all batches.
    One persistent VoidStacking per bin key, accumulated incrementally.
    """

    _bins_scheeme: object = attrs.field()
    _bins_properties: object = attrs.field()
    _voidstacking: dict = attrs.field(init=False, default=None)

    def __attrs_post_init__(self):
        self._voidstacking = {
            key: VoidStacking(
                bins_scheeme=self._bins_scheeme,
                init_indexes=len(value) - 1,
            )
            for key, value in self._bins_properties.to_dict.items()
        }

    def update(self, voids) -> None:
        for key, vs in self._voidstacking.items():
            vs.update(
                voids=voids,
                voids_indexes=(
                    voids.properties_.to_dict[key]
                    .filter_by_bins(self._bins_properties.to_dict[key])
                ),
            )

    def profiles(self, rv=None, catalog_mean_dens=None):
        return format_outputs.Namespace(
            **{
                key: compute_stacked_profiles(
                    void_stacking=value,
                    rv=rv,
                    catalog_mean_dens=catalog_mean_dens
                    )
                for key, value in self._voidstacking.items()
            }
        )