import attrs

from ._modes_abc import StatisticsModes
from ._accumulators import SingleAccumulator, StackedAccumulator
from ...binning import BinsProperties
from ....utils import validators, format_outputs


@attrs.define
class VoidStatistics(StatisticsModes):

    _bins_properties: BinsProperties | None = attrs.field(
        default=None,
        validator=attrs.validators.optional(validators.attrs_validator)
        #         ^^^^^^^^^^^^^^^^^^^^^^^^^^^^
        # permite None sin romper la validación
    )

    _single: SingleAccumulator = attrs.field(init=False, default=None)
    _stacked: StackedAccumulator | None = attrs.field(init=False, default=None)

    def __repr__(self) -> str:
        return super().__repr__()

    def __attrs_post_init__(self):
        self._single = SingleAccumulator(bins_scheeme=self._bins_scheeme)

        if self._bins_properties is not None:
            self._stacked = StackedAccumulator(
                bins_scheeme=self._bins_scheeme,
                bins_properties=self._bins_properties,
            )

    def _update_properties(self, voids) -> None:
        self._single.update(voids)
        if self._stacked is not None:
            self._stacked.update(voids)

    def profiles(self, rv=None):
        catalog_mean_dens = self._n_tracers / self._volume
        result = {"single": self._single.profiles(
            rv=rv, catalog_mean_dens=catalog_mean_dens
            )}
        if self._stacked is not None:
            result["stacked"] = self._stacked.profiles(
                rv=rv, catalog_mean_dens=catalog_mean_dens
                )
        return format_outputs.Namespace(**result)