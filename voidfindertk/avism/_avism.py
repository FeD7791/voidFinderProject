#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

from ..core.finders import FileBasedVoidFinderABC
from ..environments import Apptainer, FileImages
from ..utils import validators


# =============================================================================
# AVISM
# =============================================================================


@attrs.define
class AVISM(FileBasedVoidFinderABC):

    # -------------------------------------------------------------------------
    # General parameters - user configurable
    # -------------------------------------------------------------------------

    _first: int = attrs.field(default=1)
    _last: int = attrs.field(default=1)
    _every: int = attrs.field(default=1)

    _ncx: int = attrs.field(default=128)
    _ncy: int = attrs.field(default=128)
    _ncz: int = attrs.field(default=128)

    _levmin: int = attrs.field(default=0)
    _levmax: int = attrs.field(default=0)

    _flag_period: int = attrs.field(default=1)

    # -------------------------------------------------------------------------
    # Void finder parameters - user configurable
    # -------------------------------------------------------------------------

    _nvoid_max: int = attrs.field(default=30_000_000)

    _dens_thre: float = attrs.field(default=-0.6)
    _dens_thre2: float = attrs.field(default=10.0)
    _grad_thre: float = attrs.field(default=0.25)
    _div_thre: float = attrs.field(default=0.0)

    _rmin: float = attrs.field(default=1.0)
    _rmin_sub: float = attrs.field(default=1.0)

    # -------------------------------------------------------------------------
    # Particle handling - user configurable
    # -------------------------------------------------------------------------

    _flag_vel_interp: int = attrs.field(default=1)
    _flag_dens_interp: int = attrs.field(default=1)
    _kneighbours: int = attrs.field(default=256)
    _partired: int = attrs.field(default=800_000_000)

    # -------------------------------------------------------------------------
    # Output - user configurable
    # -------------------------------------------------------------------------

    _flag_write_cubes: int = attrs.field(default=0)

    # -------------------------------------------------------------------------
    # Inferred from Box in preprocess - not set by user
    # -------------------------------------------------------------------------

    # box.size [Mpc]
    _lado0: float = attrs.field(init=False, default=None)

    # box.cosmo.h
    _h: float = attrs.field(init=False, default=None)

    # box.cosmo.Om0
    _omega_m: float = attrs.field(init=False, default=None)

    # 1 if box.vx is not None, 0 otherwise
    _flag_vel_available: int = attrs.field(init=False, default=None)

    # Always 1 (BinPart mode)
    _flag_data: int = attrs.field(init=False, default=1)

    # Always 0 (Box mode)
    _flag_survey: int = attrs.field(init=False, default=0)

    # -------------------------------------------------------------------------
    # Properties
    # -------------------------------------------------------------------------

    @property
    def first(self) -> int:
        return self._first

    @property
    def last(self) -> int:
        return self._last

    @property
    def every(self) -> int:
        return self._every

    @property
    def ncx(self) -> int:
        return self._ncx

    @property
    def ncy(self) -> int:
        return self._ncy

    @property
    def ncz(self) -> int:
        return self._ncz

    @property
    def levmin(self) -> int:
        return self._levmin

    @property
    def levmax(self) -> int:
        return self._levmax

    @property
    def flag_period(self) -> int:
        return self._flag_period

    @property
    def nvoid_max(self) -> int:
        return self._nvoid_max

    @property
    def dens_thre(self) -> float:
        return self._dens_thre

    @property
    def dens_thre2(self) -> float:
        return self._dens_thre2

    @property
    def grad_thre(self) -> float:
        return self._grad_thre

    @property
    def div_thre(self) -> float:
        return self._div_thre

    @property
    def rmin(self) -> float:
        return self._rmin

    @property
    def rmin_sub(self) -> float:
        return self._rmin_sub

    @property
    def flag_vel_interp(self) -> int:
        return self._flag_vel_interp

    @property
    def flag_dens_interp(self) -> int:
        return self._flag_dens_interp

    @property
    def kneighbours(self) -> int:
        return self._kneighbours

    @property
    def partired(self) -> int:
        return self._partired

    @property
    def flag_write_cubes(self) -> int:
        return self._flag_write_cubes

    @property
    def lado0(self) -> float:
        return self._lado0

    @property
    def h(self) -> float:
        return self._h

    @property
    def omega_m(self) -> float:
        return self._omega_m

    @property
    def flag_vel_available(self) -> int:
        return self._flag_vel_available

    @property
    def flag_data(self) -> int:
        return self._flag_data

    @property
    def flag_survey(self) -> int:
        return self._flag_survey

    def __attrs_post_init__(self):
        """Initialize file paths and environment after object creation."""
        if self._env is None:
            raise NotImplementedError()
            # self._env = Apptainer(
            #     image=FileImages.avism_001
            # )
            # self._env.image.get_image()
        else:
            validators.environment_validator(self._env)
        super().__attrs_post_init__()