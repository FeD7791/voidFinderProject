#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

import attrs

import numpy as np


from .radius import Radius
from .delta_env import DeltaEnv
from .properties_abc import NumericPropertiesABC
from ....utils import format_outputs, validators







@attrs.define
class Properties:
    _properties:dict = attrs.field(factory=dict)

    def register(self, name: str, value) -> None:
        """Registra una propiedad dinámica."""
        validators.isinstance_of(value=value, obj=NumericPropertiesABC)
        validators.isinstance_of(value=name, obj=str)

        self._properties[name] = value

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)
    
    def filter_by_index(self, index):
        validators.isinstance_of(value=index, obj=(np.ndarray, list, tuple))
        properties_ = {
            key:value.filter_by_index(
                index=index) for key,value in self._properties.items()
        }
        return attrs.evolve(self, properties=properties_)


# NO BORRAR PORQUE ES UTIL VER COMO PODEMOS GENERAR UNA PROPIEDAD PARTICULAR

# @attrs.define
# class Properties:



#     _catalogue_volume: float = attrs.field(default=None)
#     _radius: Radius = attrs.field(default=None)
#     _denv: DeltaEnv = attrs.field(default=None)

#     @property
#     def radius(self):
#         return self._radius

#     @radius.setter
#     def radius(self, value):
#         if isinstance(value, np.ndarray | list | tuple):
#             # tiene el volumen disponible para construir Radius
#             self._radius = Radius(radius=value, catalogue_volume=self._catalogue_volume)
#         elif isinstance(value, Radius):
#             self._radius = value
#         else:
#             self._radius = value

#     @property
#     def denv(self):
#         return self._denv


#     @denv.setter
#     def denv(self, value):
#         if isinstance(value, np.ndarray | list | tuple):
#             self._denv = DeltaEnv(denv=value, catalogue_volume=self._catalogue_volume)
#         elif isinstance(value, DeltaEnv):
#             self._denv = value
#         else:
#             self._denv = value

#     def __repr__(self) -> str:
#         return format_outputs.repr(self_class=self)

#     def filter_by_index(self, index):
#         filtered = {}
#         for field in attrs.fields(type(self)):
#             val = getattr(self, field.name)
#             if val is not None and hasattr(val, "filter_by_index"):
#                 filtered[field.alias] = val.filter_by_index(index)
#             else:
#                 filtered[field.alias] = val
#         return attrs.evolve(self, **filtered)