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

"""Abstract Base Class for properties accessors."""

# =============================================================================
# IMPORTS
# =============================================================================

from abc import ABC
from collections.abc import Iterable


import attrs

import numpy as np

import pandas as pd



from ...binning import BinArray
from ....utils import validators, format_outputs


# =============================================================================
# METHOD
# =============================================================================


@attrs.define
class PropertiesABC(ABC):
    """Simbolizes a Void Property.

    Any void property has one rule: it is an Iterable of values, that accounts
    for a particular feature of a particular void in the catalogue.

    We restrict ourselves either way to any kind of object available in _SENTINEL
    which we are able to handle filtering by index.
    """
    _property: Iterable = attrs.field()

    @property
    def property(self):
        return self._property

    def __len__(self):
        return len(self._property)

    def __getitem__(self, index):
        result = _index_value(value=self._property, index=index)
        return result if result is not _SENTINEL else self._property[index]

    def __repr__(self) -> str:
        return format_outputs.repr(self_class=self)

    def _filtered_copy(self, filtered_property):
        field = next(
            f for f in attrs.fields(type(self)) if f.name == "_property"
        )
        return attrs.evolve(self, **{field.alias: filtered_property})

    def filter_by_index(self, index):
        """This is the main requisite for this property: you must be able
        to filter the elements. Here index basically is a list of indices.
        """
        result = _index_value(value=self._property, index=index)
        if result is _SENTINEL:
            raise TypeError(
                f"Tipo {type(self._property).__name__!r} no soportado."
                f"Tipos válidos: {[t.__name__ for t in _TYPE_INDEXERS]}"
            )
        return self._filtered_copy(filtered_property=result)
    
    
    def update(self, new_property):
        validators.isinstance_of(value=new_property, obj=type(self))
        self._property = _update(
            property1=self._property,
            property2=new_property._property
            )





@attrs.define
class NumericPropertiesABC(PropertiesABC):
    """This class simbolizes properties that have numeric values, such as radius
    of a void. Because stacking puposes we include methods for filtering by
    range and by bins, which are common operations in void stacking.

    An aditional goal is that this kind of classes behave like numpy arrays,
    so we implement the protocols for that.
    """

    def __attrs_post_init__(self):
        object.__setattr__(self, '_property', np.asarray(self._property))

    def filter_by_range(
        self,
        frange: Iterable,
    ) -> np.ndarray:
        """Índices de los elementos que caen en [frange[0], frange[1]]."""
        validators.isinstance_of(frange, obj=Iterable)
        return np.where(
            (self._property >= frange[0]) & (self._property <= frange[1])
        )[0]

    def filter_by_bins(
        self,
        bins: BinArray,
    ) -> list:
        """Lista de arrays de índices, uno por bin. (n aristas → n-1 bins)"""
        validators.isinstance_of(value=bins, obj=BinArray)
        edges   = np.asarray(bins.values)
        all_idx = np.arange(len(self._property))
        bucket  = np.digitize(self._property, edges)
        return [all_idx[bucket == i] for i in range(1, len(edges))]
    
    def __repr__(self) -> np.ndarray:
        return repr(self._property)
    
# =============================================================================
# PROTOCOL for Numpy Behaviour
# =============================================================================

    # ── Protocolo 1: delegación de métodos y atributos ──────────────────────
    def __getattr__(self, name: str):
        """
        Delega a _property cualquier atributo/método no definido en la clase.
        Cubre: .min(), .max(), .mean(), .std(), .shape, .dtype, .sum(), ...
        """
        try:
            prop = object.__getattribute__(self, '_property')
            return getattr(prop, name)
        except AttributeError:
            raise AttributeError(
                f"'{type(self).__name__}' no tiene atributo '{name}'"
            )

    # ── Protocolo 2: conversión a array ─────────────────────────────────────
    def __array__(self, dtype=None) -> np.ndarray:
        """np.array(prop), np.asarray(prop), np.concatenate([prop, ...])"""
        if dtype is not None:
            return self._property.astype(dtype)
        return self._property

    # ── Protocolo 3: ufuncs de numpy ─────────────────────────────────────────
    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        """
        np.sqrt(prop), np.log(prop), prop + 1, prop * 2, prop > 0, ...
        """
        inputs = tuple(
            x._property if isinstance(x, NumericPropertiesABC) else x
            for x in inputs
        )
        return getattr(ufunc, method)(*inputs, **kwargs)



class GlobalProperties(format_outputs.Namespace):

    """Void properties register. It works by just:

    props = GlobalProperties()
    props.a_particular_property = SomePropertyClass(...)

    Since filtering should be applied to all properties, we implement a
    filter_by_index method
    """

    def __setattr__(self, name, value):
        validators.isinstance_of(value=value, obj=NumericPropertiesABC | PropertiesABC)
        validators.isinstance_of(value=name, obj=str)

        existing = self.to_dict
        if existing and len(next(iter(existing.values()))) != len(value):
            raise ValueError(
                "The input array must be same length as the other registered properties."
            )
        super().__setattr__(name, value)

    def __len__(self):
        values = list(vars(self).values())
        return len(values[0]) if values else 0

    def filter_by_index(self, index):
        validators.isinstance_of(value=index, obj=(np.ndarray, list, tuple))

        new = GlobalProperties()

        for key, value in vars(self).items():
            object.__setattr__(new, key, value.filter_by_index(index=index))
        return new

    def update(self, voids):
        """Accumulate the properties of a void catalogue into this register.

        On the first call (empty register) a copy of every property of
        ``voids.properties_`` is stored. On subsequent calls each stored
        property is extended by concatenating the corresponding property of
        ``voids``.

        Parameters
        ----------
        voids : Voids
            Catalogue whose ``properties_`` are accumulated. It is never
            modified.

        Raises
        ------
        ValueError
            If the register is not empty and ``voids.properties_`` does not
            have exactly the same property names.

        Notes
        -----
        Stored properties are copies made with ``attrs.evolve``, so the
        register never shares property objects with ``voids``. A shallow copy
        is enough because ``PropertiesABC.update`` reassigns ``_property``
        with a new concatenated container instead of modifying it in place.
        """
        update_props = voids.properties_.to_dict
        self_keys  = set(self.to_dict.keys())
        voids_keys = set(update_props.keys())

        if self_keys and self_keys != voids_keys:
            raise ValueError(
                f"El catálogo tiene propiedades distintas. "
                f"Solo en self: {self_keys - voids_keys}. "
                f"Solo en voids: {voids_keys - self_keys}."
            )

        if not self_keys:
            # First update: store copies, never the objects of voids
            for key, value in update_props.items():
                setattr(self, key, attrs.evolve(value))
        else:
            # Same keys guaranteed: concatenate
            for key, value in update_props.items():
                getattr(self, key).update(value)

# =============================================================================
# UTILS
# =============================================================================


def check_volume(volume):
    """Validate the volume a distribution is normalised by.

    It is the volume of the sample the property comes from, e.g.
    ``voids.volume`` (summed over catalogues for an ensemble).
    """
    if isinstance(volume, bool) or not isinstance(
        volume, (int, float, np.integer, np.floating)
    ):
        raise TypeError(
            f"volume must be a real number, got {type(volume).__name__}"
        )
    if not volume > 0:
        raise ValueError(f"volume must be > 0, got {volume}")
    return float(volume)


# UTILS — reemplaza la función _update actual
_TYPE_UPDATERS = {
    pd.DataFrame: lambda p1, p2: pd.concat([p1, p2], ignore_index=True),
    pd.Series:    lambda p1, p2: pd.concat([p1, p2], ignore_index=True),
    np.ndarray:   lambda p1, p2: np.concatenate([p1, p2]),
    list:         lambda p1, p2: p1 + p2,
    tuple:        lambda p1, p2: p1 + p2,
}

def _update(property1, property2):
    for type_, fn in _TYPE_UPDATERS.items():
        if isinstance(property1, type_):
            return fn(property1, property2)
    raise TypeError(
        f"Tipo {type(property1).__name__!r} no soportado. "
        f"Tipos válidos: {[t.__name__ for t in _TYPE_UPDATERS]}"
    )


_SENTINEL = object()  # marcador único para "tipo no reconocido, ignorar"

def _index_sequence(value, index):
    """Index a list or tuple with an int, a slice or an iterable of ints.

    An int returns the element itself; a slice or an iterable of indices
    returns a container of the same type as *value*.
    """
    if isinstance(index, (int, np.integer, slice)):
        return value[index]
    return type(value)(value[i] for i in index)


_TYPE_INDEXERS = {
    pd.DataFrame: lambda v, idx: v.iloc[idx].reset_index(drop=True),
    pd.Series:    lambda v, idx: v.to_numpy()[idx],
    np.ndarray:   lambda v, idx: v[idx],
    list:         _index_sequence,
    tuple:        _index_sequence,  # devuelve tuple si entró tuple
}

def _index_value(value, index):
    """Indexa *value* según su tipo. Devuelve _SENTINEL si el tipo no es manejable."""
    for type_, fn in _TYPE_INDEXERS.items():
        if isinstance(value, type_):
            return fn(value, index)
    return _SENTINEL


