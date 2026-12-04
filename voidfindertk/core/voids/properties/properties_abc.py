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
from ....utils import format_outputs, validators

# =============================================================================
# METHOD
# =============================================================================


@attrs.define
class PropertiesABC(ABC):
    """Simbolizes a Void Property.

    Any void property has one rule: it is an Iterable of values, that accounts
    for a particular feature of a particular void in the catalogue.

    We restrict ourselves either way to any kind of object available in
    _SENTINEL
    which we are able to handle filtering by index.
    """

    _property: Iterable = attrs.field()

    @property
    def property(self):  # noqa: A003
        """Return the stored values of the property."""
        return self._property

    def __len__(self):
        """Return the number of elements."""
        return len(self._property)

    def __getitem__(self, index):
        """Return the value(s) of the property at ``index``."""
        result = _index_value(value=self._property, index=index)
        return result if result is not _SENTINEL else self._property[index]

    def __repr__(self) -> str:
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def _filtered_copy(self, filtered_property):
        field = next(
            f for f in attrs.fields(type(self)) if f.name == "_property"
        )
        return attrs.evolve(self, **{field.alias: filtered_property})

    def filter_by_index(self, index):
        """Filter the elements by index.

        This is the main requisite for this property: you must be able to
        filter the elements. Here index basically is a list of indices.
        """
        result = _index_value(value=self._property, index=index)
        if result is _SENTINEL:
            raise TypeError(
                f"Tipo {type(self._property).__name__!r} no soportado."
                f"Tipos válidos: {[t.__name__ for t in _TYPE_INDEXERS]}"
            )
        return self._filtered_copy(filtered_property=result)

    def update(self, new_property):
        """Append the values of another property in place.

        Parameters
        ----------
        new_property : PropertiesABC
            Property whose values are concatenated after the current ones.

        Raises
        ------
        TypeError
            If the type of the stored values is not supported.
        """
        self._property = _update(
            property1=self._property, property2=new_property._property
        )


@attrs.define
class ArrayPropertiesABC(PropertiesABC):
    """Property stored as a numpy array that behaves like one.

    ``np.asarray(prop)``, numpy functions and array attributes (``.shape``,
    ``.mean()``, ...) work on the stored array.
    """

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        object.__setattr__(self, "_property", np.asarray(self._property))

    def __getattr__(self, name: str):
        """Array attributes and methods: .shape, .mean(), .max(), ..."""
        prop = object.__getattribute__(self, "_property")
        return getattr(prop, name)

    def __array__(self, dtype=None, copy=None) -> np.ndarray:
        """Np.array(prop), np.asarray(prop), np.concatenate([prop, ...])."""
        if dtype is not None:
            return self._property.astype(dtype)
        return self._property

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        """Np.sqrt(prop), prop + 1, prop > 0, ..."""
        inputs = tuple(
            x._property if isinstance(x, ArrayPropertiesABC) else x
            for x in inputs
        )
        return getattr(ufunc, method)(*inputs, **kwargs)


@attrs.define
class NumericPropertiesABC(ArrayPropertiesABC):
    """One number per void (e.g.

    The radius), with the filters used for stacking: by range and by bins.
    """

    def filter_by_range(
        self,
        frange: Iterable,
    ) -> np.ndarray:
        """Índices de los elementos que caen en [frange[0], frange[1]]."""
        return np.where(
            (self._property >= frange[0]) & (self._property <= frange[1])
        )[0]

    def filter_by_bins(
        self,
        bins: BinArray,
    ) -> list:
        """Lista de arrays de índices, uno por bin. (n aristas → n-1 bins)."""
        return _indices_by_bins(self._property, bins)

    def __repr__(self) -> np.ndarray:
        """Return the string representation."""
        return repr(self._property)


@attrs.define
class VectorPropertiesABC(ArrayPropertiesABC):
    """One 3D vector per void, an array of shape ``(n_voids, 3)``.

    ``direction`` arguments accept ``"x"``, ``"y"``, ``"z"``, one vector
    ``(3,)`` for every void or one vector per void ``(n_voids, 3)``; they do
    not need to be unit vectors. Voids whose value is NaN (or, for
    directions, a null vector) fall in no bin.
    """

    @property
    def norm(self):
        """Modulus of each vector, shape (n_voids,)."""
        return np.linalg.norm(self._property, axis=1)

    def project(self, direction):
        """Signed component ``v . n`` along ``direction``, (n_voids,)."""
        return np.sum(self._property * _unit(direction), axis=-1)

    def cos_angle(self, direction):
        """Cosine of the angle with ``direction``, shape (n_voids,)."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.project(direction) / self.norm

    def filter_by_modulus(self, bins: BinArray, direction=None) -> list:
        """Index arrays, one per bin of the velocity modulus or component.

        Index arrays, one per bin of the modulus ``|v|`` or, with
        ``direction``, of the component ``v . n``.
        """
        values = self.norm if direction is None else self.project(direction)
        return _indices_by_bins(values, bins)

    def filter_by_direction(self, bins: BinArray, direction) -> list:
        """Index arrays, one per bin of ``mu = cos(angle with direction)``.

        Index arrays, one per bin of ``mu = cos(angle with direction)``, in
        [-1, 1].
        """
        return _indices_by_bins(self.cos_angle(direction), bins)

    def filter_by_bins(self, bins: BinArray) -> list:
        """Bins of the modulus (``stacked`` skips vector properties)."""
        return self.filter_by_modulus(bins)


# =============================================================================
# FILTER UTILS
# =============================================================================


_AXES = {"x": [1.0, 0.0, 0.0], "y": [0.0, 1.0, 0.0], "z": [0.0, 0.0, 1.0]}


def _unit(direction):
    """Unit vector(s) of ``direction``: "x"/"y"/"z", (3,) or (n, 3)."""
    if isinstance(direction, str):
        direction = _AXES[direction]
    n = np.asarray(direction, dtype=float)
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


def _indices_by_bins(values, bins):
    """Index arrays of ``values``, one per bin (n edges -> n - 1 bins)."""
    edges = np.asarray(bins)
    all_idx = np.arange(len(values))
    bucket = np.digitize(values, edges)
    return [all_idx[bucket == i] for i in range(1, len(edges))]


@attrs.define(repr=False, eq=False)
class GlobalProperties:
    """Register of the properties of a void sample (``voids.properties_``).

    Properties are registered by name and read as attributes::

        props = GlobalProperties()
        props.radius = Radius(radius=...)
        props = GlobalProperties({"radius": Radius(...), "denv": ...})
        props.radius

    Every property must have one entry per void (the same length).
    Filtering (``filter_by_index``) applies to all of them. Their bins and
    distributions are in ``voids.distribution``.

    Parameters
    ----------
    properties : dict, optional
        ``{name: property}`` to register.
    """

    _properties: dict = attrs.field(factory=dict, alias="properties")

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        given = self._properties
        object.__setattr__(self, "_properties", {})
        for name, value in given.items():
            setattr(self, name, value)

    def __getattr__(self, name):
        """Return the registered property ``name``."""
        # Only called when the normal lookup fails: registered properties.
        if name.startswith("_"):
            raise AttributeError(name)
        props = object.__getattribute__(self, "_properties")
        if name not in props:
            raise AttributeError(
                f"{type(self).__name__!r} has no property {name!r}"
            )
        return props[name]

    def __setattr__(self, name, value):
        """Register a property, or set a private attribute.

        Raises
        ------
        ValueError
            If the property length differs from the registered ones.
        """
        if name.startswith("_"):
            object.__setattr__(self, name, value)
            return
        validators.isinstance_of(
            value=value, obj=NumericPropertiesABC | PropertiesABC
        )
        if self._properties and len(self) != len(value):
            raise ValueError(
                "The input array must be same length as the other "
                "registered properties."
            )
        self._properties[name] = value

    def __len__(self):
        """Return the number of elements."""
        values = list(self._properties.values())
        return len(values[0]) if values else 0

    def __repr__(self):
        """Return the string representation."""
        names = ", ".join(self._properties)
        return f"<GlobalProperties: {names}>"

    @property
    def to_dict(self):
        """``{name: property}`` of the registered properties."""
        return dict(self._properties)

    # FILTER / UPDATE =========================================================

    def filter_by_index(self, index):
        """Sub-sample with the voids in ``index``."""
        validators.isinstance_of(value=index, obj=(np.ndarray, list, tuple))

        new = GlobalProperties()
        new._properties.update(
            {
                key: value.filter_by_index(index=index)
                for key, value in self._properties.items()
            }
        )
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
        self_keys = set(self.to_dict.keys())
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
    pd.Series: lambda p1, p2: pd.concat([p1, p2], ignore_index=True),
    np.ndarray: lambda p1, p2: np.concatenate([p1, p2]),
    list: lambda p1, p2: p1 + p2,
    tuple: lambda p1, p2: p1 + p2,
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
    pd.Series: lambda v, idx: v.to_numpy()[idx],
    np.ndarray: lambda v, idx: v[idx],
    list: _index_sequence,
    tuple: _index_sequence,  # devuelve tuple si entró tuple
}


def _index_value(value, index):
    """Index *value* by its type.

    Returns _SENTINEL if the type can not be handled.
    """
    for type_, fn in _TYPE_INDEXERS.items():
        if isinstance(value, type_):
            return fn(value, index)
    return _SENTINEL
