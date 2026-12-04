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


"""Input/output module.

Contents
--------
to_pickle, load_from_pickle, read_table
    Legacy helpers.
RawSource, read_centers, read_columns
    Load one ``VoidsSingle`` (``core/voids/periodic.py``) from raw files: a
    tracer table (read with :func:`read_table`) and a void-center table
    (x, y, z).
raw_ensemble
    Build a ``VoidsEnsemble`` from lists of tracer / center paths.
save_ensemble, read_ensemble
    Persist an ensemble as a directory with ``manifest.json`` (sources,
    member info, property metadata) and ``arrays.npz`` (selections and
    property arrays). No pickle is used, so saved ensembles do not depend on
    how the classes are defined.
"""

# =============================================================================
# IMPORTS
# =============================================================================
import importlib
import json
import os
import pathlib
import pickle

import attrs

import numpy as np

import pandas as pd

from .core import catalogue
from .core.catalogue import VFTKCosmology
from .core.voids.framework_info import FrameworkInfo
from .core.voids.periodic import MemberInfo, VoidsEnsemble, VoidsSingle
from .core.voids.properties import GlobalProperties
from .core.voids.properties.properties_abc import PropertiesABC
from .utils import validators

# =============================================================================
# FUNCTIONS
# =============================================================================


def to_pickle(obj, path_or_flag):
    """Saves object to pickle binary.

    Parameters
    ----------
        obj : any
            Object to be saved as binary.
        path_or_flag : str or bool
            If type(path_or_flag) is str then saves object to a path.
            If type(path_or_flag) is bool then saves object to current dir.
    """
    if path_or_flag:
        if isinstance(path_or_flag, (str, os.PathLike)):
            fname = path_or_flag
        else:
            fname = f"{obj.__class__.__name__}.pkl"

    with open(file=fname, mode="wb") as file:
        pickle.dump(obj=obj, file=file)


def load_from_pickle(filename):
    """Loads Void data from filename.

    Parameters
    ----------
        filename : file location of the pickle object (.pkl)

    Returns
    -------
        object : The pickled object (e.g. a legacy
        ``voidfindertk.core.voids.survey.Voids``).
    """
    with open(filename, "rb") as f:
        return pickle.load(f)


def read_table(
    path_or_buffer: pathlib.Path | str | pd.DataFrame,
    name: str,
    cosmo: catalogue.cosmology.VFTKCosmology,
    **kwargs,
):
    """Read a tracer table into a ``Catalogue``.

    Parameters
    ----------
    path_or_buffer : pathlib.Path, str or pandas.DataFrame
        File read with ``pandas.read_table`` (``header=None``), or a
        DataFrame, which is copied.
    name : str
        Name of the catalogue.
    cosmo : VFTKCosmology
        Cosmology of the catalogue.
    **kwargs
        Passed to ``pandas.read_table`` (``sep`` defaults to whitespace).
        Not used for a DataFrame.

    Returns
    -------
    Catalogue

    Raises
    ------
    TypeError
        If an argument has the wrong type.
    """
    kwargs.setdefault("sep", r"\s+")
    validators.isinstance_of(
        value=path_or_buffer,
        obj=pathlib.Path | str | pd.DataFrame,
        name="path_or_buffer",
    )
    validators.isinstance_of(value=name, obj=str, name="name")
    validators.isinstance_of(
        value=cosmo, obj=catalogue.cosmology.VFTKCosmology, name="cosmo"
    )

    # handle DataFrame input
    if isinstance(path_or_buffer, pd.DataFrame):
        data = path_or_buffer.copy()
        return catalogue.Catalogue(data=data, cosmo=cosmo, name=name)

    else:
        data = pd.read_table(path_or_buffer, **kwargs, header=None)
        return catalogue.Catalogue(data=data, cosmo=cosmo, name=name)


# =============================================================================
# CONSTANTS
# =============================================================================

MANIFEST_NAME = "manifest.json"
ARRAYS_NAME = "arrays.npz"
FORMAT_NAME = "vftk-ensemble"
FORMAT_VERSION = 1

# Defaults for the void-center table: first three columns, separated by
# commas and/or whitespace, '#' starts a comment.
_CENTERS_DEFAULTS = {
    "sep": r"[\s,]+",
    "engine": "python",
    "header": None,
    "comment": "#",
    "usecols": [0, 1, 2],
}


# =============================================================================
# RAW SOURCE
# =============================================================================


def _path_converter(path):
    return pathlib.Path(path).expanduser().resolve()


def _optional_columns(value):
    return None if value is None else tuple(value)


def _dict_converter(value):
    return {} if value is None else dict(value)


def read_centers(path, **kwargs):
    """Read void centers (x, y, z) from a text table.

    By default the first three columns are used, separated by commas and/or
    whitespace, with ``#`` comments. Any ``pandas.read_csv`` argument can be
    passed to override those defaults (e.g. ``usecols=[1, 2, 3]``,
    ``skiprows=1``).

    Returns
    -------
    numpy.ndarray, shape (n_voids, 3)
    """
    options = {**_CENTERS_DEFAULTS, **kwargs}
    data = pd.read_csv(path, **options).to_numpy(dtype=float)
    if data.ndim != 2 or data.shape[1] != 3:
        raise ValueError(
            f"Centers file {path} must give 3 columns (x, y, z), got shape "
            f"{data.shape}. Adjust 'usecols' in centers_kwargs."
        )
    return data


def read_columns(path, columns, **kwargs):
    """Read named columns of a text table (e.g. extra void properties).

    Parameters
    ----------
    path : path
    columns : dict of str -> column label
        ``{name: column}``, e.g. ``{"radius": 3}``.
    **kwargs
        ``pandas.read_csv`` arguments, with the same defaults as
        :func:`read_centers` (``usecols`` is set from ``columns``).

    Returns
    -------
    dict of str -> numpy.ndarray
    """
    if not columns:
        return {}
    labels = list(columns.values())
    options = {**_CENTERS_DEFAULTS, **kwargs, "usecols": labels}
    data = pd.read_csv(path, **options)
    return {name: data[label].to_numpy() for name, label in columns.items()}


@attrs.define(frozen=True)
class RawSource:
    """Recipe to load one ``VoidsSingle`` from raw text files.

    Parameters
    ----------
    tracers : path
        Tracer table, read with ``voidfindertk.io.read_table``.
    centers : path
        Void-center table (x, y, z), read with :func:`read_centers`.
    box_size : float
        Side of the periodic box.
    cosmo : VFTKCosmology
        Cosmology passed to ``read_table``. Not saved in the manifest: give
        it again to :func:`read_ensemble`.
    method : str, optional
        Void finder that produced the centers.
    name : str, optional
        Box name; defaults to the tracer file name.
    xyz : sequence of 3 column labels, default (0, 1, 2)
        Tracer position columns. With ``header=None`` (what ``read_table``
        uses) columns are integers; with ``names=[...]`` in
        ``tracers_kwargs`` they are those names.
    v_xyz : sequence of 3 column labels, optional
        Tracer velocity columns.
    mass : column label, optional
        Tracer mass column.
    tracers_kwargs : dict, optional
        Extra arguments for ``read_table`` (e.g. ``sep=","``). Do not pass
        ``header``: ``read_table`` always uses ``header=None``.
    centers_kwargs : dict, optional
        Extra arguments for :func:`read_centers`.
    extra_columns : dict of str -> column label, optional
        Other columns of the centers file to keep in ``extra_``, e.g.
        ``{"radius": 3}``. Only the columns given here are read. Columns
        named like a property (``radius``, ``denv``) become that property
        when the catalogue is built (see ``apply_default_framework``).

    Notes
    -----
    Paths are stored as absolute paths.
    """

    tracers: pathlib.Path = attrs.field(converter=_path_converter)
    centers: pathlib.Path = attrs.field(converter=_path_converter)
    box_size: float = attrs.field(converter=float)
    cosmo: VFTKCosmology = attrs.field(eq=False, repr=False)
    method: str = attrs.field(default="unknown", converter=str)
    name: str | None = attrs.field(default=None)
    xyz: tuple = attrs.field(default=(0, 1, 2), converter=tuple)
    v_xyz: tuple | None = attrs.field(
        default=None, converter=_optional_columns
    )
    mass: object = attrs.field(default=None)
    tracers_kwargs: dict = attrs.field(factory=dict, converter=_dict_converter)
    centers_kwargs: dict = attrs.field(factory=dict, converter=_dict_converter)
    extra_columns: dict = attrs.field(factory=dict, converter=_dict_converter)

    @extra_columns.validator
    def _check_extra_columns(self, attribute, value):
        for name in value:
            if not isinstance(name, str) or not name.isidentifier():
                raise ValueError(
                    f"extra_columns names must be valid identifiers, "
                    f"got {name!r}"
                )

    @box_size.validator
    def _check_box_size(self, attribute, value):
        if not value > 0:
            raise ValueError(f"box_size must be > 0, got {value}")

    @cosmo.validator
    def _check_cosmo(self, attribute, value):
        if not isinstance(value, VFTKCosmology):
            raise TypeError(
                f"cosmo must be a VFTKCosmology, got {type(value).__name__}"
            )

    @xyz.validator
    def _check_xyz(self, attribute, value):
        if len(value) != 3:
            raise ValueError(f"xyz must have 3 columns, got {value}")

    @v_xyz.validator
    def _check_v_xyz(self, attribute, value):
        if value is not None and len(value) != 3:
            raise ValueError(f"v_xyz must have 3 columns, got {value}")

    @tracers_kwargs.validator
    def _check_tracers_kwargs(self, attribute, value):
        if "header" in value:
            raise ValueError(
                "'header' cannot be set: read_table always uses header=None."
                " Use 'skiprows' and 'names' instead."
            )

    def load(self):
        """Read both files and return a ``VoidsSingle`` (no properties)."""
        catalogue = read_table(
            str(self.tracers),
            name=self.name or self.tracers.stem,
            cosmo=self.cosmo,
            **self.tracers_kwargs,
        )
        box = catalogue.to_box(
            size=self.box_size,
            xyz=list(self.xyz),
            v_xyz=None if self.v_xyz is None else list(self.v_xyz),
            mass=self.mass,
        )
        centers = read_centers(self.centers, **self.centers_kwargs)
        extra = read_columns(
            self.centers, self.extra_columns, **self.centers_kwargs
        )
        return VoidsSingle(
            method=self.method,
            box=box,
            centers_=centers,
            extra_=extra,
        )

    # ---- manifest -------------------------------------------------------
    def to_manifest(self):
        """JSON-serialisable description (without ``cosmo``)."""
        data = {
            "kind": "raw",
            "tracers": str(self.tracers),
            "centers": str(self.centers),
            "box_size": self.box_size,
            "method": self.method,
            "name": self.name,
            "xyz": list(self.xyz),
            "v_xyz": None if self.v_xyz is None else list(self.v_xyz),
            "mass": self.mass,
            "tracers_kwargs": self.tracers_kwargs,
            "centers_kwargs": self.centers_kwargs,
            "extra_columns": self.extra_columns,
        }
        json.dumps(data)
        return data

    @classmethod
    def from_manifest(cls, data, cosmo):
        """Build a ``RawSource`` from the output of :meth:`to_manifest`.

        Parameters
        ----------
        data : dict
            Manifest entry; its ``kind`` must be ``"raw"``.
        cosmo : VFTKCosmology
            Cosmology (not stored in the manifest).

        Returns
        -------
        RawSource

        Raises
        ------
        ValueError
            If ``kind`` is not ``"raw"``.
        """
        data = dict(data)
        kind = data.pop("kind")
        if kind != "raw":
            raise ValueError(f"Unknown source kind {kind!r}")
        return cls(cosmo=cosmo, **data)


# =============================================================================
# BUILD
# =============================================================================


def raw_ensemble(tracers, centers, *, box_size, cosmo, **source_kwargs):
    """Build a ``VoidsEnsemble`` from raw files.

    Parameters
    ----------
    tracers, centers : sequence of paths
        One tracer table and one center table per member, in the same order.
    box_size : float or sequence of float
        Box side, shared by all members or one per member.
    cosmo : VFTKCosmology
    **source_kwargs
        Passed to every :class:`RawSource` (``method``, ``xyz``,
        ``tracers_kwargs``, ``centers_kwargs``, ...).

    Notes
    -----
    Every member is read once, one at a time, to record its size. Save the
    result with :func:`save_ensemble` so this is not repeated.
    """
    tracers, centers = list(tracers), list(centers)
    if len(tracers) != len(centers):
        raise ValueError(
            f"Got {len(tracers)} tracer files and {len(centers)} center "
            "files; they must match one to one."
        )
    if np.ndim(box_size) == 0:
        box_size = [box_size] * len(tracers)
    elif len(box_size) != len(tracers):
        raise ValueError(
            f"box_size has {len(box_size)} values for {len(tracers)} members."
        )
    sources = [
        RawSource(
            tracers=t, centers=c, box_size=size, cosmo=cosmo, **source_kwargs
        )
        for t, c, size in zip(tracers, centers, box_size)
    ]
    return VoidsEnsemble.from_sources(sources)


# =============================================================================
# SAVE / READ
# =============================================================================


def save_ensemble(ensemble, directory):
    """Save an ensemble to ``directory`` (created if needed).

    Writes ``manifest.json`` and ``arrays.npz``. Only light data is written:
    source descriptions, member info, selections and properties. The raw
    files are referenced, not copied.

    Properties are saved generically from their ``attrs`` init fields:
    numeric arrays go to ``arrays.npz`` and scalars to the manifest. A
    property with any other kind of field (e.g. object arrays) raises
    ``TypeError``.
    """
    if not isinstance(ensemble, VoidsEnsemble):
        raise TypeError(
            f"Expected a VoidsEnsemble, got {type(ensemble).__name__}"
        )
    directory = pathlib.Path(directory)

    arrays = {}
    members = []
    for i, (src, inf, sel) in enumerate(
        zip(ensemble.sources, ensemble.info, ensemble.selection)
    ):
        if not hasattr(src, "to_manifest"):
            raise TypeError(
                f"Member {i} ({type(src).__name__}) cannot be saved; only "
                "file-based sources (RawSource) can."
            )
        arrays[f"selection_{i}"] = sel
        members.append(
            {"source": src.to_manifest(), "info": attrs.asdict(inf)}
        )

    properties = {
        name: _property_to_manifest(name, prop, arrays)
        for name, prop in ensemble.properties_.to_dict.items()
    }

    manifest = {
        "format": FORMAT_NAME,
        "version": FORMAT_VERSION,
        "members": members,
        "properties": properties,
        "framework": ensemble.framework.to_dict(),
    }

    directory.mkdir(parents=True, exist_ok=True)
    np.savez(directory / ARRAYS_NAME, **arrays)
    with open(directory / MANIFEST_NAME, "w") as f:
        json.dump(manifest, f, indent=2)
    return directory


def read_ensemble(directory, cosmo):
    """Read an ensemble saved with :func:`save_ensemble`. Loads no box.

    Parameters
    ----------
    directory : path
    cosmo : VFTKCosmology
        Cosmology for the members (it is not stored in the manifest).
    """
    directory = pathlib.Path(directory)
    with open(directory / MANIFEST_NAME) as f:
        manifest = json.load(f)
    if manifest.get("format") != FORMAT_NAME:
        raise ValueError(f"{directory} is not a saved VoidsEnsemble.")
    if manifest.get("version") != FORMAT_VERSION:
        raise ValueError(
            f"Unsupported ensemble format version {manifest.get('version')}"
        )

    with np.load(directory / ARRAYS_NAME, allow_pickle=False) as npz:
        arrays = {key: npz[key] for key in npz.files}

    sources, info, selection = [], [], []
    for i, member in enumerate(manifest["members"]):
        sources.append(RawSource.from_manifest(member["source"], cosmo=cosmo))
        info.append(MemberInfo(**member["info"]))
        selection.append(arrays[f"selection_{i}"])

    properties = GlobalProperties()
    for name, meta in manifest["properties"].items():
        setattr(properties, name, _property_from_manifest(meta, arrays))

    return VoidsEnsemble(
        sources=sources,
        info=info,
        selection=selection,
        properties_=properties,
        framework=FrameworkInfo(**manifest["framework"]),
    )


# =============================================================================
# PROPERTY (DE)SERIALISATION
# =============================================================================


def _is_json_scalar(value):
    return value is None or isinstance(value, (bool, int, float, str))


def _as_ragged(value):
    """A list/tuple of numeric arrays (one per void) as a list of arrays.

    Rows may differ in length (first axis) but not in their other axes:
    e.g. index arrays (Tracers) or (k, 3) vertex arrays (Geometry).
    Returns None when ``value`` is not such a sequence.
    """
    if not isinstance(value, (list, tuple)):
        return None
    rows = [np.asarray(v) for v in value]
    numeric = all(
        r.ndim >= 1 and (r.size == 0 or r.dtype.kind in "biuf") for r in rows
    )
    if not numeric or len({r.shape[1:] for r in rows}) > 1:
        return None
    # Empty rows (e.g. ``[]``, float by default) take the dtype of the rest
    filled = [r.dtype for r in rows if r.size]
    dtype = np.result_type(*filled) if filled else np.int64
    return [r.astype(dtype) for r in rows]


def _property_to_manifest(name, prop, arrays):
    """Describe a property for the manifest; its arrays go to ``arrays``."""
    return _object_to_manifest(prop, f"property_{name}", arrays, name)


def _object_to_manifest(obj, prefix, arrays, label):
    """Describe a voidfindertk ``attrs`` object field by field.

    Numeric arrays go to ``arrays`` (keys starting with ``prefix``),
    scalars to the manifest, lists of numeric arrays (one per void) as
    values + offsets, and nested voidfindertk ``attrs`` objects (e.g.
    ``DeltaEnv.entropy_analysis``) recursively.
    """
    cls = type(obj)
    if not cls.__module__.startswith("voidfindertk.") or not attrs.has(cls):
        raise TypeError(
            f"{label!r} ({cls.__name__}) is not a voidfindertk attrs class "
            "and cannot be saved."
        )
    meta = {
        "module": cls.__module__,
        "class": cls.__qualname__,
        "arrays": {},
        "ragged": {},
        "objects": {},
        "scalars": {},
    }
    for field in attrs.fields(cls):
        if not field.init:
            continue
        key = field.alias
        value = getattr(obj, field.name)
        if isinstance(value, np.generic):
            value = value.item()
        if isinstance(value, np.ndarray) and value.dtype.kind in "biuf":
            array_key = f"{prefix}_{key}"
            arrays[array_key] = value
            meta["arrays"][key] = array_key
        elif _is_json_scalar(value):
            meta["scalars"][key] = value
        elif (rows := _as_ragged(value)) is not None:
            # One array per void, of variable length (e.g. Tracers):
            # stored as the concatenated values plus row offsets.
            values_key = f"{prefix}_{key}_values"
            offsets_key = f"{prefix}_{key}_offsets"
            arrays[values_key] = (
                np.concatenate(rows) if rows else np.empty(0, dtype=np.int64)
            )
            arrays[offsets_key] = np.concatenate(
                ([0], np.cumsum([len(r) for r in rows]))
            ).astype(np.int64)
            meta["ragged"][key] = {
                "values": values_key,
                "offsets": offsets_key,
            }
        elif attrs.has(type(value)):
            meta["objects"][key] = _object_to_manifest(
                value, f"{prefix}_{key}", arrays, f"{label}.{key}"
            )
        else:
            raise TypeError(
                f"{label!r}: field {key!r} of type {type(value).__name__} "
                "cannot be saved (only numeric arrays, lists of numeric "
                "arrays, scalars and voidfindertk attrs objects are "
                "supported)."
            )
    return meta


def _property_from_manifest(meta, arrays):
    return _object_from_manifest(meta, arrays, base=PropertiesABC)


def _object_from_manifest(meta, arrays, base=None):
    module = meta["module"]
    if not module.startswith("voidfindertk."):
        raise ValueError(f"Refusing to import from {module!r}")
    cls = importlib.import_module(module)
    for part in meta["class"].split("."):
        cls = getattr(cls, part)
    if not (isinstance(cls, type) and attrs.has(cls)):
        raise TypeError(f"{meta['class']} is not a voidfindertk attrs class")
    if base is not None and not issubclass(cls, base):
        raise TypeError(f"{meta['class']} is not a void property class")
    kwargs = dict(meta["scalars"])
    kwargs.update({k: arrays[v] for k, v in meta["arrays"].items()})
    for key, ref in meta.get("ragged", {}).items():
        values, offsets = arrays[ref["values"]], arrays[ref["offsets"]]
        kwargs[key] = [
            values[offsets[i] : offsets[i + 1]]
            for i in range(len(offsets) - 1)
        ]
    for key, nested in meta.get("objects", {}).items():
        kwargs[key] = _object_from_manifest(nested, arrays)
    return cls(**kwargs)
