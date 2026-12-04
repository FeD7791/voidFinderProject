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


"""ABC for Void Search."""

# =============================================================================
# IMPORTS
# =============================================================================

import copy
import datetime
import os
import pathlib
import pickle
import random
import shutil
import string
import tempfile
from abc import ABC, abstractmethod
from functools import wraps

import attr

import numpy as np

from ..catalogue import Box, Catalogue
from ..voids.periodic import VoidsSingle
from ...environments import Apptainer, FileImages, Host
from ...utils import validators

# =============================================================================
# DECORATORS UTILS
# =============================================================================


def deepcopy_args(func):
    """Performs a deepcopy of the input arguments of func.

    Args:
        func:This is meant to be the preprocess method of void finder class.

    Returns
    -------
        Will return but with its arguments replaced by a deepcopy.
    """

    @wraps(func)
    def wrapper(*args, **kwargs):
        # we do not copy self
        args = (args[0],) + copy.deepcopy(args[1:])
        kwargs = copy.deepcopy(kwargs)
        return func(*args, **kwargs)

    wrapper.__isabstractmethod__ = getattr(func, "__isabstractmethod__", False)

    return wrapper


VOID_FINDER_MODELS = {
    "BoxSparkling": FileImages.sparkling_001,
    "RevolverVoxelVoidFinder": FileImages.revolver_001,
    "EpaillasVF": FileImages.epaillasvf_001,
    "PyliansVoidFinder": FileImages.pylians_001,
    "SVFPopCorn": FileImages.popcorn_001,
    "PopCorn": FileImages.popcorn_001,
    "ZobovVF": FileImages.zobov_001,
    "RevolverZobovVoidFinder": FileImages.revolver_001,
    "SurveySparkling": FileImages.sparkling_001,
    "AVISM": FileImages.avism_001,
    "VersusVoidFinder": FileImages.versus_001,
}

# =============================================================================
# IMPORTS
# =============================================================================


@attr.define
class VoidFinderABC(ABC):
    """Abstract base class for finding voids in a given box.

    This class defines the minimal interface for void finding algorithms.
    It does not manage working directories or file I/O. For algorithms
    that require file-based operations, use FileBasedVoidFinderABC instead.

    This class is suitable for:
    - Pure Python implementations that work entirely in memory
    - Algorithms that don't need to persist intermediate results
    - Custom implementations that manage their own I/O

    See Also
    --------
    FileBasedVoidFinderABC : Base class for void finders that work with files
    """

    # Environment
    _env: Apptainer | Host | None = attr.field(
        default=None, alias="environment", validator=validators.attrs_validator
    )

    @property
    def env(self):
        """Return the ``env`` attribute."""
        return self._env

    def __init_subclass__(cls, **kwargs):
        """Automatically decorate subclass implementations of ``preprocess``.

        This method is called automatically by Python when a new subclass of
        :class:`VoidFinderABC` is created. If the subclass defines its own
        ``preprocess`` method, that method is automatically wrapped with the
        :func:`deepcopy_args` decorator.

        The method only checks the attributes defined directly in the subclass
        through ``cls.__dict__``. Therefore, an inherited ``preprocess``
        method is
        not wrapped again. This prevents the same method from being decorated
        multiple times along the inheritance hierarchy.

        Parameters
        ----------
        cls : type
            The subclass being created. This is the class object itself, not an
            instance of the class.
        **kwargs
            Additional keyword arguments passed during subclass creation. These
            arguments are forwarded to the parent implementation of
            ``__init_subclass__``.

        Notes
        -----
        The automatic decoration is equivalent to explicitly writing

        ``@deepcopy_args``

        above the ``preprocess`` implementation in every subclass.

        For example, the following subclass:

        >>> class MyVoidFinder(VoidFinderABC):
        ...     def preprocess(self, box):
        ...         return box

        is automatically transformed so that its ``preprocess`` method behaves
        as if it had been defined as:

        >>> class MyVoidFinder(VoidFinderABC):
        ...     @deepcopy_args
        ...     def preprocess(self, box):
        ...         return box

        Only methods defined directly by the subclass are considered. If a
        subclass does not override ``preprocess``, the inherited implementation
        is left unchanged.

        See Also
        --------
        deepcopy_args : Decorator that deep-copies positional and keyword
            arguments before calling the wrapped function.
        """
        super().__init_subclass__(**kwargs)

        for name in ("preprocess",):
            method = cls.__dict__.get(name)

            if method is not None:
                setattr(cls, name, deepcopy_args(method))

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        if self._env is None:
            class_name = type(self).__name__
            if class_name in VOID_FINDER_MODELS:
                self._env = Apptainer(image=VOID_FINDER_MODELS[class_name])
                self._env.image.get_image()
            else:
                raise NotImplementedError()

    def find(self, box, box_copy=False):
        """Find voids in the provided box.

        Parameters
        ----------
        box : object
            The input data structure representing the box of tracers in which
            voids are to be found.
        box_copy : bool, optional
            Whether to copy the box before preprocessing it. Default is False.

        Returns
        -------
        VoidsSingle
            The voids found: centers, the box and the raw finder output in
            ``extra_`` (tracers in voids as ``extra_.tracers``).
        """
        procesed_box = self.preprocess(box)
        model_find_parameters = self.model_find(procesed_box)
        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters
        )

        return _voids_single(
            method=type(self).__name__,
            box=procesed_box.copy() if box_copy else procesed_box,
            tracers_in_voids=tracers_in_voids,
            centers=centers,
            extra=extra,
        )

    @deepcopy_args
    @abstractmethod
    def preprocess(self, box):
        """Preprocess the input box if needed.

        Parameters
        ----------
        box : object
            The input data structure to preprocess.

        Returns
        -------
        preprocess_parameters : object
            Returns Box object with procesed parameters.
        """
        pass  # pragma: no cover

    @abstractmethod
    def model_find(self, procesed_box):
        """Execute the search for voids in the Box.

        Parameters
        ----------
        procesed_box : object
            Box object resulting from the preprocessing step.

        Returns
        -------
        model_find_parameters : object
            The parameters resulting from the model finding process.
        """
        pass  # pragma: no cover

    @abstractmethod
    def build_voids(self, model_find_parameters):
        """Build voids from the model find parameters.

        Parameters
        ----------
        model_find_parameters : object
            The parameters resulting from the model finding process.

        Returns
        -------
        tracers_in_voids : object
            Information about tracers within the identified voids.
        centers : object
            The centers of the identified voids.
        extra : object
            Any additional information generated during void construction.
        """
        pass  # pragma: no cover


@attr.define
class FileBasedVoidFinderABC(VoidFinderABC):
    """Abstract base class for file-based void finding algorithms.

    This class extends VoidFinderABC to add working directory management
    and file I/O capabilities. It is designed for algorithms that:
    - Call external commands/binaries that require file input/output
    - Need to persist intermediate results to disk
    - Generate output files that can be recovered later

    This class is suitable for:
    - Wrappers around external void finding tools (ZOBOV, Sparkling, etc.)
    - Algorithms that work with large datasets requiring disk storage
    - Tools that need to preserve intermediate computation steps

    Parameters
    ----------
    workdir : str, optional
        Path to the working directory. In this directory, subdirectories
        run_work_dir are going to be created. Each run_work_dir will have
        a particular run of a model. If None, a temporary directory is created.
    run_work_dir : str, optional
        Name of the run_work_dir used to store this particular search.
        If None the name is generated under a particular random suffix to
        distinguish this run_work_dir from other inside workdir.
    workdir_clean : bool, optional
        Whether to clean or not the run_work_dir, this meaning erase all
        its contents. Default is False.

    Attributes
    ----------
    full_run_workdir : pathlib.Path
        Full path to the run_work_dir (workdir/run_work_dir).

    See Also
    --------
    VoidFinderABC : Base class for all void finders
    """

    # Path to working directory
    _workdir = attr.field(default=None, alias="workdir")
    # Path to run_work_dir
    _run_work_dir = attr.field(default=None, alias="run_work_dir")
    # Full run workdirL workdir/run_work_dir
    _full_run_workdir = attr.field(alias="full_run_workdir", init=False)
    # Whether to clean or not the working directory
    _workdir_clean = attr.field(default=False, alias="workdir_clean")

    def __attrs_post_init__(self):
        """Post init Method."""
        super().__attrs_post_init__()
        # Create a workdir
        self._workdir = pathlib.Path(
            tempfile.mkdtemp(prefix=f"vftk_{type(self).__name__}_")
            if self._workdir is None
            else pathlib.Path(os.path.abspath(self._workdir))
        )

        # Create the run working directory
        if self._run_work_dir is None:
            self._run_work_dir = self._create_run_work_dir()
        else:
            # Create directory if does not exists
            directory = self._workdir / self._run_work_dir
            directory.mkdir(exist_ok=True)
        # Generate final full_run_workdir
        self._full_run_workdir = self._workdir / self._run_work_dir

    @property
    def workdir_clean(self):
        """Return whether to clean up the working directory on deletion."""
        return self._workdir_clean

    @property
    def run_work_dir(self):
        """Returns the run working directory path."""
        return self._run_work_dir

    @property
    def workdir(self):
        """Returns the working directory path."""
        return self._workdir

    @property
    def full_run_workdir(self):
        """Returns the working directory path."""
        return self._full_run_workdir

    def _save_box(self, box, filename="box.pkl"):
        """Save the box (with its cosmology) in the run work directory.

        It is saved by :meth:`find` before running the void finder, so the
        box can be recovered later by :meth:`_load_box`.

        Parameters
        ----------
        box : Box
            Box to save, usually the output of ``preprocess``.
        filename : str, optional
            Name of the pickle file inside the run work directory.
        """
        box.to_pickle(self._full_run_workdir / filename)

    def _load_box(self, filename="box.pkl"):
        """Load the box saved by :meth:`_save_box`.

        Used by ``_recover_files`` implementations when no box is given.

        Parameters
        ----------
        filename : str, optional
            Name of the pickle file inside the run work directory.

        Returns
        -------
        Box
            The box saved before running the void finder, including its
            cosmology.
        """
        with open(self._full_run_workdir / filename, "rb") as f:
            return pickle.load(f)

    def _save_voids(self, voids):
        """Save ``voids`` as ``<ClassName>.pkl`` in the run work directory."""
        filename = self._full_run_workdir / f"{type(self).__name__}.pkl"
        with open(filename, "wb") as f:
            pickle.dump(voids, f)

    @abstractmethod
    def _recover_files(self):
        """Recover void data from existing files.

        This method must be implemented by subclasses to handle their
        specific file formats and data structures.

        Returns
        -------
        tuple
            A tuple containing (tracers_in_voids, centers, extra, box)
        """

    # Run_workdir
    def _create_run_work_dir(self):
        """Create and returns a unique temporary working directory.

        Returns
        -------
        pathlib.Path
            The path to the created working directory.
        """
        # Create a safe timestamp
        timestamp = datetime.datetime.now().strftime("%Y%m%dT%H%M%S")

        # Add a short random suffix to ensure uniqueness
        rand_suffix = "".join(
            random.choices(string.ascii_lowercase + string.digits, k=6)
        )

        # Create the full directory path

        safe_dirname = f"{type(self).__name__}_{timestamp}_{rand_suffix}"
        run_workdir = self._workdir / safe_dirname

        # Now mkdir should never fail due to collision
        run_workdir.mkdir(parents=True, exist_ok=False)

        return run_workdir

    # Directory Cleaner
    def __del__(self):
        """Workdir Cleaner.

        Destructor that cleans up the temporary working directory
        if workdir_clean is True.
        """
        if self._workdir_clean:
            shutil.rmtree(self._full_run_workdir, ignore_errors=True)

    def build_from_existing_files(self, to_pickle=False, **params):
        """Reconstruct voids from previously saved files.

        This method recovers void data from existing output files generated by
        a previous void finding run and reconstructs a VoidsSingle object.
        It is particularly useful for:
        - Recovering results without re-running the entire void finding process
        - Analyzing results from interrupted or completed runs
        - Sharing results without sharing the original data

        Parameters
        ----------
        to_pickle : bool, optional
            Whether to save the reconstructed VoidsSingle object as a pickle
            file
            in the working directory. Default is False.
        **params : dict
            Additional parameters passed to the `_recover_files` method.
            These parameters are implementation-specific and depend on the
            concrete subclass being used.

        Returns
        -------
        VoidsSingle
            The reconstructed voids: ``method``, ``box``, ``centers_`` and
            ``extra_`` (tracers in voids as ``extra_.tracers``).

        Raises
        ------
        FileNotFoundError
            If the required files for reconstruction cannot be found in the
            working directory.
        ValueError
            If the recovered data is incomplete or malformed.

        Notes
        -----
        - This method relies on the `_recover_files` abstract method which
        must be implemented by concrete subclasses to handle their specific
        file formats and data structures.
        - The working directory should contain the output files from a previous
        run of the same void finding method.
        - When `to_pickle=True`, the method saves the VoidsSingle object
          using the
        naming convention: `{MethodName}.pkl` in the working directory.

        Examples
        --------
        >>> # Reconstruct voids without saving to pickle
        >>> finder = SomeVoidFinder(workdir="/path/to/previous/run")
        >>> voids = finder.build_from_existing_files()
        >>>
        >>> # Reconstruct and save to pickle with additional parameters
        >>> voids = finder.build_from_existing_files(
        ...     to_pickle=True,
        ...     file_format="hdf5",
        ...     compression=True
        ... )
        >>>
        >>> # Access the reconstructed void data
        >>> print(f"Found {len(voids.centers_)} voids")
        >>> print(f"Method used: {voids.method}")

        See Also
        --------
        find : Run the complete void finding process from scratch
        _recover_files : Abstract method for file recovery (subclass-specific)
        voidfindertk.load_from_pickle : Load the saved VoidsSingle

        Implementation Details
        ----------------------
        The method follows this workflow:
        1. Calls `_recover_files(**params)` to load data from files
        2. Constructs a VoidsSingle object with the recovered data
        3. Optionally saves the VoidsSingle object as a pickle file
        4. Returns the reconstructed VoidsSingle object

        The `_recover_files` method must return a tuple containing:
        - tracers_in_voids: Tracer information within each void
        - centers: Void center coordinates
        - extra: Additional void properties
        - box: The original box data structure
        """
        tracers_in_voids, centers, extra, box = self._recover_files(**params)

        voids = _voids_single(
            method=type(self).__name__,
            box=box,
            tracers_in_voids=tracers_in_voids,
            centers=centers,
            extra=extra,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            self._save_voids(voids)

        return voids

    def find(self, box, box_copy=False, to_pickle=True):
        """Find voids in the provided box.

        This method extends the base find() method to add support for
        saving results to pickle files and cleaning up temporary directories.

        Parameters
        ----------
        box : object
            The input data structure representing the box of tracers in which
            voids are to be found.
        box_copy : bool, optional
            Whether to copy the box before preprocessing it. Default is False.
        to_pickle : bool, optional
            Whether to save the VoidsSingle object as a pickle file in the
            working
            directory. Default is True.

        Returns
        -------
        VoidsSingle
            The voids found: centers, the box and the raw finder output in
            ``extra_`` (tracers in voids as ``extra_.tracers``).
        """
        if not isinstance(box, Box):
            raise ValueError(
                f"Input box should be type Box, found {type(box)}"
            )

        procesed_box = self.preprocess(box)
        # Saved before running so it can be recovered by _load_box
        self._save_box(procesed_box)
        model_find_parameters = self.model_find(procesed_box)
        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters
        )

        voids = _voids_single(
            method=type(self).__name__,
            box=procesed_box.copy() if box_copy else procesed_box,
            tracers_in_voids=tracers_in_voids,
            centers=centers,
            extra=extra,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            self._save_voids(voids)

        self.__del__()
        return voids


@attr.define
class SurveyVoidFinder(FileBasedVoidFinderABC):
    """Base class for file based void finders that run on surveys."""

    def find(self, catalogue, randoms, to_pickle=True):
        """Find voids in a survey catalogue with its randoms.

        Positions are displaced so that catalogue, randoms and void
        centers are non-negative, and both catalogues are turned into
        boxes that contain all of them.

        Parameters
        ----------
        catalogue : Catalogue
            Survey tracers.
        randoms : Catalogue
            Random points of the survey.
        to_pickle : bool, optional
            If True (default), save the result as a pickle in the run
            workdir.

        Returns
        -------
        SurveyVoids
            The voids found.

        Raises
        ------
        ValueError
            If ``catalogue`` or ``randoms`` is not a ``Catalogue``.
        """
        if not (
            isinstance(catalogue, Catalogue) and isinstance(randoms, Catalogue)
        ):
            raise ValueError(
                f"catalogue and randoms should be class Catalogue found:\
                {type(catalogue)} and {type(randoms)}"
            )

        catalogue_, randoms_ = self.preprocess(catalogue, randoms)
        m_find_outputs = self.model_find(catalogue_, randoms_)
        tracers, centers, extra = self.build_voids(**m_find_outputs)

        cat_xyz = catalogue_.xyz_
        ran_xyz = randoms_.xyz_

        disp = _displacement_vector(
            cat_xyz=cat_xyz, ran_xyz=ran_xyz, voids_xyz=centers
        )

        boxsize = _find_boxsize(
            cat_xyz=cat_xyz, ran_xyz=ran_xyz, voids_xyz=centers
        )

        catalogue_._data[["x", "y", "z"]] = cat_xyz + disp
        randoms_._data[["x", "y", "z"]] = ran_xyz + disp
        centers = centers + disp

        box = catalogue_.to_box(size=boxsize, xyz=["x", "y", "z"])
        box_randoms = randoms_.to_box(size=boxsize, xyz=["x", "y", "z"])

        # Imported here so that the package does not depend on survey
        from ..voids.survey import SurveyVoids

        voids = SurveyVoids(
            catalogue=catalogue_,
            randoms=randoms_,
            method=type(self).__name__,
            box=box,
            box_randoms=box_randoms,
            tracers_in_voids_=tracers,
            centers_=centers,
            extra_=extra,
            displacement_vector=disp,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            filename = str(type(self).__name__) + ".pkl"
            voids.to_pickle(self._full_run_workdir / filename)

        self.__del__()
        return voids


# =============================================================================
# UTILS
# =============================================================================
def _voids_single(*, method, box, tracers_in_voids, centers, extra):
    """Build the ``VoidsSingle`` returned by the box void finders.

    The tracers of each void (``tracers_in_voids``), when the finder gives
    one entry per void, are stored as ``extra_.tracers``: the default
    framework reads the ``tracers`` property from there.
    """
    extra = dict(extra.to_dict() if hasattr(extra, "to_dict") else extra or {})
    centers = np.asarray(centers, dtype=float).reshape(-1, 3)
    if (
        "tracers" not in extra
        and tracers_in_voids is not None
        and len(tracers_in_voids) == len(centers)
        and len(centers) > 0
    ):
        extra["tracers"] = list(tracers_in_voids)
    return VoidsSingle(method=method, box=box, centers_=centers, extra_=extra)


def _displacement_vector(cat_xyz, ran_xyz, voids_xyz):
    """Displace catalogue values to positive values [0, boxsize].

    If all values are positive this method does nothing.

    Notes
    -----
    Displacement is necessary since paircounting assumes [0, boxsize]
    """
    xyz = np.vstack((cat_xyz, ran_xyz, voids_xyz))

    min_xyz = np.floor(np.min(xyz, axis=0))

    # Find displacement vector
    disp = np.where(min_xyz < 0, np.abs(min_xyz), 0)

    return disp


def _find_boxsize(cat_xyz, ran_xyz, voids_xyz):
    """Find boxsize that contains all data."""
    xyz = np.vstack((cat_xyz, ran_xyz, voids_xyz))

    min_ = np.floor(np.min(xyz))
    max_ = np.ceil(np.max(xyz))
    boxsize = max_ - min_

    return boxsize
