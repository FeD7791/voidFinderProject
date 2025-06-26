#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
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
from abc import ABC, abstractmethod
import os
import pathlib
import shutil
import tempfile


import attr


from .voids import Voids
from ..utils import make_workdir

@attr.define
class VoidFinderABC(ABC):
    """
    Abstract base class for finding voids in a given box.

    This class defines the interface for subclasses to implement the
    functionality to preprocess data, model the findings, and build voids.

    """

    # Path to working directory
    _workdir = attr.field(default=None, alias="workdir", converter=pathlib.Path)
    # Path to run_work_dir
    _run_work_dir = attr.field(default=None, alias="run_work_dir", converter=pathlib.Path)
    # Full run workdirL workdir/run_work_dir
    _full_run_workdir = attr.field(alias="full_run_workdir", converter=pathlib.Path, init=False)
    # Whether to clean or not the working directory
    _workdir_clean = attr.field(default=False, alias="workdir_clean")

    def __attrs_post_init__(self):
        """Post init Method."""
        # Create a workdir
        self._workdir = pathlib.Path(
            tempfile.mkdtemp(prefix=f"vftk_{type(self).__name__}_")
            if self._workdir is None
            else pathlib.Path(os.path.abspath(self._workdir))
        )
    
    # Create the run working directory
        if self._run_work_dir is None:
            self._run_work_dir = self._create_run_work_dir()
        # Generate final full_run_workdir
        self._full_run_workdir = self.workdir/self.run_work_dir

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
    
    @abstractmethod
    def _recover_files(self):
        pass

    #Run_workdir
    def _create_run_work_dir(self):
        """
        Creates and returns a temporary working directory.

        Returns
        -------
        pathlib.Path
            The path to the created working directory.
        """
        run_workdir = make_workdir.create_run_work_dir(
            workdir_path=self._workdir
        )
        return run_workdir

    # Directory Cleaner
    def __del__(self):
        """
        Workdir Cleaner.

        Destructor that cleans up the temporary working directory
        if workdir_clean is True.
        """
        if self._workdir_clean:
            shutil.rmtree(self._workdir)
    


    def build_from_existing_files(self, box, to_pickle=False,**params):
        tracers_in_voids, centers, extra = self._recover_files(**{"box":box}|dict(params))

        voids = Voids(
            method=type(self).__name__,
            box=box,
            tracers_in_voids_=tracers_in_voids,
            centers_=centers,
            extra_=extra,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            filename = str(type(self).__name__)+".pkl"
            voids.to_pickle(self._workdir / filename)

        return voids


    def find(self, box, box_copy=False, to_pickle=True):
        """
        Find voids in the provided box.

        Parameters
        ----------
        box : object
            The input data structure representing the box of tracers in which
            voids are to be found.
        box_copy : bool, optional
            Whether to copy the box before preprocessing it. Default is False.

        Returns
        -------
        Voids
            An instance of the Voids class containing the voids information,
            including tracers in voids, their centers, and any extra
            information.
        """
        procesed_box = self.preprocess(box)
        model_find_parameters = self.model_find(procesed_box)
        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters
        )

        voids = Voids(
            method=type(self).__name__,
            box=procesed_box.copy() if box_copy else procesed_box,
            tracers_in_voids_=tracers_in_voids,
            centers_=centers,
            extra_=extra,
        )
        # Save to pickle file when to_pickle is True
        if to_pickle:
            filename = str(type(self).__name__)+".pkl"
            voids.to_pickle(self._workdir / filename)

        return voids

    @abstractmethod
    def preprocess(self, box):
        """
        Preprocess the input box if needed.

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
        """
        Execute the search for voids in the Box.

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
        """
        Build voids from the model find parameters.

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
