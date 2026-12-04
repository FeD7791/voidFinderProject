#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

"""Pipeline to run several void finders over several catalogues."""

import gc
import os
import pathlib
from concurrent.futures import ProcessPoolExecutor, as_completed

import attrs

import numpy as np

import pandas as pd

from tqdm import tqdm

from ...io import read_table
from ...utils import format_outputs


@attrs.define
class VoidFindersParameters:
    """Default parameters of each supported void finder.

    Each attribute is a namespace with the keyword arguments of one
    finder. Assigning a dict to an attribute updates its namespace.
    """

    _revolver_zobov: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "nthreads": 128,
                "min_dens_cut": 1.0,
                "environment": None,
                "zobov_buffer": 0.1,
                "zobov_box_div": 4,
            }
        )
    )

    _svf: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "environment": None,
                "minradius": 5,
                "maxradius": 100,
                "num_procs": None,
                "omp_threads": None,
                "densth": -0.8,
            }
        )
    )

    _revolver_voxel: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "nthreads": 128,
                "min_dens_cut": 1.0,
                "environment": None,
            }
        )
    )

    _popcorn: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "minradius": 5,
                "environment": None,
                "shot_noise_threshold": 10**1.15,  # Best fit
                "maxradius": 100,
                "num_procs": None,
                "omp_threads": None,
                "densth": -0.8,
            }
        )
    )

    _sparkling: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "environment": None,
                "omp_cores": 8,
                "maxradiussearch": 100,
                "deltathreshold": -0.8,
                "writeprofiles": 0,
                "proxygridsize": 5.0,
                "numranstop": 50,
            }
        )
    )

    _pylians: format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(
            **{
                "environment": None,
                "radius": np.arange(5, 60, 1, dtype=np.float32),
                "grid_voxels": 512,
                "mass_assigment_scheme": "CIC",
                "threshold": -0.8,
                "threads1": 4,
                "threads2": 4,
                "void_field": False,
            }
        )
    )

    @property
    def revolver_zobov(self):
        """Return the ``revolver_zobov`` attribute."""
        return self._revolver_zobov

    @property
    def svf(self):
        """Return the ``svf`` attribute."""
        return self._svf

    @property
    def revolver_voxel(self):
        """Return the ``revolver_voxel`` attribute."""
        return self._revolver_voxel

    @property
    def popcorn(self):
        """Return the ``popcorn`` attribute."""
        return self._popcorn

    @property
    def sparkling(self):
        """Return the ``sparkling`` attribute."""
        return self._sparkling

    @property
    def pylians(self):
        """Return the ``pylians`` attribute."""
        return self._pylians

    def _update_namespace(self, attr, value):
        if not isinstance(value, dict):
            raise TypeError("Expected a dict")
        vars(getattr(self, attr)).update(value)

    @revolver_zobov.setter
    def revolver_zobov(self, value):
        self._update_namespace("_revolver_zobov", value)

    @svf.setter
    def svf(self, value):
        self._update_namespace("_svf", value)

    @revolver_voxel.setter
    def revolver_voxel(self, value):
        self._update_namespace("_revolver_voxel", value)

    @popcorn.setter
    def popcorn(self, value):
        self._update_namespace("_popcorn", value)

    @sparkling.setter
    def sparkling(self, value):
        self._update_namespace("_sparkling", value)

    @pylians.setter
    def pylians(self, value):
        self._update_namespace("_pylians", value)

    @property
    def to_dict(self):
        """Parameters of every finder as a dict of dicts.

        Keys are the finder names without the leading underscore.
        """
        vfparams = attrs.asdict(self)

        new_vfparams = {}
        for key, value in vfparams.items():
            new_vfparams[key.removeprefix("_")] = vars(value)
        return new_vfparams


@attrs.define
class SearchPipeline:
    """Run a list of void finder models over a set of catalogues.

    Parameters
    ----------
    models : list
        Void finder classes to run.
    workdir : pathlib.Path or str
        Output directory; created if it does not exist.
    catalogue_load_buffer : dict
        Mapping of catalogue name to a path or a DataFrame.
    catalogue_load_kwargs : dict, optional
        Keyword arguments passed to ``read_table`` when loading from a
        path.
    to_box_kwargs : dict or list of dict
        Keyword arguments passed to ``Catalogue.to_box``, either shared
        by all catalogues (dict) or one per catalogue (list).
    """

    # A list of void finder models to search in
    _models: list = attrs.field()

    # Output workdir to conduct the search
    _workdir: pathlib.Path | str = attrs.field(default=None)

    # list of path or buffer to load the catalogue
    _catalogue_load_buffer: dict = attrs.field(default=None)

    # Load kwargs in case of path provided
    _catalogue_load_kwargs: dict = attrs.field(default={"sep": r"\s+"})

    # kwargs to transform the catalogue to box
    _to_box_kwargs: dict | list = attrs.field(default=None)

    # Default kwargs for models
    _models_parameters: VoidFindersParameters = attrs.field(
        default=VoidFindersParameters(), init=False
    )

    _class_models: dict = attrs.field(
        default={
            "RevolverZobovVoidFinder": "revolver_zobov",
            "SVFPopCorn": "svf",
            "RevolverVoxelVoidFinder": "revolver_voxel",
            "PopCorn": "popcorn",
            "BoxSparkling": "sparkling",
            "PyliansVoidFinder": "pylians",
        },
        init=False,
    )

    @property
    def models(self):
        """Return the ``models`` attribute."""
        return self._models

    @property
    def workdir(self):
        """Return the ``workdir`` attribute."""
        return self._workdir

    @property
    def catalogue_load_buffer(self):
        """Return the ``catalogue_load_buffer`` attribute."""
        return self._catalogue_load_buffer

    @property
    def catalogue_load_kwargs(self):
        """Return the ``catalogue_load_kwargs`` attribute."""
        return self._catalogue_load_kwargs

    @property
    def to_box_kwargs(self):
        """Return the ``to_box_kwargs`` attribute."""
        return self._to_box_kwargs

    @property
    def class_models(self):
        """Return the ``class_models`` attribute."""
        return self._class_models

    @property
    def models_parameters(self):
        """Return the ``models_parameters`` attribute."""
        return self._models_parameters

    def __attrs_post_init__(self):
        """Finish the initialization after the attrs ``__init__``."""
        workdir = pathlib.Path(self._workdir)
        workdir.mkdir(exist_ok=True, parents=True)

    def __repr__(self):
        """Return the string representation."""
        return format_outputs.repr(self_class=self)

    def _load_catalogue(self, buffer, name):

        if isinstance(buffer, pd.DataFrame):

            catalogue = read_table(path_or_buffer=buffer, name=name)

        elif isinstance(buffer, str | pathlib.Path):

            kwargs_ = self._catalogue_load_kwargs

            kwargs_.update({"name": name})

            catalogue = read_table(path_or_buffer=buffer, **kwargs_)

        else:
            raise ValueError("Invalid Buffer")

        return catalogue

    def _to_box(self, catalogue, **kwargs):
        return catalogue.to_box(**kwargs)

    def _get_box(self):
        if isinstance(self._to_box_kwargs, list):
            for (name, buffer), to_box_kwrgs in zip(
                self._catalogue_load_buffer.items(), self._to_box_kwargs
            ):

                catalogue = self._load_catalogue(buffer=buffer, name=name)
                box = self._to_box(catalogue=catalogue, **to_box_kwrgs)
                yield box
        elif isinstance(self._to_box_kwargs, dict):
            for name, buffer in self._catalogue_load_buffer.items():
                catalogue = self._load_catalogue(buffer=buffer, name=name)
                box = self._to_box(catalogue=catalogue, **self._to_box_kwargs)
                yield box

    def box_series_search(self):
        """Run every model on every box, one after the other."""
        for model in tqdm(self._models, desc="Processing a new model ..."):
            print(model.__name__)
            for box in tqdm(
                self._get_box(), desc="Processing a new catalogue..."
            ):
                print(str(box.name))
                model_ = self.get_model(model=model, catalog_name=box.name)
                model_.find(box=box)

                del box
                del model_
                gc.collect()

    def box_paralell_search(self, workers, box):
        """Run every model on one box in parallel processes.

        Parameters
        ----------
        workers : int
            Maximum number of worker processes.
        box : Box
            Box on which every model is run.

        Raises
        ------
        Exception
            Re-raises the first exception raised by a model.
        """
        print(f"Main process PID={os.getpid()}")

        # Crear instancias de los modelos
        models_ = [
            self.get_model(model=model, catalog_name=box.name)
            for model in self._models
        ]

        # Guardamos los métodos find de cada modelo
        funcs = [model.find for model in models_]

        with ProcessPoolExecutor(max_workers=workers) as pool:

            futures = {
                pool.submit(
                    # _run_model_with_pid,
                    func,
                    box,
                ): func.__self__.__class__.__name__
                for func in funcs
            }

            for future in as_completed(futures):

                name = futures[future]

                try:
                    future.result()

                    print(f"{name}: FINISHED CORRECTLY")

                except Exception as e:

                    print(f"{name}: FAILED")

                    print(f"Error: {e}")

                    raise

    # def perform_box_search(self, workers, box):

    #     models_ = [self.get_model(
    #         model=model,
    #         catalog_name=box.name
    #         ) for model in self._models]

    #     funcs = [model.find for model in models_]
    #     with ProcessPoolExecutor(max_workers=workers) as pool:
    #         futures = {
    #             pool.submit(f, box): f.__name__
    #             for f in funcs
    #         }

    #         for future, name in futures.items():
    #             try:
    #                 future.result()
    #                 print(f"{name}: FINNISHED CORRECTLY")

    #             except Exception as e:
    #                 print(f"{name}: FAILED")
    #                 print(f"Error: {e}")
    #                 raise

    def pipeline_search(self, workers):
        """Load each catalogue, build its box and search it.

        Parameters
        ----------
        workers : int
            Number of workers passed to ``perform_box_search``.

        Notes
        -----
        This method calls ``self.perform_box_search``, which is currently
        commented out in this class.
        """
        for buffer in self._catalogue_load_buffer:
            catalogue = self._load_catalogue(
                buffer=buffer, **self._catalogue_load_kwargs
            )
            box = self._to_box(catalogue=catalogue)

            self.perform_box_search(workers=workers, box=box)

    def get_model_kwargs(self, name, catalog_name):
        """Return the keyword arguments of a finder for one catalogue.

        The finder parameters are updated with ``workdir`` and a
        ``run_work_dir`` named ``"{name}_{catalog_name}"``.

        Parameters
        ----------
        name : str
            Finder parameters name (e.g. ``"popcorn"``).
        catalog_name : str
            Name of the catalogue.

        Returns
        -------
        dict
            Keyword arguments for the finder.
        """
        self._models_parameters.to_dict[name].update(
            {
                "workdir": self._workdir,
                "run_work_dir": f"{name}_{catalog_name}",
            }
        )
        return self._models_parameters.to_dict[name]

    def get_model(self, model, catalog_name):
        """Instantiate a finder model for one catalogue.

        Parameters
        ----------
        model : type
            Void finder class, one of the keys of ``class_models``.
        catalog_name : str
            Name of the catalogue.

        Returns
        -------
        object
            The finder instance.
        """
        kwargs = self.get_model_kwargs(
            name=self._class_models[model.__name__], catalog_name=catalog_name
        )

        return model(**kwargs)


# =============================================================================
# UTILS
# =============================================================================


def _run_model_with_pid(func, box):
    """Run a model in the child process and show its PID.

    Wrapper para ejecutar un modelo dentro del proceso hijo y mostrar su PID.
    """
    model_name = func.__self__.__class__.__name__

    print(f"STARTING {model_name} " f"(PID={os.getpid()})")

    result = func(box)

    print(f"FINISHED {model_name} " f"(PID={os.getpid()})")

    return result
