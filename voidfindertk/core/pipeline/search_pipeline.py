from concurrent.futures import ProcessPoolExecutor, as_completed
import os
import pathlib


import attrs

import numpy as np

import pandas as pd

from ...io import read_table
from ...utils import format_outputs

from ...sparkling import BoxSparkling
from ...revolver import RevolverVoxelVoidFinder, RevolverZobovVoidFinder
from ...svf_popcorn import SVFPopCorn
from ...popcorn import PopCorn
from ...pylians import PyliansVoidFinder
from ...zobov import ZobovVF
from ...environments import Host


@attrs.define
class VoidFindersParameters:
    
    _revolver_zobov:format_outputs.Namespace = attrs.field(
        default=format_outputs.Namespace(**{
            "nthreads":128,
            "min_dens_cut":1.0,
            "environment":Host(prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"),
            "revolver_dir":"/home/jorgefederico/revolver/revolver2/Revolver",
            "zobov_buffer":0.1,
            "zobov_box_div":4
        }))

    _svf:format_outputs.Namespace = attrs.field(default=format_outputs.Namespace(**{
            "environment":Host(prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"),
            "minradius":5,
            "maxradius":100,
            "num_procs":None,
            "omp_threads":None,
            "densth":-0.8,
    }))


    _revolver_voxel:format_outputs.Namespace = attrs.field(default=format_outputs.Namespace(** {
        "nthreads":128,
        "min_dens_cut":1.0,
        "environment":Host(prefix="/home/jorgefederico/miniconda3/envs/revolver2/bin"),
        "revolver_dir":"/home/jorgefederico/revolver/revolver2/Revolver"
    }))

    _popcorn:format_outputs.Namespace = attrs.field(default=format_outputs.Namespace(** {
        "minradius":5,
        "environment":Host(prefix="/home/jorgefederico/updates/vftk_3_0/voidFinderProject/popcornvf/popcorn_void_finder/Source"),
        "shot_noise_threshold":10**1.15,  # Best fit
        "maxradius":100,
        "num_procs":None,
        "omp_threads":None,
        "densth":-0.8,
    }))

    _sparkling:format_outputs.Namespace = attrs.field(default=format_outputs.Namespace(** {
        "environment":Host("/home/jorgefederico/updates/vftk_3_0/voidFinderProject/sparklingvf/Sparkling/build"),
        "omp_cores":8,
        "maxradiussearch":100,
        "deltathreshold":-0.8,
        "writeprofiles":0,
        "proxygridsize": 5.0,
        "numranstop":50
    }))

    _pylians:format_outputs.Namespace = attrs.field(default=format_outputs.Namespace(** {
        "environment":Host(prefix="/home/jorgefederico/miniconda3/envs/pylians_env2/bin"),
        "radius":np.arange(5, 60, 2, dtype=np.float32),
        "grid_voxels":512,
        "mass_assigment_scheme":'CIC',
        "threshold":-0.8,
        "threads1":4,
        "threads2":4,
        "void_field":False,
    }))

    @property
    def revolver_zobov(self):
        return self._revolver_zobov
    @property
    def svf(self):
        return self._svf
    @property
    def revolver_voxel(self):
        return self._revolver_voxel
    @property
    def popcorn(self):
        return self._popcorn
    @property
    def sparkling(self):
        return self._sparkling
    @property
    def pylians(self):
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
        vfparams =  attrs.asdict(self)

        new_vfparams = {}
        for key, value in vfparams.items():
            new_vfparams[key.removeprefix("_")] = vars(value)
        return new_vfparams



@attrs.define
class SearchPipeline:

    # A list of void finder models to search in
    _models:list = attrs.field()

    # Output workdir to conduct the search
    _workdir:pathlib.Path | str = attrs.field()

    # list of path or buffer to load the catalogue
    _catalogue_load_buffer:list = attrs.field(default=None)

    # Load kwargs in case of path provided
    _catalogue_load_kwargs:dict = attrs.field(default={"sep": r"\s+"})

    # kwargs to transform the catalogue to box
    _to_box_kwargs:dict = attrs.field(default=None)

    # Default kwargs for models
    _models_parameters:VoidFindersParameters = attrs.field(
        default=VoidFindersParameters(), init=False)
    
    _class_models:dict = attrs.field(
        default={
            "RevolverZobovVoidFinder":"revolver_zobov",
            "SVFPopCorn":"svf",
            "RevolverVoxelVoidFinder":"revolver_voxel",
            "PopCorn":"popcorn",
            "BoxSparkling":"sparkling",
            "PyliansVoidFinder":"pylians",
        },
        init=False
    )

    @property
    def models(self):
        return self._models
    @property
    def workdir(self):
        return self._workdir
    @property
    def catalogue_load_buffer(self):
        return self._catalogue_load_buffer
    @property
    def catalogue_load_kwargs(self):
        return self._catalogue_load_kwargs
    @property
    def to_box_kwargs(self):
        return self._to_box_kwargs
    @property
    def class_models(self):
        return self._class_models
    @property
    def models_parameters(self):
        return self._models_parameters
    
    # @models_default_kwargs.setter
    # def models_default_kwargs(self, value):
    #     self._models_default_kwargs.update(value)

    def __attrs_post_init__(self):
        workdir = pathlib.Path(self._workdir)
        workdir.mkdir(exist_ok=True, parents=True)

    def __repr__(self):
        return format_outputs.repr(self_class=self)


    def _load_catalogue(self, buffer, **kwargs):

        if isinstance(buffer, pd.DataFrame):

            catalogue = read_table(path_or_buffer=buffer)
        
        elif isinstance(buffer, str | pathlib.Path):

            catalogue = read_table(
                path_or_buffer=buffer,
                **kwargs
            )

        else:
            raise ValueError("Invalid Buffer")
        
        return catalogue
    
    def _to_box(self, catalogue):
        return catalogue.to_box(**self._to_box_kwargs)

    

    def perform_box_search(self, workers, box):

        print(
            f"Main process PID={os.getpid()}"
        )

        # Crear instancias de los modelos
        models_ = [
            self.get_model(
                model=model,
                catalog_name=box.name
            )
            for model in self._models
        ]

        # Guardamos los métodos find de cada modelo
        funcs = [
            model.find
            for model in models_
        ]

        with ProcessPoolExecutor(max_workers=workers) as pool:

            futures = {
            pool.submit(
            _run_model_with_pid, func, box): func.__self__.__class__.__name__
                for func in funcs
            }

            for future in as_completed(futures):

                name = futures[future]

                try:
                    future.result()

                    print(
                        f"{name}: FINISHED CORRECTLY"
                    )

                except Exception as e:

                    print(
                        f"{name}: FAILED"
                    )

                    print(
                        f"Error: {e}"
                    )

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
        for buffer in self._catalogue_load_buffer:
            catalogue = self._load_catalogue(
                buffer=buffer,
                **self._catalogue_load_kwargs
                )
            box = self._to_box(catalogue=catalogue)

            self.perform_box_search(workers=workers, box=box)



    def get_model_kwargs(self, name, catalog_name):
        self._models_parameters.to_dict[name].update(
            {
                "workdir":self._workdir,
                "run_work_dir":f"{name}_{catalog_name}",
            }
        )
        return self._models_parameters.to_dict[name]
    
    def get_model(self, model, catalog_name):
        kwargs = self.get_model_kwargs(
            name=self._class_models[model.__name__],
            catalog_name=catalog_name)

        return model(**kwargs)



# =============================================================================
# UTILS
# =============================================================================
    

def _run_model_with_pid(func, box):
    """
    Wrapper para ejecutar un modelo dentro del proceso hijo
    y mostrar su PID.
    """
    model_name = func.__self__.__class__.__name__

    print(
        f"STARTING {model_name} "
        f"(PID={os.getpid()})"
    )

    result = func(box)

    print(
        f"FINISHED {model_name} "
        f"(PID={os.getpid()})"
    )

    return result