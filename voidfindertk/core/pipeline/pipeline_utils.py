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

"""Module for pipeline utils."""

# =============================================================================
# IMPORTS
# =============================================================================
import attrs
import pathlib
import shutil

import numpy as np

from ... import io
from ...core.voids.accessors import environment_analyzer


# =============================================================================
# PIPELINE UTILS
# =============================================================================

def create_dir(directory_path):
    """Create directory in directory path."""
    path = pathlib.Path(directory_path)
    path.mkdir(exist_ok=True)
    print(f"Created {directory_path}")

def clean_directory(path):
    """Cleans directory contents."""
    path = pathlib.Path(path)
    for item in path.iterdir():
        if item.is_file() or item.is_symlink():
            item.unlink()
        elif item.is_dir():
            shutil.rmtree(item)

def clean_file(filepath):
    """Deletes specific file."""
    if filepath.is_file():
        filepath.unlink()

def save_1d(output_dir, name, value):
    """Saves 1d array value in file located in output_dir/name.

    Contents are appended.
    """
    with open(output_dir / name, "ab") as f:
        np.savetxt(f, [value], fmt="%.6f")

def save_2d(output_dir:pathlib.Path, name:str, value:np.ndarray, shape_filename):
    """Saves 2d array value in file located in output_dir/name.

    Contents are appended.
    """
    with open(output_dir / name, "ab") as f:
        np.savetxt(f, value, fmt="%.6f")
    # Save references of shape to recover the mean of matrices.\
    
    ref_file = output_dir / shape_filename
    if not ref_file.exists():
        with open(ref_file, "a") as f:
            f.write(f"{value.shape[0]} {value.shape[1]}\n")


def load_1d(input_file_dir: pathlib.Path, name: str):
    try:
        data = np.loadtxt(input_file_dir / name)
    except ValueError:
        file = input_file_dir / name
        data = np.fromstring(open(file).read(), sep=' ')


    if data.ndim == 1:
        # single line
        return data
    else:
        # multiple lines
        return np.mean(data, axis=0)

def load_2d_recover(input_file_dir:pathlib.Path, name:str, shape_filename, shape_idx=1):
    data = np.loadtxt(input_file_dir / name)
    shape = np.loadtxt(
        input_file_dir / shape_filename, dtype=int)
    shape = shape[shape_idx] # What you want is len bin radius

    # recover matrix
    matrices = [data[i * shape : (i + 1) * shape] for i in range(len(data) // shape)]
    return matrices

def load_2d(input_file_dir:pathlib.Path, name:str, shape_filename, shape_idx=1):
    data = np.loadtxt(input_file_dir / name)
    shape = np.loadtxt(
        input_file_dir / shape_filename, dtype=int)
    shape = shape[shape_idx] # What you want is len bin radius

    # recover matrix
    matrices = [data[i * shape : (i + 1) * shape] for i in range(len(data) // shape)]
    return np.mean(matrices, axis=0)

def load_2d_(input_file_dir:pathlib.Path, name:str, shape_filename, shape_idx=1):
    data = np.loadtxt(input_file_dir / name)
    shape = np.loadtxt(
        input_file_dir / shape_filename, dtype=int)
    shape = shape[shape_idx] # What you want is len bin radius

    # recover matrix
    matrices = [data[i * shape : (i + 1) * shape] for i in range(len(data) // shape)]
    return matrices

def create_dir(dirpath):
    filepath_ = pathlib.Path(dirpath)
    filepath_.mkdir(exist_ok=True)
    return filepath_

@attrs.define(frozen=True)
class GlobalFilenames:
    GRID_ENV_MAP = "grid_env_map.txt"
    GRID_ENV_MAP_SHAPE = "grid_env_map_shape.txt"
    GRID_RAD_BINS = "grid_radial_bins.txt"
    GRID_MEAN_DENS_BINS = "grid_mean_dens_bins.txt"
    GRID = "grid.pkl"
    VDP = "vdp.pkl"
    VVP = "vvp.pkl"
    ENV_MAP_JPG = "env_map.jpg"
    GRID_DENSITY_OBJ = "grid_vdp.pkl"
    GRID_VVP_OBJ = "grid_vvp.pkl"
    PROFILE_RADIAL_BINS = "profile_radial_bins.txt"
    INTEGRATED_GRID_DENSITY_PROFILE = "integrated_grid_density_profile.txt"
    DIFFERENTIAL_GRID_DENSITY_PROFILE = "differential_grid_density_profile.txt"
    INTEGRATED_GRID_DENSITY_PROFILE_SHAPE = "igdp_shape.txt"
    DIFFERENTIAL_GRID_DENSITY_PROFILE_SHAPE = "dgdp_shape.txt"
    GRID_VELOCITY_PROFILE_SHAPE = "vvp_shape.txt"
    RADIAL_INTEGRATED_DENSITY_PLOT = "radial_integrated_density.jpg"
    DENSITY_INTEGRATED_DENSITY_PLOT = "density_integrated_density.jpg"
    GRID_VVP_PROFILE = "grid_vvp_profile.txt"

    GRID_PROFILE_SHAPE = "profiles_shape.txt"
    GRID_PROFILE = "profiles.txt"
    GRID_INTERFACE_OBJ = "grid_interface_abc.pickle"
    GRID_RADIUS_DIST = "grid_radius_dist.txt"
    GRID_DENSITY_DIST = "grid_density_dist.txt"
    GRID_REFERENCES = "grid_references.txt"

    PROFILE = "profiles.txt"
    RADIUS = "radius.txt"

# =============================================================================
# GET PATH
# =============================================================================

def build_dir_void_name(void_name, n, key):
    return f"{void_name}_{str(n).zfill(3)}_{key}"


def path_builder(base_path:pathlib.Path, dir_void_name, dir_prefix, element="voids.pkl"):
    # Element: voids.pkl or counts.pkl
    if dir_prefix is not None:
        return base_path / dir_void_name / dir_prefix / element
    else: 
        return base_path / dir_void_name / element


def build_voids(void_path, counts_path):
    voids = io.load_from_pickle(void_path)
    counts = io.load_from_pickle(counts_path)
    return voids.copy(counts_=counts)

def build_just_void(void_path):
    return io.load_from_pickle(void_path)

def radius_filter_step(voids, min, max):
    idx = voids.filter_by(
        parameter="radius", min_=min, max_=max)
    return voids.filter_by_index(index=idx)


def get_grid_builder(
        vdp,
        void_radius,
        output_dir,
        mean_dens_void_radius_range=[2,3],
        mean_dens_n_examination_bins=10,
        profile_type="integrated",
        ):

    void_mean_density = vdp.set_mean_density(
        n_examination_bins=mean_dens_n_examination_bins,
        rv_range=mean_dens_void_radius_range,
        profile_type=profile_type
        )
    
    save_1d(
        output_dir=output_dir,
        name=GlobalFilenames.GRID_RADIUS_DIST,
        value=void_radius)
    
    save_1d(
        output_dir=output_dir,
        name=GlobalFilenames.GRID_DENSITY_DIST,
        value=void_mean_density)
    
    return environment_analyzer.GridSetter(
        void_mean_density=void_mean_density,
        void_radius=void_radius,
    )

def build_grid(*,
        grid_builder,
        void_radius_bins,
        mean_density_bins,
        output_dir,
        to_pickle
        ):
    grid =  grid_builder.get_analysis_grid(
            void_radius_bins=void_radius_bins,
            mean_density_bins=mean_density_bins)
    if to_pickle==True:
        io.to_pickle(obj=grid, path_or_flag=output_dir / GlobalFilenames.GRID)
    
    return grid

def calculate_grid_env_map(*, grid, sigma, output_dir):
    out = grid.env_map(sigma=sigma)
    env_map = out.env_map
    radius_bins = out.rad_bins
    dens_bins = out.dens_bins

    save_1d(
        output_dir=output_dir,
        name=GlobalFilenames.GRID_RAD_BINS, value=radius_bins),

    save_1d(
        output_dir=output_dir,
        name=GlobalFilenames.GRID_MEAN_DENS_BINS, value=dens_bins),

    save_2d(
        output_dir=output_dir,
        name=GlobalFilenames.GRID_ENV_MAP,
        value=env_map,
        shape_filename=GlobalFilenames.GRID_ENV_MAP_SHAPE
        ),


# =============================================================================
# PROFILES
# =============================================================================
def void_density_profile_builder(*, void, output_dir, to_pickle):
    vdp = void.void_density_profile()
    if to_pickle==True:
        io.to_pickle(obj=vdp, path_or_flag=output_dir / GlobalFilenames.VDP)
    return vdp

def void_velocity_profile_builder(*, void, output_dir, vel_range, to_pickle):
    vdp = void.void_velocity_profile(vel_range=vel_range)
    if to_pickle==True:
        io.to_pickle(obj=vdp, path_or_flag=output_dir / GlobalFilenames.VVP)
    return vdp




def grid_abc_interface(
    *,
    abc,
    grid,
    rv,
    output_dir,
    to_pickle,
    **profile_kwargs
    ):
    grid_abc = abc.grid_interface(
        grid=grid, rv=rv, **profile_kwargs)
    if to_pickle==True:
        io.to_pickle(
            obj=grid_abc,
            path_or_flag=output_dir / GlobalFilenames.GRID_INTERFACE_OBJ)
    return grid_abc




def grid_density(*, vdp, grid, bins, rv, output_dir, to_pickle):
    grid_density = vdp.grid_interface(grid=grid, bins=bins, rv=rv)
    if to_pickle==True:
        io.to_pickle(
            obj=grid_density, path_or_flag=output_dir / GlobalFilenames.GRID_DENSITY_OBJ)
    return grid_density


def grid_velocity(*, vvp, grid, bins, rv, output_dir, to_pickle):
    grid_vvp = vvp.grid_interface(grid=grid, bins=bins, rv=rv)
    if to_pickle==True:
        io.to_pickle(
            obj=grid_vvp, path_or_flag=output_dir / GlobalFilenames.GRID_VVP_OBJ)
    return grid_vvp


def grid_xi_multipoles(*, vgcf, grid, s_bins, mu_bins, n, rv, output_dir, to_pickle):
    grid_vvp = vgcf.grid_xi_n_interface(
        grid=grid,
        s_bins=s_bins,
        mu_bins=mu_bins,
        rv=rv,
        n=n
        )
    if to_pickle==True:
        io.to_pickle(
            obj=grid_vvp, path_or_flag=output_dir / GlobalFilenames.GRID_VVP_OBJ)
    return grid_vvp

# =============================================================================
# Grid profiles
# =============================================================================

def _save_grid_profiles(
        output_dir,
        radial_bins_name,
        grid_profile_name,
        radial_bins_value,
        profiles_value,
        shape_filename,
        suffix
        ):
    save_1d(
        output_dir=output_dir,
        name=radial_bins_name,
        value=radial_bins_value
        )
    
    save_2d(
        output_dir=output_dir,
        name=f"{suffix}_{grid_profile_name}" if suffix is not None else grid_profile_name,
        value=profiles_value,
        shape_filename=f"{suffix}_{shape_filename}" if suffix is not None else shape_filename
        )
    

def _save_grid_references(
        *,
        output_dir,
        references_name,
        grid_radius_mids,
        grid_mean_dens_mids,
        suffix
        ):
    arr_out = np.column_stack((grid_radius_mids, grid_mean_dens_mids))
    np.savetxt(
        output_dir / f"{suffix}_{references_name}",
        arr_out,
        header="radius_mids mean_dens_mids",
        fmt="%.3f"
    )


def grid_integrated_density_profile(
    *, profiles:object, # format_outputs.Namespace
    output_dir:pathlib.Path,
    suffix:str
    ):

    save_1d(
        output_dir=output_dir,
        name=GlobalFilenames.PROFILE_RADIAL_BINS,
        value=profiles.radial_bins
        )
    
    save_2d(
        output_dir=output_dir,
        name=f"{suffix}_{GlobalFilenames.INTEGRATED_GRID_DENSITY_PROFILE
            }" if suffix is not None else GlobalFilenames.INTEGRATED_GRID_DENSITY_PROFILE,
        value=profiles.profiles,
        shape_filename=GlobalFilenames.INTEGRATED_GRID_DENSITY_PROFILE_SHAPE
        )


def grid_profile(
    *, profiles:object,
    output_dir:pathlib.Path,
    suffix:str
):

    _save_grid_profiles(
        output_dir=output_dir,
        radial_bins_name=GlobalFilenames.PROFILE_RADIAL_BINS,
        grid_profile_name=GlobalFilenames.GRID_PROFILE,
        radial_bins_value=profiles.radial_bins,
        profiles_value=profiles.profiles,
        shape_filename=GlobalFilenames.GRID_PROFILE_SHAPE,
        suffix=suffix
    )

    # Save grid references
    _save_grid_references(
        output_dir=output_dir,
        references_name=GlobalFilenames.GRID_REFERENCES,
        grid_radius_mids=profiles.grid_radius_mids,
        grid_mean_dens_mids=profiles.grid_mean_dens_mids,
        suffix=suffix
        )




def grid_vvp_profile(
    *, profiles:object, # format_outputs.Namespace
    output_dir:pathlib.Path,
    suffix:str
    ):

    _save_grid_profiles(
        output_dir=output_dir,
        radial_bins_name=GlobalFilenames.PROFILE_RADIAL_BINS,
        grid_profile_name=GlobalFilenames.GRID_VVP_PROFILE,
        radial_bins_value=profiles.radial_bins,
        profiles_value=profiles.profiles,
        shape_filename=GlobalFilenames.GRID_VELOCITY_PROFILE_SHAPE,
        suffix=suffix
    )
