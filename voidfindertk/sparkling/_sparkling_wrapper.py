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

"""Sparkling wrapper module."""

# =============================================================================
# IMPORTS
# =============================================================================

import numpy as np


# =============================================================================
# FUNCTIONS
# =============================================================================


# =============================================================================
# BOX PARAMETERS
# =============================================================================


def build_parameter_file(
    path,
    global_params,
    centering_params,
    redshift_params,
    geometrical_params,
    void_profiles_params,
    outher_shell_params,
):
    """Build Sparkling Parameter file.

    Parameters
    ----------
        path : pathlike
            Path of the output .param file.

        global_params : dict
            Set of global parameters.
        centering_params : dict
            Set of centering parameters.
        redshift_params : dict
            Set of redshift parameters.
        geometrical_params : dict
            Set of geometrical parameters.
        void_profiles_params : dict
            Set of void_profiles parameters.
        outher_shell_params : dict
            Set of outher_shell parameters.

    """
    sections = [
        global_params,
        centering_params,
        redshift_params,
        geometrical_params,
        void_profiles_params,
        outher_shell_params,
    ]

    with open(path, "w") as f:
        for section in sections:
            _write_space_config(file=f, config=section)


def _write_space_config(file, config):
    """Config parameter writter."""
    for key, value in config.items():
        file.write(f"{key:<20} {value}\n")


def global_parameter_box_params(
    omp_cores,
    boxsize,
    maxradiussearch,
    proxygridsize,
    deltathreshold,
    deltaseed,
    overlaptol,
    formattracers,
    numfiles,
    filetracers,
    filevoids,
    scalepos,
    scalevel,
):
    """
    Build dictionary of global and box-related simulation parameters.

    Parameters
    ----------
    omp_cores : int
        Number of OpenMP threads to use.
    boxsize : float
        Simulation box size in [Mpc/h].
    maxradiussearch : float
        Maximum void radius in [Mpc/h].
    proxygridsize : float
        Grid proxy size in [Mpc/h].
    deltathreshold : float
        Density contrast threshold for void definition.
    deltaseed : float
        Density contrast threshold for seed selection.
    overlaptol : float
        Tolerance for void overlap during cleaning.
    formattracers : str
        Tracer file format (e.g., "ASCII", "GADGET").
    numfiles : int
        Number of tracer files.
    filetracers : str
        Path to tracer file(s).
    filevoids : str
        Path to void catalogue file.
    scalepos : float
        Scale factor for positions (to [Mpc/h]).
    scalevel : float
        Scale factor for velocities (to [km/s]).

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "OMPcores": omp_cores,
        "BoxSize": boxsize,
        "MaxRadiusSearch": maxradiussearch,
        "ProxyGridSize": proxygridsize,
        "DeltaThreshold": deltathreshold,
        "DeltaSeed": deltaseed,
        "OverlapTol": overlaptol,
        "FormatTracers": formattracers,
        "NumFiles": numfiles,
        "FileTracers": filetracers,
        "FileVoids": filevoids,
        "ScalePos": scalepos,
        "ScaleVel": scalevel,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def centering_box_params(
    numranstop,
    radincrement,
    randomseed,
):
    """
    Build dictionary of parameters for the box recentering process.

    Parameters
    ----------
    numranstop : int
        Number of steps without significant radius growth to stop recentering.
    radincrement : float
        Minimum relative increment in void radius between steps.
    randomseed : int
        Seed for random number generation.

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "NumRanStop": numranstop,
        "RadIncrement": radincrement,
        "RandomSeed": randomseed,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def redshift_box_params(
    rsdist,
    redshift,
    omegamatter,
    omegalambda,
    hubble,
):
    """
    Build dictionary of redshift-space distortion and cosmological parameters.

    Parameters
    ----------
    rsdist : int
        Enable redshift-space distortions (0 = no, 1 = yes).
    redshift : float
        Redshift of the tracer catalogue.
    omegamatter : float
        Matter density parameter (Ωₘ).
    omegalambda : float
        Dark energy density parameter (Ω_Λ).
    hubble : float
        Hubble parameter in [Mpc/km/s].

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "RSDist": rsdist,
        "Redshift": redshift,
        "OmegaMatter": omegamatter,
        "OmegaLambda": omegalambda,
        "Hubble": hubble,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def geometrical_dist_box_params(
    gdist,
    fidomegamatter,
    fidomegalambda,
    fidhubble,
):
    """
    Build dictionary of geometrical distortion and fiducial cosmology \
    parameters.

    Parameters
    ----------
    gdist : int
        Enable geometrical distortions (0 = no, 1 = yes).
    fidomegamatter : float
        Fiducial matter density parameter (Ωₘ^fid).
    fidomegalambda : float
        Fiducial dark energy density parameter (Ω_Λ^fid).
    fidhubble : float
        Fiducial Hubble parameter in [Mpc/km/s].

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "GDist": gdist,
        "FidOmegaMatter": fidomegamatter,
        "FidOmegaLambda": fidomegalambda,
        "FidHubble": fidhubble,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def void_profiles_box_params(
    writeprofiles,
    maxprofiledist,
    numprofilebins,
    pathprofiles,
):
    """
    Build dictionary of geometrical distortion and fiducial cosmology \
        parameters.

    Parameters
    ----------
    gdist : int
        Enable geometrical distortions (0 = no, 1 = yes).
    fidomegamatter : float
        Fiducial matter density parameter (Ωₘ^fid).
    fidomegalambda : float
        Fiducial dark energy density parameter (Ω_Λ^fid).
    fidhubble : float
        Fiducial Hubble parameter in [Mpc/km/s].

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "WriteProfiles": writeprofiles,
        "MaxProfileDist": maxprofiledist,
        "NumProfileBins": numprofilebins,
        "PathProfiles": pathprofiles,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def outher_shell_box_params(
    innershell,
    outershell,
):
    """
    Build dictionary of shell parameters for velocity and mass displacement\
        analysis.

    Parameters
    ----------
    innershell : float
        Inner radius (in units of Rvoid) to compute velocities and \
            displacements.
    outershell : float
        Outer radius (in units of Rvoid) to compute velocities and \
            displacements.

    Returns
    -------
    dict
        Dictionary with parameter names as keys and stringified values.
    """
    params = {
        "InnerShell": innershell,
        "OuterShell": outershell,
    }
    params = {key: str(value) for key, value in params.items()}
    return params


def build_tracers_file(box, path):
    """
    Save tracer positions and velocities to a file in tab-delimited format.

    Parameters
    ----------
    box : object
        Object containing tracer data. Must have attributes `xyz_` (positions)
        and `v_xyz_` (velocities), both as arrays of shape (N, 3).
    path : str
        Path to the output file.

    Returns
    -------
    None
        The function writes the data to a file and returns nothing.
    """
    xyz = box.xyz_
    v_xyz = box.v_xyz_
    if len(v_xyz) > 0:
        data = np.column_stack((xyz, v_xyz))
    else:
        data= np.column_stack((xyz, np.zeros((len(xyz), 3))))

    np.savetxt(path, data, delimiter="\t", fmt=[
    "%20.5f", "%20.5f", "%20.5f", "%20.5f", "%20.5f", "%20.5f"])
