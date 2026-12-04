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
import decimal
import struct

import numpy as np

import pandas as pd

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
    minradius,
    proxygridsize,
    deltathreshold,
    deltaseed,
    overlaptol,
    seedingmethod,
    formattracers,
    numfiles,
    filetracers,
    filevoids,
    scalepos,
    scalevel,
):
    """Build dictionary of global and box-related simulation parameters.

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
    seedingmethod : str
        Density field estimation to select void candidates
        ("VORONOI" or "GRID").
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
        "MinRadius": minradius,
        "ProxyGridSize": proxygridsize,
        "DeltaThreshold": deltathreshold,
        "DeltaSeed": deltaseed,
        "OverlapTol": overlaptol,
        "SeedingMethod": seedingmethod,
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
    """Build dictionary of parameters for the box recentering process.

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
    """Build the redshift-space distortion and cosmological parameters dict.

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
    """Save tracer positions and velocities to a file in tab-delimited format.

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
        data = np.column_stack((xyz, np.zeros((len(xyz), 3))))

    np.savetxt(
        path,
        data,
        delimiter="\t",
        fmt=["%20.5f", "%20.5f", "%20.5f", "%20.5f", "%20.5f", "%20.5f"],
    )


# =============================================================================
# SURVEY
# =============================================================================


def build_survey_param_file(input_values: dict, filepath):
    """Write the Sparkling survey parameters file.

    Parameters
    ----------
    input_values : dict
        Parameter values keyed by lowercase Sparkling parameter name
        (e.g. ``ompcores``, ``filegalaxies``). Must contain every survey
        parameter; extra keys are ignored.
    filepath : str or pathlib.Path
        Path of the parameters file to write.
    """
    vars = [
        "OMPcores",
        "MaxRadiusSearch",
        "ProxyGridSize",
        "DeltaThreshold",
        "DeltaSeed",
        "OverlapTol",
        "SeedingMethod",
        "SurveyName",
        "FileGalaxies",
        "FileRandoms",
        "FileVoids",
        "MaskResolution",
        "WriteVoronoi",
        "NumRanStop",
        "RadIncrement",
        "RandomSeed",
        "RedshiftMin",
        "RedshiftMax",
        "OmegaMatter",
        "OmegaLambda",
        "Hubble",
        "WriteProfiles",
        "MaxProfileDist",
        "NumProfileBins",
        "PathProfiles",
        "InnerShell",
        "OuterShell",
    ]

    vars_ = {var.lower(): var for var in vars}
    vars_ = {vars_[vals]: input_values[vals] for vals in vars_.keys()}

    with open(filepath, "w") as f:
        _write_space_config(file=f, config=vars_)


def available_survey_vars():
    """Return the input columns required by each survey type.

    Returns
    -------
    dict
        Maps ``GENERIC``, ``SDSS``, ``BOSS`` and ``PATCHY`` to the list of
        lowercase column names Sparkling reads for that survey.
    """
    survey_columns = {
        "GENERIC": [
            "RA",
            "DEC",
            "Redshift",
        ],
        "SDSS": [
            "RA",
            "DEC",
            "Redshift",
        ],
        "BOSS": [
            "RA",
            "DEC",
            "Redshift",
            "Nz",
            "Completness",
            "W1",
            "W2",
        ],
        "PATCHY": [
            "RA",
            "DEC",
            "Redshift",
            "Nz",
            "Completness",
            "W1",
            "W2",
        ],
    }

    return {
        key: list(map(lambda x: x.lower(), value))
        for key, value in survey_columns.items()
    }


def check_survey_vars(tracers, surveyname):
    """Check that a catalogue has the columns required by a survey type.

    Parameters
    ----------
    tracers : object
        Catalogue with a ``data`` DataFrame.
    surveyname : str
        Survey type, one of the keys of :func:`available_survey_vars`.

    Returns
    -------
    object
        The same ``tracers`` object.

    Raises
    ------
    ValueError
        If a required column is missing.
    """
    survey_vars = available_survey_vars()[surveyname]

    if not (set(survey_vars) <= set(tracers.data.columns)):
        raise ValueError(f"Missing varaiables required for {surveyname}\
            got {list(survey_vars)} and required are {list(survey_vars)}")

    return tracers


def save_survey(survey_df, survey_name, filepath):
    """Save survey data in the input format Sparkling expects.

    ``BOSS`` writes a text file with the number of rows as header,
    ``GENERIC`` and ``SDSS`` write a plain text file, and ``PATCHY``
    writes a Fortran-style binary file. Other names write nothing.

    Parameters
    ----------
    survey_df : pandas.DataFrame
        Survey data containing the columns required by ``survey_name``.
    survey_name : str
        Survey type: ``GENERIC``, ``SDSS``, ``BOSS`` or ``PATCHY``.
    filepath : str or pathlib.Path
        Output file path.
    """
    if survey_name == "BOSS":
        survey_vars = available_survey_vars()[survey_name]
        with open(filepath, "w") as f:
            f.write(f"{len(survey_df)}\n")
            survey_df[survey_vars].to_csv(
                f,
                sep=" ",
                header=False,
                index=False,
                lineterminator="\n",
            )

    elif survey_name in ("GENERIC", "SDSS"):
        survey_vars = available_survey_vars()[survey_name]
        survey_df[survey_vars].to_csv(
            filepath,
            sep=" ",
            header=False,
            index=False,
            lineterminator="\n",
        )

    elif survey_name == "PATCHY":
        _save_patchy(survey_df=survey_df, filepath=filepath)


def _save_patchy(survey_df, filepath):
    """Save PATCHY survey data in the binary format of the void finder."""
    data = survey_df.to_numpy(dtype="float64")
    block_size = 7 * 8  # 7 doubles = 56 bytes
    n = len(data)

    with open(filepath, "wb") as f:
        # Header
        f.write(struct.pack("i", block_size))
        f.write(struct.pack("i", n))
        f.write(struct.pack("i", block_size))

        # Records
        for row in data:
            f.write(struct.pack("i", block_size))
            f.write(struct.pack("7d", *row))
            f.write(struct.pack("i", block_size))


def read_survey_voids(filepath):
    """Read a Sparkling survey void catalogue into a DataFrame.

    Parameters
    ----------
    filepath : str or pathlib.Path
        Path to the Sparkling survey voids file.

    Returns
    -------
    pandas.DataFrame
        Columns ``Rad``, ``RA``, ``DEC``, ``Redshift``, ``X``, ``Y``,
        ``Z``, ``Delta``, ``Dtype``, ``Poisson``, ``Offset`` and ``Class``.
    """
    voids_variables = [
        "Rad",
        "RA",
        "DEC",
        "Redshift",
        "X",
        "Y",
        "Z",
        "Delta",
        "Dtype",
        "Poisson",
        "Offset",
        "Class",
    ]
    voids_df = pd.read_csv(
        filepath,
        sep=r"\s+",
        header=None,
        names=voids_variables,
    )
    return voids_df


def fix_redshift_limits(
    cat_redshift: np.ndarray, random_redshift: np.ndarray | None, fix="min"
):
    """Captures floor and ceil of redshift values with precision."""
    cat_ran = (
        np.concatenate((cat_redshift, random_redshift))
        if random_redshift is not None
        else cat_redshift
    )

    if fix == "min":
        operation1 = np.min
        operation2 = np.floor

    elif fix == "max":
        operation1 = np.max
        operation2 = np.ceil

    else:
        raise ValueError("fix parameter should be either 'min' or 'max'")
    exponent = np.abs(
        decimal.Decimal(str(operation1(cat_ran))).as_tuple().exponent
    )
    return operation2(operation1(cat_ran) * 10**exponent) / 10**exponent
