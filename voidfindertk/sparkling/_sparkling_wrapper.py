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

from configparser import ConfigParser

from astropy.cosmology import LambdaCDM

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
        outher_shell_params):


    sections = {
        "GLOBAL PARAMETERS" : global_params,
        "CENTERING" : centering_params,
        "REDSHIFT-SPACE DISTORTIONS" : redshift_params,
        "GEOMETRICAL DISTORTIONS" : geometrical_params,
        "VOID PROFILES" :  void_profiles_params,
        "VOID VELOCITY AND MASS CENTER" : outher_shell_params
    }

    config = ConfigParser(allow_no_value=True)
    config.optionxform = str
    
    for key,value in sections.items():
        _add_section(config=config, section=key, **value)

    with open(path, "w") as configfile:
        config.write(configfile)

def _add_section(config, section, **section_kwargs):
    config.add_section(section=section)
    for key,value in section_kwargs.items():
        config.set(section=section, option=key, value=value)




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
    params = {
        "OMPcores" : omp_cores,
        "BoxSize" : boxsize,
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
    params = {key: str(value) for key,value in params.items()}
    return params


def centering_box_params(
        numranstop,
        radincrement,
        randomseed,
):
    params = {
        "NumRanStop" : numranstop,
        "RadIncrement" : radincrement,
        "RandomSeed" : randomseed,
    }
    params = {key: str(value) for key,value in params.items()}
    return params


def redshift_box_params(
        rsdist,
        redshift,
        omegamatter,
        omegalambda,
        hubble,
):
    params = {
        "RSDist" : rsdist,
        "Redshift" : redshift,
        "OmegaMatter" : omegamatter,
        "OmegaLambda" : omegalambda,
        "Hubble" : hubble,
    }
    params = {key: str(value) for key,value in params.items()}
    return params


def geometrical_dist_box_params(
        gdist,
        fidomegamatter,
        fidomegalambda,
        fidhubble,
):
    params ={
        "GDist" : gdist,
        "FidOmegaMatter" : fidomegamatter,
        "FidOmegaLambda" : fidomegalambda,
        "FidHubble" : fidhubble,
    }
    params = {key: str(value) for key,value in params.items()}
    return params


def void_profiles_box_params(
        writeprofiles,
        maxprofiledist,
        numprofilebins,
        pathprofiles,
):
    params = {
        "WriteProfiles" : writeprofiles,
        "MaxProfileDist" : maxprofiledist,
        "NumProfileBins" : numprofilebins,
        "PathProfiles" : pathprofiles,
    }
    params = {key: str(value) for key,value in params.items()}
    return params

def outher_shell_box_params(
        innershell,
        outershell,
):
    params = {
        "InnerShell" : innershell,
        "OuterShell" : outershell,
    }
    params = {key: str(value) for key,value in params.items()}
    return params


def build_box_with_redshift(*, box, redshift, omegamatter, omegalambda, hubble):
    # Build cosmo
    cosmo = LambdaCDM(H0=hubble, Om0=omegamatter, Ode0=omegalambda)
    boxrd = box.set_redshift(redshift=redshift)
    boxrd = boxrd.add_redshift_dist(cosmo=cosmo)
    return boxrd