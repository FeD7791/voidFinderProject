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

"""Sparkling Void Finder Wrapper."""

# =============================================================================
# IMPORTS
# =============================================================================

import attr

from voidfindertk.core import VoidFinderABC


# =============================================================================
# SPARKLING
# =============================================================================

@attr.define
class BoxSparkling(VoidFinderABC):
    # Global Params
    _omp_cores = attr.field()
    _boxsize = attr.field()
    _maxradiussearch = attr.field()
    _proxygridsize = attr.field()
    _deltathreshold = attr.field()
    _deltaseed = attr.field()
    _overlaptol = attr.field()
    _formattracers = attr.field(default="ASCII")
    _numfiles = attr.field(default=32)
    _filetracers = attr.field(init=False)
    _filevoids = attr.field(init=False)
    _scalepos = attr.field(default=1.0)
    _scalevel = attr.field(default=1.0)
    # Centering Box params
    _numranstop = attr.field(default=50)
    _radincrement = attr.field(default=0.0)
    _randomseed = attr.field(default=1234)
    # Redshift Params
    _rsdist = attr.field()
    _redshift = attr.field()
    _omegamatter = attr.field()
    _omegalambda = attr.field()
    _hubble = attr.field()
    # Geometrical dist
    _gdist = attr.field()
    _fidomegamatter = attr.field()
    _fidomegalambda = attr.field()
    _fidhubble = attr.field()
    # Write Profiles
    _writeprofiles = attr.field(default=1)
    _maxprofiledist = attr.field(3.0)
    _numprofilebins = attr.field(30.0)
    _pathprofiles = attr.field(init=False)
    # Velocity Mass Centers
    _innershell = attr.field(default=0.8)
    _outershell = attr.field(default=1.2)

    _env = attr.field()

    @property
    def omp_cores(self):
        return self._omp_cores
    @property
    def boxsize(self):
        return self._boxsize
    @property
    def maxradiussearch(self):
        return self._maxradiussearch
    @property
    def proxygridsize(self):
        return self._proxygridsize
    @property
    def deltathreshold(self):
        return self._deltathreshold
    @property
    def deltaseed(self):
        return self._deltaseed
    @property
    def overlaptol(self):
        return self._overlaptol
    @property
    def formattracers(self):
        return self._formattracers
    @property
    def numfiles(self):
        return self._numfiles
    @property
    def filetracers(self):
        return self._filetracers
    @property
    def filevoids(self):
        return self._filevoids
    @property
    def scalepos(self):
        return self._scalepos
    @property
    def scalevel(self):
        return self._scalevel
    # Centering Box params
    @property
    def numranstop(self):
        return self._numranstop
    @property
    def radincrement(self):
        return self._radincrement
    @property
    def randomseed(self):
        return self._randomseed
    # Redshift
    @property
    def rsdist(self):
        return self._rsdist
    @property
    def redshift(self):
        return self._redshift
    @property
    def omegamatter(self):
        return self._omegamatter
    @property
    def omegalambda(self):
        return self._omegalambda
    @property
    def hubble(self):
        return self._hubble
    # Geometrical
    @property
    def gdist(self):
        return self._gdist
    @property
    def fidomegamatter(self):
        return self._fidomegamatter
    @property
    def fidomegalambda(self):
        return self._fidomegalambda
    @property
    def fidhubble(self):
        return self._fidhubble
    # Profiles
    @property
    def writeprofiles(self):
        return self._writeprofiles
    @property
    def maxprofiledist(self):
        return self._maxprofiledist
    @property
    def numprofilebins(self):
        return self._numprofilebins
    @property
    def pathprofiles(self):
        return self._pathprofiles
    # Shell variables
    @property
    def innershell(self):
        return self._innershell
    @property
    def outershell(self):
        return self._outershell
    
    @rsdist.setter
    def rsdist(self, value):
        self._rsdist = value
    @redshift.setter
    def redshift(self, value):
        self._redshift = value
    @omegamatter.setter
    def omegamatter(self, value):
        self._omegamatter = value
    @omegalambda.setter
    def omegalambda(self, value):
        self._omegalambda = value
    @hubble.setter
    def hubble(self, value):
        self._hubble = value
    
    # TODO : MOVE THIS TO ABC
    @property
    def env(self):
        self._env

    def __attrs_post_init__(self):
        super().__attrs_post_init__()
        self._filetracers = self._full_run_workdir / "tracers.dat"
        self._filevoids = self._full_run_workdir / "voids.dat"
        self._pathprofiles = self._full_run_workdir / "profiles.dat"

    def preprocess(self, box):
        