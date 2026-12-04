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

"""VERSUS Void Finder interface.

VERSUS: spherical void finder on a density mesh (Findlay et al.,
https://github.com/FeD7791/VFTK-VERSUS).
"""

# =============================================================================
# IMPORTS
# =============================================================================

import attrs

import numpy as np

from . import _postprocess as postprocess
from . import _wrapper as wrapper
from ..core.finders import FileBasedVoidFinderABC

# =============================================================================
# CONSTANTS
# =============================================================================


@attrs.define(frozen=True)
class FILENAMES:
    """Files of ``_run.py``, relative to the run working directory."""

    params = "params.json"
    positions = "positions.npy"
    voids = "versus_voids.npy"
    vsf = "versus_vsf.npy"
    membership = "versus_membership.npy"


# =============================================================================
# VERSUS
# =============================================================================


@attrs.define(repr=False, kw_only=True)
class VersusVoidFinder(FileBasedVoidFinderABC):
    """VERSUS box void finder.

    The parameters are those of ``SphericalVoids`` and
    ``SphericalVoids.run_voidfinding`` of VERSUS, in box mode (periodic,
    no randoms, no reconstruction). Box size and centre are taken from the
    Box in :meth:`preprocess`.

    Parameters
    ----------
    radii : array_like, optional
        Radii of the spheres searched, in Box units. If None VERSUS uses
        20-62 in steps of 2, truncated at the cell size and at the radius
        of spurious voids.
    cellsize : float, default 4.0
        Size of the mesh cells. The mesh has ``boxsize // cellsize`` cells
        per side, rounded down to an even number.
    void_delta : float, default -0.8
        Maximum density contrast of a void. Positive values find peaks.
    void_overlap : bool or float, default True
        Allowed volume fraction of overlap between voids. True allows
        overlap up to the void centre, False no overlap.
    void_merge : bool or float, default 0.9
        Overlapping voids are merged if the overlap exceeds
        ``(1 - void_merge)`` of the void volume. True always merges,
        False never.
    config_space_resizing : bool, default False
        Resize voids counting the tracers instead of the smoothed mesh.
    threads : int, default 4
        Threads used by VERSUS (0: all the CPUs).
    environment, workdir, run_work_dir, workdir_clean
        See :class:`FileBasedVoidFinderABC`.
    """

    _radii = attrs.field(default=None, alias="radii")
    _cellsize: float = attrs.field(default=4.0, alias="cellsize")
    _void_delta: float = attrs.field(default=-0.8, alias="void_delta")
    _void_overlap: bool | float = attrs.field(
        default=True, alias="void_overlap"
    )
    _void_merge: bool | float = attrs.field(default=0.9, alias="void_merge")
    _config_space_resizing: bool = attrs.field(
        default=False, alias="config_space_resizing"
    )
    _threads: int = attrs.field(default=4, alias="threads")

    # Inferred from the Box in preprocess
    _boxsize: float = attrs.field(init=False, default=None)
    _origin: float = attrs.field(init=False, default=0.0)

    @property
    def radii(self):
        """Return the ``radii`` attribute."""
        return self._radii

    @property
    def cellsize(self):
        """Return the ``cellsize`` attribute."""
        return self._cellsize

    @property
    def void_delta(self):
        """Return the ``void_delta`` attribute."""
        return self._void_delta

    @property
    def void_overlap(self):
        """Return the ``void_overlap`` attribute."""
        return self._void_overlap

    @property
    def void_merge(self):
        """Return the ``void_merge`` attribute."""
        return self._void_merge

    @property
    def config_space_resizing(self):
        """Return the ``config_space_resizing`` attribute."""
        return self._config_space_resizing

    @property
    def threads(self):
        """Return the ``threads`` attribute."""
        return self._threads

    @property
    def boxsize(self):
        """Return the ``boxsize`` attribute."""
        return self._boxsize

    @property
    def boxcenter(self):
        """Return the centre of the box (``origin + boxsize / 2``)."""
        return self._origin + self._boxsize / 2.0

    def __attrs_post_init__(self):
        """Post init Method."""
        # Use postinit of abc to set environment and workdir
        super().__attrs_post_init__()

    def __del__(self):
        """Clean up resources when the object is deleted."""
        return super().__del__()

    # -------------------------------------------------------------------------
    # VoidFinder interface
    # -------------------------------------------------------------------------

    def _set_box_params(self, box):
        self._boxsize = float(box.size)
        self._origin = wrapper.box_origin(box)

    def preprocess(self, box):
        """Take the box geometry and save the tracer positions."""
        self._set_box_params(box)
        wrapper.save_positions(
            box.xyz_, self._full_run_workdir / FILENAMES.positions
        )
        return box

    def model_find(self, box):
        """Write the parameters and run VERSUS with ``_run.py``."""
        radii = self._radii
        wrapper.build_params_file(
            self._full_run_workdir / FILENAMES.params,
            {
                "boxsize": self._boxsize,
                "boxcenter": self.boxcenter,
                "radii": None if radii is None else np.ravel(radii).tolist(),
                "cellsize": self._cellsize,
                "void_delta": self._void_delta,
                "void_overlap": self._void_overlap,
                "void_merge": self._void_merge,
                "config_space_resizing": self._config_space_resizing,
                "threads": self._threads,
            },
        )
        script = wrapper.copy_run_script(self._full_run_workdir)

        self._env.python(
            exe=str(script),
            args=["--input-dir", str(self._full_run_workdir)],
            working_dir=self._full_run_workdir,
        )
        return {"box": box}

    def build_voids(self, model_find_parameters):
        """Read VERSUS outputs into the common interface.

        Returns
        -------
        tracers_in_voids : tuple of numpy.ndarray
            Indices of the tracers in the mesh cells of each void
            (``cell_membership`` of VERSUS).
        centers : numpy.ndarray, shape (n, 3)
            Void centres.
        extra : dict
            ``radius``, ``id``, ``properties`` (catalogue) and
            ``size_function`` (VERSUS dn/dlnR: bin centres, values, errors).
        """
        box = model_find_parameters["box"]
        workdir = self._full_run_workdir

        properties = postprocess.read_voids(workdir / FILENAMES.voids)
        membership = np.load(workdir / FILENAMES.membership)

        tracers_in_voids = postprocess.tracers_in_voids(
            box.xyz_,
            membership,
            properties["id"].to_numpy(),
            self._boxsize,
            self._origin,
        )
        centers = properties[["x", "y", "z"]].to_numpy()
        extra = {
            "radius": properties["radius"].to_numpy(),
            "id": properties["id"].to_numpy(),
            "properties": properties,
            "size_function": np.load(workdir / FILENAMES.vsf),
        }
        return tracers_in_voids, centers, extra

    def _recover_files(self, box=None):
        """Rebuild the voids from the files of a previous run.

        Parameters
        ----------
        box : voidfindertk.Box, optional
            Original box. If not given, the box saved by ``find`` is used.
        """
        if box is None:
            box = self._load_box()
        self._set_box_params(box)

        tracers_in_voids, centers, extra = self.build_voids(
            model_find_parameters={"box": box}
        )
        return tracers_in_voids, centers, extra, box
