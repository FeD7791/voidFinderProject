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

"""Test PopCorn."""

# =============================================================================
# IMPORTS
# =============================================================================

import shutil
import tempfile
from unittest import mock

import numpy as np

import pytest

from voidfindertk.core.catalogue import Box
from voidfindertk.datasets import spherical_cloud
from voidfindertk.environments import Apptainer, FileImages
from voidfindertk.popcorn import PopCorn
from voidfindertk.svf_popcorn import SVFPopCorn

# =============================================================================
# TEST
# =============================================================================


def test_popcorn_initialization(mkbox):
    box = mkbox(seed=60)
    with tempfile.TemporaryDirectory() as tempdir:
        popcorn = PopCorn(workdir=tempdir)
        popcorn.preprocess(box)
        assert popcorn.boxsize == box.size
        shutil.rmtree(popcorn._run_work_dir)
        shutil.rmtree(popcorn._workdir)
    assert popcorn._run_work_dir.parent == popcorn._workdir


def test_popcorn_run(dataset_box):
    box = dataset_box("cosmicv")
    with tempfile.TemporaryDirectory() as tempdir:
        popcorn = PopCorn(
            workdir=tempdir,
            densth=-0.8,
            minradius=1,
            maxradius=5,
            omp_threads=4,
            num_procs=4,
            shot_noise_threshold=10.0,
            # look_for_superpositions=True,
            # clean_duplicates=True
        )
        popcorn.find(box=box)


def test_popcorn_model_find(mkbox, tmp_path):
    from voidfindertk.popcorn import _pc_wrapper, _popcorn

    params = {
        "densth": -0.9,
        "minradius": 5,
        "maxradius": 100,
        "workdir": tmp_path,
        "workdir_clean": False,
        "shot_noise_threshold": 20,
    }
    box_ = mkbox(seed=42)

    with (
        mock.patch.object(SVFPopCorn, "model_find") as svf_popcorn_mock,
        mock.patch.object(_pc_wrapper, "read_and_modify_config") as config,
        mock.patch.object(_popcorn, "_run_popcorn") as run,
    ):
        model = PopCorn(**params)
        result = model.model_find(box=box_)

    svf_popcorn_mock.assert_called_once_with(box=box_)
    assert result is svf_popcorn_mock.return_value
    config.assert_called_once_with(
        config_file_path=model._full_run_workdir / "vars.conf",
        parameter="MINRADIUS",
        new_value="20",
    )
    run.assert_called_once()
    # model_find_parameters.__setitem__.assert_called_once_with(
    #     "build_popcorn", True
    # )


# def test_popcorn_build_voids_true(svf_popcorn_paths_and_names, mkbox):
#     params = {
#         "auxfiles": "true",
#         "boxsize": 1000.0,
#         "densth": -0.9,
#         "minradius": 5,
#         "maxradius": 100,
#         "svf_path": pathlib.Path("."),
#         "workdir": pathlib.Path("."),
#         "workdir_clean": False,
#         "shot_noise_threshold": 20,
#         "cores": 1,
#     }
#     box_ = mkbox(seed=42)
#     model_find_parameters = {
#         "build_popcorn": True,
#         "box": box_,
#         "run_work_dir": ".",
#     }
#     run_work_dir = pathlib.Path(".")
#     pn = svf_popcorn_paths_and_names()

#     # Useful Mocks
#     voids = mock.MagicMock()
#     spheres = mock.MagicMock()

#     with mock.patch.object(SVFPopCorn, "model_find"):
#         with mock.patch.object(SVFPopCorn, "build_voids") as svf_build_voids:
#             svf_build_voids.return_value = [
#                 mock.MagicMock(),
#                 mock.MagicMock(),
#                 {"files_directory_path": "."},
#             ]
#             with mock.patch.multiple(
#                 "voidfindertk.popcorn._pc_wrapper",
#                 read_and_modify_config=mock.DEFAULT,
#                 popcorn_void_finder=mock.DEFAULT,
#                 compute_intersects=mock.DEFAULT,
#                 clean_duplicates=mock.DEFAULT,
#             ) as _pc_wrapper_mock:

#                 with mock.patch(
#                     "voidfindertk.popcorn._pc_postprocessing.get_properties",
#                     return_value=[voids, spheres],
#                 ) as get_properties_mock:

#                     # Run the function
#                     tracers, popcorn_centers, extra = PopCorn(
#                         **params
#                     ).build_voids(model_find_parameters=model_find_parameters)

#     # Testing assertions for build_popcorn = True
#     _pc_wrapper_mock["read_and_modify_config"].assert_called_once_with(
#         config_file_path=run_work_dir / pn.CONFIG,
#         section="INPUT_PARAMS",
#         parameter="MINRADIUS",
#         new_value=str(params["shot_noise_threshold"]),
#     )
#     _pc_wrapper_mock["popcorn_void_finder"].assert_called_once_with(
#         bin_path=pn.SVF,
#         conf_file_path=run_work_dir / pn.CONFIG,
#         work_dir_path=run_work_dir,
#         cores=params["cores"],
#     )
#     _pc_wrapper_mock["compute_intersects"].assert_called_once_with(
#         bin_path=pn.SVF,
#         conf_file_path=run_work_dir / pn.CONFIG,
#         work_dir_path=run_work_dir,
#     )
#     _pc_wrapper_mock["clean_duplicates"].assert_called_once_with(
#         bin_path=pn.SVF,
#         conf_file_path=run_work_dir / pn.CONFIG,
#         work_dir_path=run_work_dir,
#     )
#     get_properties_mock.assert_called_once_with(
#         filename=run_work_dir / pn.POPFILE
#     )

#     voids.sort_values.assert_called_once_with(by=["id"], inplace=True)
#     spheres.sort_values.assert_called_once_with(by=["id"], inplace=True)
#     assert voids == extra["voids"]
#     assert spheres == extra["spheres"]
#     assert tracers == voids.tracers
#     assert run_work_dir == extra["files_directory_path"]


# def test_popcorn_build_voids_false(mkbox):
#     params = {
#         "auxfiles": "true",
#         "boxsize": 1000.0,
#         "densth": -0.9,
#         "minradius": 5,
#         "maxradius": 100,
#         "svf_path": pathlib.Path("."),
#         "workdir": pathlib.Path("."),
#         "workdir_clean": False,
#         "shot_noise_threshold": 20,
#         "cores": 1,
#     }
#     box_ = mkbox(seed=42)
#     model_find_parameters = {
#         "build_popcorn": False,
#         "box": box_,
#         "run_work_dir": ".",
#     }
#     run_work_dir = pathlib.Path(model_find_parameters["run_work_dir"])

#     # Useful Mocks
#     voids = mock.MagicMock()
#     spheres = mock.MagicMock()

#     # Testing for build_popcorn: False
#     model_find_parameters = {
#         "build_popcorn": False,
#         "box": box_,
#         "run_work_dir": ".",
#     }
#     with mock.patch(
#         "voidfindertk.popcorn._pc_postprocessing.get_properties",
#         return_value=[voids, spheres],
#     ):

#         tracers, popcorn_centers, extra = PopCorn(**params).build_voids(
#             model_find_parameters=model_find_parameters
#         )

#     voids.sort_values.assert_called_once_with(by=["id"], inplace=True)
#     spheres.sort_values.assert_called_once_with(by=["id"], inplace=True)
#     assert voids == extra["voids"]
#     assert spheres == extra["spheres"]
#     assert tracers == voids.tracers
#     assert run_work_dir == extra["files_directory_path"]


@pytest.mark.skip(reason="Requires POPCORN Installed")
@pytest.mark.parametrize("cores", [16])
def test_popcorn_working_example(cores, build_box_with_eq_voids):

    delta = -0.9
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, delta=delta, rad=30
    )
    model = PopCorn(
        workdir_clean=False,
        boxsize=1000,
        densth=delta,
        minradius=5,
        maxradius=100,
        shot_noise_threshold=15,
        cores=cores,
    )

    model.find(box=box)


@pytest.mark.skip(reason="Requires POPCORN Installed")
def test_popcorn_box_tracers_mapping(build_box_with_eq_voids):

    delta = -0.8
    cloud = spherical_cloud.build_cloud(lmin=0, lmax=1000, n_points=100**3)
    box, threshold, centers, cloud_with_voids = build_box_with_eq_voids(
        cloud=cloud, delta=delta, rad=30, log_mass_min=10, log_mass_max=50
    )

    model = PopCorn(
        workdir_clean=True,
        boxsize=1000,
        densth=delta,
        minradius=5,
        maxradius=100,
        shot_noise_threshold=15,
    )

    void = model.find(box=box)
    df = void.extra_.voids
    df["tracers2"] = void.tracers
    assert all(df.tracers == df.tracers2)


def _single_void_box():
    """Box of size 200 with an empty sphere of radius 25 at its centre."""
    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (100_000, 3))
    centre = np.array([100.0, 100.0, 100.0])
    xyz = xyz[np.linalg.norm(xyz - centre, axis=1) > 25]
    box = Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    return box, centre


@pytest.mark.skipif(
    shutil.which("apptainer") is None, reason="Apptainer not available"
)
@pytest.mark.parametrize("clean_duplicates", [True, False])
def test_popcorn_apptainer(tmp_path, clean_duplicates):
    box, centre = _single_void_box()
    model = PopCorn(
        workdir=tmp_path,
        densth=-0.9,
        minradius=5,
        maxradius=50,
        shot_noise_threshold=8,
        clean_duplicates=clean_duplicates,
    )
    assert isinstance(model.env, Apptainer)
    assert model.env.image is FileImages.popcorn_001

    voids = model.find(box=box)

    popcorn_voids = voids.extra_.voids
    biggest = np.argmax(popcorn_voids.volume.to_numpy())
    radius = (3 * popcorn_voids.volume.iloc[biggest] / (4 * np.pi)) ** (1 / 3)
    np.testing.assert_allclose(voids.centers_[biggest], centre, atol=5)
    np.testing.assert_allclose(radius, 25, atol=5)
    # The tracers of the void are those on the border of the empty sphere
    tracers = popcorn_voids.tracers.iloc[biggest]
    distances = np.linalg.norm(box.xyz_[tracers] - centre, axis=1)
    assert np.all((distances > 24) & (distances < 30))


# =============================================================================
# OUTPUT TYPE
# =============================================================================


def _empty_sphere_box():
    """200 Mpc box with an empty sphere of radius 25 at the centre."""
    import numpy as np

    from voidfindertk.core.catalogue import Box

    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 200, (30_000, 3))
    xyz = xyz[np.linalg.norm(xyz - 100.0, axis=1) > 25]
    return Box(
        size=200.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


def test_find_returns_voids_single(tmp_path):
    """The search returns a VoidsSingle, the toolkit voids class."""
    import shutil

    import pytest

    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.environments import FileImages
    from voidfindertk.popcorn import PopCorn

    if shutil.which("apptainer") is None:
        pytest.skip("Apptainer not available")
    if not FileImages.popcorn_001.filepath.is_file():
        pytest.skip("popcorn_001 image not available")

    voids = PopCorn(workdir=tmp_path).find(_empty_sphere_box())

    assert isinstance(voids, VoidsSingle)
    assert len(voids) > 0
    assert len(voids.properties_.tracers.tracers) == len(voids)


# =============================================================================
# SPHERICAL TO POPCORN
# =============================================================================


def _spherical_voids(radius=(10.0, 12.0)):
    """VoidsSingle with two spheres in a small random box."""
    from voidfindertk.core.voids.periodic import VoidsSingle

    rng = np.random.default_rng(0)
    xyz = rng.uniform(0, 100, (500, 3))
    box = Box(
        size=100.0,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )
    centers = np.array([[20.0, 30.0, 40.0], [60.0, 70.0, 80.0]])
    return VoidsSingle(
        method="Spherical",
        box=box,
        centers_=centers,
        extra_={"radius": np.asarray(radius)},
    )


def _fake_build_popcorn(workdir, clean_duplicates):
    """Output of ``_build_popcorn`` for two Popcorn voids."""
    centers = np.array([[21.0, 31.0, 41.0], [61.0, 71.0, 81.0]])
    extra = {
        "volume": np.array([5000.0, 8000.0]),
        "tracers": [np.array([0, 1]), np.array([2])],
    }
    return centers, extra


def test_spherical_to_popcorn_rejects_non_voids_single():
    from voidfindertk.popcorn import spherical_to_popcorn

    with pytest.raises(TypeError, match="VoidsSingle"):
        spherical_to_popcorn(voids=object(), shot_noise_threshold=5)


def test_spherical_to_popcorn_requires_radius():
    from voidfindertk.popcorn import spherical_to_popcorn

    voids = _spherical_voids(radius=(10.0, np.nan))
    with pytest.raises(ValueError, match="radius"):
        spherical_to_popcorn(
            voids=voids, shot_noise_threshold=5, host=mock.Mock()
        )


def test_spherical_to_popcorn_returns_voids_single(tmp_path):
    from voidfindertk.core.voids.periodic import VoidsSingle
    from voidfindertk.io import load_from_pickle
    from voidfindertk.popcorn import _popcorn, spherical_to_popcorn
    from voidfindertk.svf_popcorn import FileNames

    voids = _spherical_voids()
    with (
        mock.patch.object(_popcorn, "_run_popcorn") as run,
        mock.patch.object(
            _popcorn, "_build_popcorn", side_effect=_fake_build_popcorn
        ),
    ):
        pop = spherical_to_popcorn(
            voids=voids,
            workdir=tmp_path,
            integrated_density=-0.8,
            shot_noise_threshold=5,
            host=mock.Mock(),
        )

    run.assert_called_once()
    assert isinstance(pop, VoidsSingle)
    assert pop.method == "PopCorn"
    assert pop.box is voids.box
    assert len(pop) == 2
    assert pop.extra_.shot_noise_threshold == 5.0
    assert [list(t) for t in pop.properties_.tracers.tracers] == [[0, 1], [2]]

    # The seed spheres are the centers and radii of the input voids
    spheres = np.loadtxt(tmp_path / FileNames.SPHFILE)
    np.testing.assert_allclose(spheres[:, 1], [10.0, 12.0])
    np.testing.assert_allclose(spheres[:, 2:5], np.asarray(voids.centers_))
    np.testing.assert_allclose(spheres[:, 5], -0.8)

    # The result is saved in the workdir
    saved = load_from_pickle(tmp_path / "popcorn.pkl")
    assert isinstance(saved, VoidsSingle)
    assert len(saved) == 2


def test_spherical_to_popcorn_infers_shot_noise_radius():
    from voidfindertk.core.voids.distributions import DistributionsPreset
    from voidfindertk.popcorn import _popcorn, spherical_to_popcorn
    from voidfindertk.utils.format_outputs import Namespace

    voids = _spherical_voids()
    with (
        mock.patch.object(
            DistributionsPreset,
            "radius",
            return_value=Namespace(shot_noise_radius=7.5),
        ),
        mock.patch.object(_popcorn, "_run_popcorn"),
        mock.patch.object(
            _popcorn, "_build_popcorn", side_effect=_fake_build_popcorn
        ),
    ):
        pop = spherical_to_popcorn(voids=voids, host=mock.Mock())

    assert pop.extra_.shot_noise_threshold == 7.5


def test_spherical_to_popcorn_infer_without_fit_raises():
    from voidfindertk.core.voids.distributions import DistributionsPreset
    from voidfindertk.popcorn import spherical_to_popcorn
    from voidfindertk.utils.format_outputs import Namespace

    voids = _spherical_voids()
    with mock.patch.object(
        DistributionsPreset,
        "radius",
        return_value=Namespace(shot_noise_radius=None),
    ):
        with pytest.raises(ValueError, match="shot_noise_threshold"):
            spherical_to_popcorn(voids=voids, host=mock.Mock())
