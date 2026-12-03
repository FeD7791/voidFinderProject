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

"""Tests for voidfindertk.core.finders.vfinder_abc."""

# =============================================================================
# IMPORTS
# =============================================================================

import pathlib
import pickle
import re
import shutil

import numpy as np

import pandas as pd

import pytest

from voidfindertk.core.catalogue import Box, Catalogue
from voidfindertk.core.finders import vfinder_abc
from voidfindertk.core.finders.vfinder_abc import (
    FileBasedVoidFinderABC,
    SurveyVoidFinder,
    VoidFinderABC,
)
from voidfindertk.core.voids.periodic import VoidsSingle
from voidfindertk.core.voids.survey import SurveyVoids
from voidfindertk.environments import Apptainer, FileImages, Host
from voidfindertk.environments.images import SingleImage

# =============================================================================
# FAKE FINDERS
# =============================================================================

CENTERS = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
TRACERS = (np.array([0, 1]), np.array([2]))


class FakeFinder(VoidFinderABC):
    """In-memory finder that records the steps."""

    def preprocess(self, box):
        # mutate the (deep copied) input: the caller's box is untouched
        box._x[:] = 0
        return box

    def model_find(self, box):
        return {"box": box, "step": "model_find"}

    def build_voids(self, model_find_parameters):
        assert model_find_parameters["step"] == "model_find"
        return TRACERS, CENTERS, {"radius": np.array([1.0, 2.0])}


class FakeFileFinder(FileBasedVoidFinderABC):
    """File based finder: writes the centres and reads them back."""

    def preprocess(self, box):
        return box

    def model_find(self, box):
        np.savetxt(self.full_run_workdir / "centers.txt", CENTERS)
        return {"box": box}

    def build_voids(self, model_find_parameters):
        tracers, centers, extra, _ = self._recover_files(
            box=model_find_parameters["box"]
        )
        return tracers, centers, extra

    def _recover_files(self, box=None):
        box = self._load_box() if box is None else box
        centers = np.loadtxt(self.full_run_workdir / "centers.txt")
        return TRACERS, centers, {"n": len(centers)}, box


class FakeSurveyFinder(SurveyVoidFinder):
    """Survey finder returning a void at the catalogue minimum."""

    def preprocess(self, catalogue, randoms):
        return catalogue, randoms

    def model_find(self, catalogue, randoms):
        return {"centers": catalogue.xyz_[:1]}

    def build_voids(self, centers):
        return (np.array([0]),), centers, {"radius": np.array([1.0])}

    def _recover_files(self):
        pass  # pragma: no cover


def _box(n=50, size=100.0, seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0, size, (n, 3))
    return Box(
        size=size,
        x=xyz[:, 0],
        y=xyz[:, 1],
        z=xyz[:, 2],
        vx=None,
        vy=None,
        vz=None,
        mass=None,
    )


def _catalogue(xyz, name="cat"):
    data = pd.DataFrame(xyz, columns=["x", "y", "z"])
    return Catalogue(data=data, name=name, cosmo=None)


# =============================================================================
# DEEPCOPY ARGS
# =============================================================================


def test_deepcopy_args_copies_all_but_self():
    seen = {}

    @vfinder_abc.deepcopy_args
    def func(self, a, *, b):
        seen.update(self=self, a=a, b=b)
        a.append(1)
        b["k"] = 2

    me, a, b = object(), [], {}
    func(me, a, b=b)
    assert seen["self"] is me
    assert seen["a"] is not a and seen["b"] is not b
    assert a == [] and b == {}
    assert func.__name__ == "func"
    assert func.__isabstractmethod__ is False


def test_deepcopy_args_keeps_abstract_flag():
    assert VoidFinderABC.preprocess.__isabstractmethod__ is True
    assert "preprocess" in VoidFinderABC.__abstractmethods__


def test_subclass_preprocess_is_wrapped():
    box = _box()
    x_before = box.arr_.x.copy()
    finder = FakeFinder(environment=Host())
    out = finder.preprocess(box)
    assert (out.arr_.x == 0).all()
    np.testing.assert_array_equal(box.arr_.x, x_before)
    assert FakeFinder.preprocess.__wrapped__.__name__ == "preprocess"


def test_inherited_preprocess_not_wrapped_twice():
    class Child(FakeFinder):
        pass

    assert "preprocess" not in Child.__dict__
    assert Child.preprocess is FakeFinder.preprocess


# =============================================================================
# VOID FINDER ABC
# =============================================================================


def test_abstract_class_not_instantiable():
    with pytest.raises(TypeError):
        VoidFinderABC(environment=Host())


def test_environment_property_and_validator():
    env = Host()
    assert FakeFinder(environment=env).env is env
    with pytest.raises(TypeError):
        FakeFinder(environment="host")


def test_unknown_finder_without_environment():
    with pytest.raises(NotImplementedError):
        FakeFinder()


def test_known_finder_default_apptainer(monkeypatch):
    calls = []
    monkeypatch.setattr(
        SingleImage, "get_image", lambda self: calls.append(self.name)
    )

    class AVISM(FakeFinder):
        pass

    finder = AVISM()
    assert isinstance(finder.env, Apptainer)
    assert finder.env.image is FileImages.avism_001
    assert calls == ["avism"]


def test_void_finder_models_mapping():
    models = vfinder_abc.VOID_FINDER_MODELS
    assert models["VersusVoidFinder"] is FileImages.versus_001
    assert models["PopCorn"] is models["SVFPopCorn"]
    assert all(isinstance(v, SingleImage) for v in models.values())


@pytest.mark.parametrize("box_copy", [False, True])
def test_find(box_copy):
    box = _box()
    voids = FakeFinder(environment=Host()).find(box, box_copy=box_copy)
    assert isinstance(voids, VoidsSingle)
    assert voids.method == "FakeFinder"
    np.testing.assert_array_equal(voids.centers_, CENTERS)
    assert len(voids.properties_.tracers.tracers) == 2
    np.testing.assert_array_equal(voids.extra_.radius, [1.0, 2.0])
    # preprocess works on a copy
    assert (voids.box.arr_.x == 0).all()
    assert not (box.arr_.x == 0).all()


# =============================================================================
# FILE BASED VOID FINDER ABC
# =============================================================================


def test_file_based_named_run_work_dir(tmp_path):
    finder = FakeFileFinder(
        workdir=str(tmp_path), run_work_dir="run", environment=Host()
    )
    assert finder.workdir == tmp_path
    assert finder.run_work_dir == "run"
    assert finder.full_run_workdir == tmp_path / "run"
    assert finder.full_run_workdir.is_dir()
    assert finder.workdir_clean is False
    # an existing run work dir is reused
    again = FakeFileFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    assert again.full_run_workdir == finder.full_run_workdir


def test_file_based_relative_workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "rel").mkdir()
    finder = FakeFileFinder(
        workdir="rel", run_work_dir="run", environment=Host()
    )
    assert finder.workdir == tmp_path / "rel"
    assert finder.workdir.is_absolute()
    assert finder.full_run_workdir == tmp_path / "rel" / "run"


def test_generated_run_work_dir_name(tmp_path):
    finder = FakeFileFinder(workdir=tmp_path, environment=Host())
    run = finder.run_work_dir
    assert isinstance(run, pathlib.Path)
    assert run.parent == tmp_path
    assert finder.full_run_workdir == run
    assert run.is_dir()
    # {ClassName}_{YYYYmmddTHHMMSS}_{6 random [a-z0-9]}
    assert re.fullmatch(r"FakeFileFinder_\d{8}T\d{6}_[a-z0-9]{6}", run.name)


def test_create_run_work_dir_unique(tmp_path):
    finder = FakeFileFinder(workdir=tmp_path, environment=Host())
    names = {finder._create_run_work_dir() for _ in range(5)}
    assert len(names) == 5
    assert all(p.is_dir() and p.parent == tmp_path for p in names)


def test_create_run_work_dir_creates_missing_workdir(tmp_path):
    finder = FakeFileFinder(workdir=tmp_path / "a" / "b", environment=Host())
    assert finder.workdir.is_dir()
    assert finder.full_run_workdir.parent == tmp_path / "a" / "b"


def test_create_run_work_dir_collision(tmp_path, monkeypatch):
    finder = FakeFileFinder(workdir=tmp_path, environment=Host())
    # same timestamp and suffix twice: mkdir(exist_ok=False) fails
    monkeypatch.setattr(
        vfinder_abc.random, "choices", lambda population, k: ["a"] * k
    )

    class FixedDatetime(vfinder_abc.datetime.datetime):
        @classmethod
        def now(cls, tz=None):
            return cls(2024, 1, 2, 3, 4, 5)

    monkeypatch.setattr(vfinder_abc.datetime, "datetime", FixedDatetime)
    first = finder._create_run_work_dir()
    assert first.name == "FakeFileFinder_20240102T030405_aaaaaa"
    with pytest.raises(FileExistsError):
        finder._create_run_work_dir()


def test_file_based_temporary_workdir():
    finder = FakeFileFinder(environment=Host())
    try:
        assert finder.workdir.is_dir()
        assert finder.workdir.name.startswith("vftk_FakeFileFinder_")
        assert finder.full_run_workdir.parent == finder.workdir
    finally:
        shutil.rmtree(finder.workdir)


def test_save_and_load_box(tmp_path):
    box = _box()
    finder = FakeFileFinder(workdir=tmp_path, environment=Host())
    finder._save_box(box)
    assert (finder.full_run_workdir / "box.pkl").is_file()
    loaded = finder._load_box()
    np.testing.assert_array_equal(loaded.xyz_, box.xyz_)
    assert loaded.size == box.size

    finder._save_box(box, filename="other.pkl")
    assert finder._load_box("other.pkl").size == box.size
    with pytest.raises(FileNotFoundError):
        finder._load_box("missing.pkl")


def test_file_based_find(tmp_path):
    box = _box()
    finder = FakeFileFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    voids = finder.find(box)
    wd = tmp_path / "run"
    assert voids.method == "FakeFileFinder"
    np.testing.assert_array_equal(voids.centers_, CENTERS)
    assert voids.extra_.n == 2
    assert isinstance(voids, VoidsSingle)
    # tracers in voids are kept as extra_.tracers and read by the
    # default framework
    assert len(voids.properties_.tracers.tracers) == len(CENTERS)
    assert (wd / "box.pkl").is_file()
    assert (wd / "FakeFileFinder.pkl").is_file()
    with open(wd / "FakeFileFinder.pkl", "rb") as f:
        assert isinstance(pickle.load(f), VoidsSingle)


def test_file_based_find_no_pickle(tmp_path):
    finder = FakeFileFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    finder.find(_box(), box_copy=True, to_pickle=False)
    assert not (tmp_path / "run" / "FakeFileFinder.pkl").exists()


def test_file_based_find_requires_box(tmp_path):
    finder = FakeFileFinder(workdir=tmp_path, environment=Host())
    with pytest.raises(ValueError, match="should be type Box"):
        finder.find(np.zeros((10, 3)))


def test_build_from_existing_files(tmp_path):
    box = _box()
    finder = FakeFileFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    finder.find(box, to_pickle=False)

    other = FakeFileFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    voids = other.build_from_existing_files()
    np.testing.assert_array_equal(voids.centers_, CENTERS)
    np.testing.assert_array_equal(voids.box.xyz_, box.xyz_)
    assert not (tmp_path / "run" / "FakeFileFinder.pkl").exists()

    voids = other.build_from_existing_files(to_pickle=True, box=box)
    assert voids.box is box
    assert (tmp_path / "run" / "FakeFileFinder.pkl").is_file()


def test_workdir_clean_generated_run_dir(tmp_path):
    finder = FakeFileFinder(
        workdir=tmp_path, workdir_clean=True, environment=Host()
    )
    run = finder.full_run_workdir
    voids = finder.find(_box())
    assert not run.exists()
    np.testing.assert_array_equal(voids.centers_, CENTERS)
    finder._workdir_clean = False  # avoid a second removal on __del__


def test_workdir_clean_named_run_dir(tmp_path, monkeypatch):
    # the run dir is removed from workdir, whatever the current directory
    cwd = tmp_path / "elsewhere"
    cwd.mkdir()
    (tmp_path / "wd").mkdir()
    monkeypatch.chdir(cwd)
    finder = FakeFileFinder(
        workdir=tmp_path / "wd",
        run_work_dir="run",
        workdir_clean=True,
        environment=Host(),
    )
    try:
        finder.find(_box())
        assert not (tmp_path / "wd" / "run").exists()
    finally:
        finder._workdir_clean = False


@pytest.mark.xfail(
    reason=(
        "__del__ raises AttributeError on an object whose __init__ failed "
        "(no _workdir_clean yet), reported as an unraisable exception"
    ),
    strict=True,
)
@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
def test_del_on_partially_initialised_object():
    finder = FakeFileFinder.__new__(FakeFileFinder)
    try:
        finder.__del__()
    finally:
        # avoid a second failing __del__ when garbage collected
        finder._workdir_clean = False


# =============================================================================
# SURVEY VOID FINDER
# =============================================================================


def test_displacement_vector():
    cat = np.array([[-3.5, 2.0, 1.0], [5.0, 6.0, 7.0]])
    ran = np.array([[0.5, -0.2, 3.0]])
    voids = np.array([[1.0, 1.0, 1.0]])
    disp = vfinder_abc._displacement_vector(cat, ran, voids)
    np.testing.assert_array_equal(disp, [4.0, 1.0, 0.0])
    # all positive: nothing to do
    np.testing.assert_array_equal(
        vfinder_abc._displacement_vector(cat + 10, ran + 10, voids), [0, 0, 0]
    )


def test_find_boxsize():
    cat = np.array([[-3.5, 2.0, 1.0], [5.0, 6.0, 7.2]])
    ran = np.array([[0.5, -0.2, 3.0]])
    voids = np.array([[1.0, 1.0, 1.0]])
    # floor(-3.5) = -4, ceil(7.2) = 8
    assert vfinder_abc._find_boxsize(cat, ran, voids) == 12.0


def test_survey_find(tmp_path):
    rng = np.random.default_rng(5)
    cat_xyz = rng.uniform(-20, 30, (40, 3))
    ran_xyz = rng.uniform(-25, 30, (80, 3))
    catalogue, randoms = _catalogue(cat_xyz), _catalogue(ran_xyz, "ran")

    finder = FakeSurveyFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    voids = finder.find(catalogue, randoms)
    assert isinstance(voids, SurveyVoids)
    assert voids.method == "FakeSurveyFinder"

    all_xyz = np.vstack([cat_xyz, ran_xyz])
    disp = np.where(
        np.floor(all_xyz.min(axis=0)) < 0,
        -np.floor(all_xyz.min(axis=0)),
        0,
    )
    np.testing.assert_array_equal(voids.displacement_vector, disp)
    # every position is displaced the same way, centres included
    np.testing.assert_allclose(voids.catalogue.xyz_, cat_xyz + disp)
    np.testing.assert_allclose(voids.randoms.xyz_, ran_xyz + disp)
    np.testing.assert_allclose(voids.centers_, cat_xyz[:1] + disp)
    assert (voids.box.xyz_ >= 0).all()
    np.testing.assert_allclose(voids.box.xyz_, cat_xyz + disp)
    assert len(voids.box_randoms) == 80
    # the input catalogues are not modified
    np.testing.assert_array_equal(catalogue.xyz_, cat_xyz)
    assert (tmp_path / "run" / "FakeSurveyFinder.pkl").is_file()


def test_survey_find_no_pickle(tmp_path):
    rng = np.random.default_rng(6)
    catalogue = _catalogue(
        np.r_[[[0.0, 0.0, 0.0]], rng.uniform(0, 10, (9, 3))]
    )
    randoms = _catalogue(rng.uniform(0, 10, (20, 3)))
    finder = FakeSurveyFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    voids = finder.find(catalogue, randoms, to_pickle=False)
    np.testing.assert_array_equal(voids.displacement_vector, [0, 0, 0])
    assert not (tmp_path / "run" / "FakeSurveyFinder.pkl").exists()


@pytest.mark.xfail(
    reason=(
        "SurveyVoidFinder.find takes boxsize = ceil(max) - floor(min) but "
        "only shifts negative coordinates: data in [1, 10) gets a box of "
        "side 9 and the tracers above 9 are wrapped periodically"
    ),
    strict=True,
)
@pytest.mark.filterwarnings("ignore:Box 'cat'")
def test_survey_find_positive_offset_not_wrapped(tmp_path):
    rng = np.random.default_rng(6)
    cat_xyz = rng.uniform(1, 10, (10, 3))
    catalogue = _catalogue(cat_xyz)
    randoms = _catalogue(rng.uniform(1, 10, (20, 3)))
    finder = FakeSurveyFinder(
        workdir=tmp_path, run_work_dir="run", environment=Host()
    )
    voids = finder.find(catalogue, randoms, to_pickle=False)
    disp = voids.displacement_vector
    np.testing.assert_allclose(voids.box.xyz_, cat_xyz + disp)


def test_survey_find_requires_catalogues(tmp_path):
    finder = FakeSurveyFinder(workdir=tmp_path, environment=Host())
    catalogue = _catalogue(np.ones((3, 3)))
    with pytest.raises(ValueError, match="should be class Catalogue"):
        finder.find(catalogue, _box())
    with pytest.raises(ValueError, match="should be class Catalogue"):
        finder.find(np.ones((3, 3)), catalogue)


# =============================================================================
# VOIDS SINGLE OUTPUT
# =============================================================================


def test_voids_single_tracers_in_extra():
    voids = vfinder_abc._voids_single(
        method="m",
        box=_box(),
        tracers_in_voids=[np.array([0, 1]), np.array([2])],
        centers=[[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
        extra={"radius": np.array([1.0, 2.0])},
    )
    assert isinstance(voids, VoidsSingle)
    np.testing.assert_array_equal(voids.extra_.tracers[0], [0, 1])
    np.testing.assert_array_equal(voids.properties_.radius, [1.0, 2.0])


@pytest.mark.parametrize("tracers", [None, [], ()])
def test_voids_single_without_tracers(tracers):
    voids = vfinder_abc._voids_single(
        method="m",
        box=_box(),
        tracers_in_voids=tracers,
        centers=[[1.0, 1.0, 1.0]],
        extra=None,
    )
    assert "tracers" not in voids.extra_.to_dict
    assert len(voids.properties_.tracers.tracers[0]) == 0


def test_voids_single_keeps_finder_tracers_entry():
    voids = vfinder_abc._voids_single(
        method="m",
        box=_box(),
        tracers_in_voids=[np.array([5])],
        centers=[[1.0, 1.0, 1.0]],
        extra={"tracers": [np.array([0])]},
    )
    np.testing.assert_array_equal(voids.extra_.tracers[0], [0])


def test_voids_single_no_voids():
    voids = vfinder_abc._voids_single(
        method="m",
        box=_box(),
        tracers_in_voids=None,
        centers=np.empty((0, 3)),
        extra={},
    )
    assert len(voids) == 0
