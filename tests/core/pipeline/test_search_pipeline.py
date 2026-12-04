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

"""Tests for voidfindertk.core.pipeline.search_pipeline."""

# =============================================================================
# IMPORTS
# =============================================================================

import copy
from unittest import mock

import pandas as pd

import pytest

from voidfindertk.core.pipeline import search_pipeline
from voidfindertk.core.pipeline.search_pipeline import (
    SearchPipeline,
    VoidFindersParameters,
)
from voidfindertk.utils.format_outputs import Namespace

# =============================================================================
# HELPERS
# =============================================================================


def _fresh_params():
    """Build a VoidFindersParameters that does not share mutable defaults."""
    defaults = VoidFindersParameters().to_dict
    return VoidFindersParameters(
        **{k: Namespace(**copy.deepcopy(v)) for k, v in defaults.items()}
    )


def _pipeline(tmp_path, **kwargs):
    pipe = SearchPipeline(models=kwargs.pop("models", []), **kwargs)
    pipe._models_parameters = _fresh_params()
    return pipe


class PopCorn:
    """Fake model whose name matches the PopCorn finder."""

    instances = []

    def __init__(self, **kwargs):
        self.kwargs = kwargs
        self.found = []
        PopCorn.instances.append(self)

    def find(self, box):
        self.found.append(box)


class _FakeBox:
    def __init__(self, name):
        self.name = name


class _FakeCatalogue:
    def __init__(self, name):
        self.name = name
        self.to_box_kwargs = None

    def to_box(self, **kwargs):
        self.to_box_kwargs = kwargs
        return _FakeBox(self.name)


# =============================================================================
# VoidFindersParameters
# =============================================================================


def test_void_finders_parameters_to_dict_keys():
    params = _fresh_params()
    assert set(params.to_dict) == {
        "revolver_zobov",
        "svf",
        "revolver_voxel",
        "popcorn",
        "sparkling",
        "pylians",
    }
    assert params.to_dict["svf"]["densth"] == -0.8


@pytest.mark.parametrize(
    "attr",
    [
        "revolver_zobov",
        "svf",
        "revolver_voxel",
        "popcorn",
        "sparkling",
        "pylians",
    ],
)
def test_void_finders_parameters_setter_updates_namespace(attr):
    params = _fresh_params()
    setattr(params, attr, {"environment": "env", "new_key": 1})
    namespace = getattr(params, attr)
    assert isinstance(namespace, Namespace)
    assert namespace.environment == "env"
    assert namespace.new_key == 1


def test_void_finders_parameters_setter_rejects_non_dict():
    params = _fresh_params()
    with pytest.raises(TypeError, match="Expected a dict"):
        params.svf = ["not", "a", "dict"]


# =============================================================================
# SearchPipeline
# =============================================================================


def test_search_pipeline_creates_workdir_and_exposes_properties(tmp_path):
    workdir = tmp_path / "out" / "nested"
    buffers = {"cat": pd.DataFrame()}
    pipe = _pipeline(
        tmp_path,
        models=[PopCorn],
        workdir=workdir,
        catalogue_load_buffer=buffers,
        to_box_kwargs={"a": 1},
    )
    assert workdir.is_dir()
    assert pipe.models == [PopCorn]
    assert pipe.workdir == workdir
    assert pipe.catalogue_load_buffer is buffers
    assert pipe.catalogue_load_kwargs == {"sep": r"\s+"}
    assert pipe.to_box_kwargs == {"a": 1}
    assert pipe.class_models["PopCorn"] == "popcorn"
    assert isinstance(pipe.models_parameters, VoidFindersParameters)
    assert "SearchPipeline" in repr(pipe)


def test_load_catalogue_from_dataframe(tmp_path):
    pipe = _pipeline(tmp_path, workdir=tmp_path)
    df = pd.DataFrame({"x": [1.0]})
    with mock.patch.object(
        search_pipeline, "read_table", return_value="cat"
    ) as read:
        assert pipe._load_catalogue(buffer=df, name="c1") == "cat"
    read.assert_called_once_with(path_or_buffer=df, name="c1")


def test_load_catalogue_from_path_uses_load_kwargs(tmp_path):
    pipe = _pipeline(
        tmp_path,
        workdir=tmp_path,
        catalogue_load_kwargs={"sep": ","},
    )
    path = tmp_path / "cat.txt"
    with mock.patch.object(
        search_pipeline, "read_table", return_value="cat"
    ) as read:
        assert pipe._load_catalogue(buffer=path, name="c1") == "cat"
    read.assert_called_once_with(path_or_buffer=path, sep=",", name="c1")


def test_load_catalogue_invalid_buffer(tmp_path):
    pipe = _pipeline(tmp_path, workdir=tmp_path)
    with pytest.raises(ValueError, match="Invalid Buffer"):
        pipe._load_catalogue(buffer=42, name="c1")


def test_get_box_with_dict_kwargs(tmp_path):
    pipe = _pipeline(
        tmp_path,
        workdir=tmp_path,
        catalogue_load_buffer={"a": pd.DataFrame(), "b": pd.DataFrame()},
        to_box_kwargs={"k": 1},
    )
    catalogues = []

    def fake_read_table(path_or_buffer, name):
        cat = _FakeCatalogue(name)
        catalogues.append(cat)
        return cat

    with mock.patch.object(search_pipeline, "read_table", fake_read_table):
        boxes = list(pipe._get_box())

    assert [b.name for b in boxes] == ["a", "b"]
    assert all(c.to_box_kwargs == {"k": 1} for c in catalogues)


def test_get_box_with_list_kwargs(tmp_path):
    pipe = _pipeline(
        tmp_path,
        workdir=tmp_path,
        catalogue_load_buffer={"a": pd.DataFrame(), "b": pd.DataFrame()},
        to_box_kwargs=[{"k": 1}, {"k": 2}],
    )
    catalogues = []

    def fake_read_table(path_or_buffer, name):
        cat = _FakeCatalogue(name)
        catalogues.append(cat)
        return cat

    with mock.patch.object(search_pipeline, "read_table", fake_read_table):
        boxes = list(pipe._get_box())

    assert [b.name for b in boxes] == ["a", "b"]
    assert [c.to_box_kwargs for c in catalogues] == [{"k": 1}, {"k": 2}]


def test_get_model_injects_workdir_and_run_dir(tmp_path):
    pipe = _pipeline(tmp_path, workdir=tmp_path)
    model = pipe.get_model(model=PopCorn, catalog_name="cat1")
    assert isinstance(model, PopCorn)
    assert model.kwargs["workdir"] == tmp_path
    assert model.kwargs["run_work_dir"] == "popcorn_cat1"
    assert model.kwargs["densth"] == -0.8


def test_box_series_search_runs_every_model_on_every_box(tmp_path):
    PopCorn.instances.clear()
    pipe = _pipeline(
        tmp_path,
        models=[PopCorn],
        workdir=tmp_path,
        catalogue_load_buffer={"a": pd.DataFrame(), "b": pd.DataFrame()},
        to_box_kwargs={},
    )
    with mock.patch.object(
        search_pipeline,
        "read_table",
        lambda path_or_buffer, name: _FakeCatalogue(name),
    ):
        pipe.box_series_search()

    assert len(PopCorn.instances) == 2
    assert [m.found[0].name for m in PopCorn.instances] == ["a", "b"]


def test_run_model_with_pid(capsys):
    model = PopCorn()
    box = _FakeBox("a")
    search_pipeline._run_model_with_pid(model.find, box)
    out = capsys.readouterr().out
    assert "STARTING PopCorn" in out
    assert "FINISHED PopCorn" in out
    assert model.found == [box]
