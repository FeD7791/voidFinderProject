#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# IMPORTS
# =============================================================================

import ctypes
import os
import pathlib
import shutil
import tempfile
from unittest import mock


import pytest


from voidfindertk.utils.images_manager import GetEnv
from voidfindertk.zobov import _zb_wrapper

# =============================================================================
# TESTS APPTAINER
# =============================================================================
executables_path = pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.ZOBOV


@pytest.mark.skipif(
    not shutil.which("apptainer") or not executables_path.exists(),
    reason="Zobov SIF image not found, skipping test.",
)
def test_run_zobov_pipeline_in_apptainer(mkbox):
    """Test the apptainer run voztie apptainer interface.
    Test the output of zobov1.2 vozinit.

    Condition: Should have apptainer and the zobov1.2 image.
    """

    path_to_current_file = pathlib.Path(os.path.abspath(__file__))
    box = mkbox()
    zobov_params = {
        "buffer_size": 0.8,
        "box_size": box.size(),
        "number_of_divisions": 2,
        "density_threshold": 0.2,
        "vozinit_exe": "output_vozinit",
        "particles_in_zones": "part_in_zone",
        "zones_in_void": "zones_in_void",
        "output_jozov": "output_txt",
    }
    # A normal run should output the following files:
    output_files = [
        "zones_in_void.dat",
        "out.txt",
        "adjoutput_vozinit.dat",
        "part.output_vozinit.00.00.01",
        "scroutput_vozinit",
        "voloutput_vozinit.dat",
        "part.output_vozinit.01.01.01",
        "part.output_vozinit.01.00.01",
        "part.output_vozinit.00.00.00",
        "part.output_vozinit.01.01.00",
        "output_txt.dat",
        "part_in_zone.dat",
        "part.output_vozinit.00.01.01",
        "part.output_vozinit.01.00.00",
        "out.raw",
        "part.output_vozinit.00.01.00",
    ]

    output_list = []

    with tempfile.TemporaryDirectory() as dir_:
        path_dir = pathlib.Path(os.path.abspath(dir_))
        _zb_wrapper.write_input(
            box=box,
            path_executable=path_to_current_file.parent.parent.parent
            / "voidfindertk/zobov/zobov_loader.so",
            raw_file_path=path_dir / "out.raw",
            txt_file_path=path_dir / "out.txt",
        )

        _zb_wrapper.run_vozinit_apptainer(
            vozinit_dir_path=executables_path,
            input_file_path=path_dir / "out.raw",
            buffer_size=zobov_params["buffer_size"],
            box_size=zobov_params["box_size"],
            number_of_divisions=zobov_params["number_of_divisions"],
            executable_name=zobov_params["vozinit_exe"],
            work_dir_path=dir_,
        )

        combinations = _zb_wrapper.generate_division_combinations(
            numdiv=zobov_params["number_of_divisions"]
        )
        for combination in combinations:
            _zb_wrapper.run_voz1b1_apptainer(
                input_file_path=path_dir / "out.raw",
                buffer_size=zobov_params["buffer_size"],
                box_size=zobov_params["box_size"],
                executable_name=zobov_params["vozinit_exe"],
                number_of_divisions=zobov_params["number_of_divisions"],
                binary_division=combination,
                voz1b1_dir_path=executables_path,
                work_dir_path=dir_,
            )
        _zb_wrapper.run_voztie_apptainer(
            number_of_divisions=zobov_params["number_of_divisions"],
            executable_name=zobov_params["vozinit_exe"],
            voztie_dir_path=executables_path,
            work_dir_path=dir_,
        )
        _zb_wrapper.run_jozov_apptainer(
            jozov_dir_path=executables_path,
            executable_name=zobov_params["vozinit_exe"],
            output_name_particles_in_zones=zobov_params["particles_in_zones"],
            output_name_zones_in_void=zobov_params["zones_in_void"],
            output_name_text_file=zobov_params["output_jozov"],
            density_threshold=zobov_params["density_threshold"],
            work_dir_path=dir_,
        )
        output_list = os.listdir(path_dir)
    assert sorted(output_list) == sorted(output_files)


# =============================================================================
# TESTS
# =============================================================================


def test_run_vozinit(load_mock_data):

    params = {
        "input_file_path": pathlib.Path("."),
        "buffer_size": 2,
        "box_size": 1000,
        "number_of_divisions": 2,
        "executable_name": "vozinit",
        "work_dir_path": pathlib.Path("./workdir"),
        "vozinit_dir_path": pathlib.Path("./vozinit"),
    }

    # mock the class and run
    with mock.patch("sh.Command") as shcommand:
        _zb_wrapper.run_vozinit(**params)

    shcommand(
        "vozinit", search_paths=[params["vozinit_dir_path"]]
    ).assert_called_once_with(
        str(params["input_file_path"]),
        str(params["buffer_size"]),
        str(params["box_size"]),
        str(params["number_of_divisions"]),
        str(params["executable_name"]),
        _cwd=params["work_dir_path"],
        _out=shcommand("vozinit").call_args[1]["_out"],
        _err_to_out=True,
    )


def test_run_voz_step():

    params = {
        "preprocess_dir_path": pathlib.Path("./path/dir"),
        "executable_name": "<EXE_NAME>",
        "work_dir_path": pathlib.Path("."),
        "voz_executables_path": pathlib.Path("./exe/path"),
    }
    # Expected calls
    expected_call_1 = mock.call(
        params["voz_executables_path"] / "voz1b1", params["work_dir_path"]
    )
    expected_call_2 = mock.call(
        params["voz_executables_path"] / "voztie", params["work_dir_path"]
    )

    mock_preprocess = mock.MagicMock()

    with mock.patch("voidfindertk.zobov._zb_wrapper._move_inputs") as mock_mi:
        mock_mi.return_value = mock_preprocess

        with mock.patch("sh.Command") as mock_command:
            mock_command.return_value = mock_preprocess
            _zb_wrapper.run_voz_step(**params)

    mock_command.assert_called_once_with(
        str(params["preprocess_dir_path"] / f"scr{params['executable_name']}")
    )
    mock_preprocess.assert_called_once()
    mock_mi.assert_has_calls(
        [expected_call_1, expected_call_2], any_order=False
    )
    assert mock_mi.call_count == 2


def test_run_voz1b1():
    """Tests run_voz1b1"""
    params = {
        "input_file_path": "input_file_path",
        "buffer_size": "buffer_size",
        "box_size": "box_size",
        "executable_name": "executable_name",
        "number_of_divisions": "number_of_divisions",
        "binary_division": [0, 0, 0],
        "voz1b1_dir_path": pathlib.Path("voz1b1_dir_path"),
        "work_dir_path": ".",
    }
    args = [
        str(params["input_file_path"]),
        str(params["buffer_size"]),
        str(params["box_size"]),
        str(params["executable_name"]),
        str(params["number_of_divisions"]),
        str(params["binary_division"][0]),
        str(params["binary_division"][1]),
        str(params["binary_division"][2]),
    ]

    with mock.patch("sh.Command") as shcommand:

        _zb_wrapper.run_voz1b1(**params)

    shcommand(
        "voz1b1", search_paths=[params["voz1b1_dir_path"]]
    ).assert_called_once_with(
        *args,
        _cwd=params["work_dir_path"],
        _out=shcommand("mpirun").call_args[1]["_out"],
        _err_to_out=True,
    )


def test_run_voztie():
    """Test run_voztie"""
    params = {
        "number_of_divisions": "number_of_divisions",
        "executable_name": "executable_name",
        "voztie_dir_path": pathlib.Path("voztie_dir_path"),
        "work_dir_path": ".",
    }

    with mock.patch("sh.Command") as shcommand:
        _zb_wrapper.run_voztie(**params)

    shcommand(
        "voztie", search_paths=[params["voztie_dir_path"]]
    ).assert_called_once_with(
        params["number_of_divisions"],
        params["executable_name"],
        _cwd=params["work_dir_path"],
        _out=shcommand("mpirun").call_args[1]["_out"],
        _err_to_out=True,
    )


def test_run_jozov():
    params = {
        "jozov_dir_path": pathlib.Path("jozov_dir_path"),
        "executable_name": "executable_name",
        "output_name_particles_in_zones": "output_name_particles_in_zones",
        "output_name_zones_in_void": "output_name_zones_in_void",
        "output_name_text_file": "output_name_text_file",
        "density_threshold": "density_threshold",
        "work_dir_path": ".",
    }
    args = (
        f"adj{params['executable_name']}.dat",
        f"vol{params['executable_name']}.dat",
        f"{params['output_name_particles_in_zones']}.dat",
        f"{params['output_name_zones_in_void']}.dat",
        f"{params['output_name_text_file']}.dat",
        f"{params['density_threshold']}",
    )

    with mock.patch("sh.Command") as shcommand:
        _zb_wrapper.run_jozov(**params)

    shcommand(
        "jozov", search_paths=[params["jozov_dir_path"]]
    ).assert_called_once_with(
        *args,
        _cwd=params["work_dir_path"],
        _out=shcommand("jozov").call_args[1]["_out"],
        _err_to_out=True,
    )


def test_write_input():
    mock_box = mock.MagicMock()
    params = {
        "box": mock_box,
        "path_executable": "path_executable",
        "raw_file_path": "raw_file_path",
        "txt_file_path": "txt_file_path",
    }
    clibrary = mock.MagicMock()

    with mock.patch("ctypes.CDLL") as mock_cdll:
        mock_cdll.return_value = clibrary
        _zb_wrapper.write_input(**params)

    mock_cdll.assert_called_once_with(
        str(params["path_executable"]), mode=ctypes.RTLD_GLOBAL
    )
    clibrary.c_binary_writter.assert_called_once_with(
        mock_box.arr_.x,
        mock_box.arr_.y,
        mock_box.arr_.z,
        len(mock_box),
        str(params["raw_file_path"]).encode("utf-8"),
        str(params["txt_file_path"]).encode("utf-8"),
    )


def test_move_inputs_moves_file(tmp_path):
    # Create a fake source file in a separate directory
    src_dir = tmp_path / "src"
    dst_dir = tmp_path / "dst"
    src_dir.mkdir()
    dst_dir.mkdir()
    src_file = src_dir / "test.txt"
    src_file.write_text("Hello, world!")

    # Call the function
    result_path = _zb_wrapper._move_inputs(str(src_file), str(dst_dir))

    # Assert the file was copied
    expected_dst_file = dst_dir / "test.txt"
    assert os.path.exists(result_path)
    assert result_path == str(expected_dst_file)
    assert expected_dst_file.read_text() == "Hello, world!"


def test_move_inputs_same_directory(tmp_path):
    # Create a file in a directory
    dst_dir = tmp_path
    src_file = dst_dir / "same.txt"
    src_file.write_text("Same dir content")

    # Call the function with src and dst_dir being the same
    result_path = _zb_wrapper._move_inputs(str(src_file), str(dst_dir))

    # Assert no copying, just return the original path
    assert result_path == str(src_file)
    assert src_file.read_text() == "Same dir content"
