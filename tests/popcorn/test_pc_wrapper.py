# #!/usr/bin/env python3
# # -*- coding: utf-8 -*-
# # Copyright (c) 2023 - 2024, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
# #                            Paz Dante, Ruiz Andres, Correa Carlos
# # License: MIT
# # Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# # All rights reserved.

# # =============================================================================
# # IMPORTS
# # =============================================================================
# import os
# import pathlib
# import shutil
# import tempfile
# from unittest import mock

# import pytest

# from voidfindertk.popcorn import _pc_wrapper
# from voidfindertk.svf_popcorn import FileNames
# from voidfindertk.utils.images_manager import GetEnv

# # =============================================================================
# # TESTS APPTAINER
# # =============================================================================

# executables_path = pathlib.Path(GetEnv.CACHE_PATH) / GetEnv.POPCORN
# path_to_current_file = pathlib.Path(os.path.abspath(__file__))


# @pytest.mark.skipif(
#     not shutil.which("apptainer") or not executables_path.exists(),
#     reason="Popcorn SIF image not found, skipping test.",
# )
# def test_popcorn_pipeline_apptainer(mkbox):

#     params = {
#         "shot_noise_threshold": 15,
#     }
#     expected_files = []
#     # Paths for file
#     mock_dir = (
#         path_to_current_file.parent.parent
#         / "mock_data"
#         / "svf_apptainer_files"
#     )
#     fparams = {
#         "TRSFILE": mock_dir / FileNames.TRSFILE,
#         "SPHFILE": mock_dir / FileNames.SPHFILE,
#         "POPFILE": mock_dir / FileNames.POPFILE,
#         "AUXFILES": mock_dir,
#         "RAWPOPFILE": mock_dir / FileNames.RAWPOPFILE,
#         "PAIRSFILE": mock_dir / FileNames.PAIRSFILE,
#     }
#     # Frist i will modify parameterse of vars.conf related with the input files
#     for key, value in fparams.items():
#         _pc_wrapper.read_and_modify_config(
#             config_file_path=mock_dir / FileNames.CONFIG,
#             section="INPUT_PARAMS",
#             parameter=key,
#             new_value=str(value),
#         )

#     with tempfile.TemporaryDirectory() as tempdir:
#         dir_ = pathlib.Path(os.path.abspath(tempdir))

#         _pc_wrapper.read_and_modify_config(
#             config_file_path=mock_dir / FileNames.CONFIG,
#             section="INPUT_PARAMS",
#             parameter="MINRADIUS",
#             new_value=str(params["shot_noise_threshold"]),
#         )

#         # Run without openmp/mpi
#         _pc_wrapper.popcorn_void_finder_apptainer(
#             bin_path=executables_path,
#             conf_file_path=mock_dir / FileNames.CONFIG,
#             work_dir_path=dir_,
#             omp_threads=None,
#             num_procs=None,
#         )

#         # Run with openmp/mpi
#         _pc_wrapper.popcorn_void_finder_apptainer(
#             bin_path=executables_path,
#             conf_file_path=mock_dir / FileNames.CONFIG,
#             work_dir_path=dir_,
#             omp_threads=4,
#             num_procs=4,
#         )

#         _pc_wrapper.compute_intersects_apptainer(
#             bin_path=executables_path,
#             conf_file_path=mock_dir / FileNames.CONFIG,
#             work_dir_path=dir_,
#         )

#         _pc_wrapper.clean_duplicates_apptainer(
#             bin_path=executables_path,
#             conf_file_path=mock_dir / FileNames.CONFIG,
#             work_dir_path=dir_,
#         )
#         import ipdb

#         ipdb.set_trace()
#         output_files = os.listdir(dir_)
#     assert sorted(output_files) == sorted(expected_files)


# # =============================================================================
# # TESTS
# # =============================================================================


# def test_popcorn_void_finder():
#     parameters1 = {
#         "bin_path": "bin_path",
#         "conf_file_path": "conf_file_path",
#         "work_dir_path": ".",
#         "cores": 1,
#     }

#     parameters2 = {
#         "bin_path": "bin_path",
#         "conf_file_path": "conf_file_path",
#         "work_dir_path": ".",
#         "cores": None,
#     }

#     with mock.patch("sh.Command") as shcommand:
#         _pc_wrapper.popcorn_void_finder(**parameters1)

#     with mock.patch("sh.Command") as shcommand2:

#         _pc_wrapper.popcorn_void_finder(**parameters2)

#     popcorn = shcommand2("popcorn", search_paths=["bin_path"])

#     shcommand("mpirun").assert_called_with(
#         "-np",
#         str(parameters1["cores"]),
#         "--bind-to",
#         "core",
#         str(shcommand("popcorn", search_paths=[parameters1["bin_path"]])),
#         f"config={parameters1['conf_file_path']}",
#         _cwd=parameters1["work_dir_path"],
#         _out=shcommand("mpirun").call_args[1]["_out"],
#         _err_to_out=True,
#     )

#     popcorn.assert_called_with(
#         f"config={parameters2['conf_file_path']}",
#         _cwd=parameters2["work_dir_path"],
#         _out=shcommand2("mpirun").call_args[1]["_out"],
#         _err_to_out=True,
#     )
#     # Had to take out lambda function explicitly otherwise is imposible to get
#     # the same reference


# def test_compute_intersects():
#     parameters = {
#         "bin_path": "bin_path",
#         "conf_file_path": "conf_file_path",
#         "work_dir_path": ".",
#     }

#     with mock.patch("sh.Command") as shcommand:
#         _pc_wrapper.compute_intersects(**parameters)

#     shcommand(
#         "compute_intersecs", search_paths=[parameters["bin_path"]]
#     ).assert_called_once_with(
#         f"config={parameters['conf_file_path']}",
#         _cwd=parameters["work_dir_path"],
#         _out=shcommand("ANY").call_args[1]["_out"],
#         _err_to_out=True,
#     )


# def test_clean_duplicates():
#     parameters = {
#         "bin_path": "bin_path",
#         "conf_file_path": "conf_file_path",
#         "work_dir_path": ".",
#     }

#     with mock.patch("sh.Command") as shcommand:
#         _pc_wrapper.clean_duplicates(**parameters)

#     shcommand(
#         "clean_duplicates", search_paths=[parameters["bin_path"]]
#     ).assert_called_once_with(
#         f"config={parameters['conf_file_path']}",
#         _cwd=parameters["work_dir_path"],
#         _out=shcommand("ANY").call_args[1]["_out"],
#         _err_to_out=True,
#     )


# def test_read_and_modify_config():
#     # mock_config = mock.create_autospec(configparser.ConfigParser)
#     parameters = {
#         "config_file_path": "config_file_path",
#         "section": "section",
#         "parameter": "parameter",
#         "new_value": "new_value",
#     }
#     # autospec of configparser
#     with mock.patch("configparser.ConfigParser", autospec=True) as config:
#         _pc_wrapper.read_and_modify_config(**parameters)

#         config.optionxform.assert_called_once
#         config().read.assert_called_once_with(parameters["config_file_path"])
#         config().has_section.assert_called_with(parameters["section"])
#         config().set.assert_called_once_with(
#             parameters["section"],
#             parameters["parameter"],
#             parameters["new_value"],
#         )
#         config().write.assert_called_once
