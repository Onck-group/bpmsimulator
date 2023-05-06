# -*- coding: utf-8 -*-
"""
Script containing jobmaker test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
from unittest.mock import patch, mock_open
import pathlib
import os
import pytest
import bpmsimulator.utils.jobmaker as jobmaker

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)


class JobMakerTestCase(unittest.TestCase):
    """JobMakerTestCase"""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.holdingdirectory = jobmaker.create_directory("calcdir")
        self.directory = jobmaker.create_directory(
            self.holdingdirectory / "Nup49_lowcharge"
        )
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_slurm_file = (
            (parent_directory / "resources/expected_slurm.sh").absolute().as_posix()
        )
        self.expected_py_file = (
            (parent_directory / "resources/examplegromacssinglemol.py")
            .absolute()
            .as_posix()
        )
        self.input_filename = "Nup49_lowcharge.txt"
        self.input_location = (
            (parent_directory / "resources" / self.input_filename).absolute().as_posix()
        )
        self.actual_py_filename = self.directory / "Nup49_lowcharge_calc.py"
        self.actual_droplet_py_filename = self.directory / "Nup49_multi_calc.py"
        self.actual_video_py_filename = self.directory / "Nup49_lowcharge_video_calc.py"
        self.actual_lifetime_py_filename = self.directory / "Nup49_lowcharge_lifetime_calc.py"
        self.slurm_input_args = {
            "walltime": "02-00:00:00",
            "nodes": 1,
            "ntaskspernode": 1,
            "jobname": "Nup49_lowcharge_calc.py",
            "mailtype": "ALL",
            "partition": "shortq",
            "pyscriptname": "Nup49_lowcharge_calc.py",
            "modules": ["gmx"],
            "nthreads": 1,
        }
        self.actual_slurm_file = self.directory / "Nup49_lowcharge_submit.sh"
        self.actual_video_slurm_file = (
            self.directory / "Nup49_lowcharge_video_submit.sh"
        )
        self.actual_lifetime_slurm_file = (
            self.directory / "Nup49_lowcharge_lifetime_submit.sh"
        )
        self.actual_array_py_file = self.holdingdirectory / "jobarray_calc.py"
        self.actual_array_slurm_file = self.holdingdirectory / "jobarray_submit.sh"
        self.expected_droplet_py_file = (
            (parent_directory / "resources/examplegromacsdroplet.py")
            .absolute()
            .as_posix()
        )
        self.expected_slab_py_file = (
            (parent_directory / "resources/examplegromacsslab.py").absolute().as_posix()
        )
        self.expected_video_py_file = (
            (parent_directory / "resources/examplegromacsvideo.py")
            .absolute()
            .as_posix()
        )
        self.expected_video_slurm_file = (
            (parent_directory / "resources/expected_video_slurm.sh")
            .absolute()
            .as_posix()
        )
        self.expected_lifetime_py_file = (
            (parent_directory / "resources/examplegromacslifetime.py")
            .absolute()
            .as_posix()
        )
        self.expected_lifetime_slurm_file = (
            (parent_directory / "resources/expected_lifetime_slurm.sh")
            .absolute()
            .as_posix()
        )

        self.expected_array_py_file = (
            (parent_directory / "resources/examplebatchrunner.py").absolute().as_posix()
        )
        self.expected_array_slurm_file = (
            (parent_directory / "resources/examplebatchrunner.sh").absolute().as_posix()
        )
        self.input_composition = {
            "proteins": [
                {
                    "filename": self.input_filename,
                    "frequency": 3,
                }
            ],
        }
        self.input_name = "Nup49_lowcharge"

        self.created_files = [
            self.actual_array_py_file,
            self.actual_array_slurm_file,
            self.actual_droplet_py_filename,
            self.actual_py_filename,
            self.actual_slurm_file,
            self.actual_video_py_filename,
            self.actual_video_slurm_file,
            self.directory / self.input_filename,
        ]

    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        [
            os.remove(filename)
            for filename in self.created_files
            if os.path.isfile(filename)
        ]
        

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.jobarrayrunner.open", new_callable=mock_open)
    def test_create_array_submission(self, pyopenmock, slopenmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_single_mol_job_folder(
            self.input_location,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )

        SLURM_ARGS = {
            "walltime": "00-02:00:00",
            "nodes": 1,
            "ntaskspernode": 56,
            "mailtype": "ALL",
            "partition": "shortq",
            "modules": ["gmx"],
        }
        jobmaker.create_array_submission(
            self.holdingdirectory, "jobarray", SLURM_ARGS=SLURM_ARGS
        )
        pyopenmock.assert_any_call(self.actual_array_py_file.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_array_slurm_file.as_posix(), "w")
        with open(self.expected_array_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)
        with open(self.expected_array_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            LOGGER.debug(slopenmock().write.arg_calls)
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.shutil.copy")
    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_single_mol_job_folder(self, pyopenmock, slopenmock, shutilmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_single_mol_job_folder(
            self.input_location,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )

        pyopenmock.assert_any_call(self.actual_py_filename.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_slurm_file.as_posix(), "w")
        shutilmock.assert_any_call(self.input_location, self.directory)

        with open(self.expected_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)
        with open(self.expected_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_droplet_job_folder(self, pyopenmock, slopenmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_droplet_job_folder(
            self.input_composition,
            self.input_name,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )

        pyopenmock.assert_any_call(self.actual_py_filename.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_slurm_file.as_posix(), "w")

        with open(self.expected_droplet_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)
        with open(self.expected_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_slab_job_folder(self, pyopenmock, slopenmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_slab_job_folder(
            self.input_composition,
            self.input_name,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )
        pyopenmock.assert_any_call(self.actual_py_filename.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_slurm_file.as_posix(), "w")

        with open(self.expected_slab_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_video_job_folder(self, pyopenmock, slopenmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_video_job_folder(
            self.input_composition,
            self.input_name,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )

        pyopenmock.assert_any_call(self.actual_video_py_filename.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_video_slurm_file.as_posix(), "w")
        with open(self.expected_video_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_video_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_lifetime_job_folder(self, pyopenmock, slopenmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_lifetime_job_folder(
            self.input_composition,
            self.input_name,
            SLURM_ARGS=self.slurm_input_args,
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )

        pyopenmock.assert_any_call(self.actual_lifetime_py_filename.as_posix(), "w")
        slopenmock.assert_any_call(self.actual_lifetime_slurm_file.as_posix(), "w")
        LOGGER.debug(f"{slopenmock().write.call_args_list}")
        with open(self.expected_lifetime_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            pyopenmock().write.assert_any_call(expected_contents)

        with open(self.expected_lifetime_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            slopenmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.shutil.copy")
    def test_copy_input_file(self, shutilmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.copy_input_file(self.input_location, self.directory)
        shutilmock.assert_any_call(self.input_location, self.directory)

    def test_create_directory(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        self.assertTrue(os.path.isdir(self.directory))
        if self.directory.is_dir():
            os.removedirs(self.directory)

    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_droplet_input_script(self, openmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_droplet_input_script(
            self.input_composition,
            self.actual_py_filename,
            "GROMACS",
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
        )
        openmock.assert_any_call(self.actual_py_filename, "w")
        with open(self.expected_droplet_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.grompy.open", new_callable=mock_open)
    def test_create_single_mol_input_script(self, openmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_single_mol_input_script(
            self.input_filename,
            self.actual_py_filename,
            "GROMACS",
            mdpfiles={"test": "filename"},
            protein_type="1BPA",
            nthreads=1,
        )
        openmock.assert_any_call(self.actual_py_filename, "w")
        with open(self.expected_py_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    @patch("bpmsimulator.utils.jobmaker.slurmwriter.open", new_callable=mock_open)
    def test_create_slurm_script(self, openmock):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        jobmaker.create_slurm_script(self.actual_slurm_file, **self.slurm_input_args)
        openmock.assert_any_call(self.actual_slurm_file, "w")
        with open(self.expected_slurm_file, "r") as exp_file:
            expected_contents = exp_file.read()
            openmock().write.assert_any_call(expected_contents)

    def test_create_filename(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_name = "calcdir/Nup49_lowcharge/Nup49_lowcharge_slurm.sh"
        actual_name = jobmaker.create_filename(
            self.input_filename, ".txt", "_slurm.sh", self.directory
        )
        self.assertEqual(expected_name, actual_name)
