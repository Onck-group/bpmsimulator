# -*- coding: utf-8 -*-
"""
Script containing slurmjobwriter test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import os
import bpmsimulator.hpc.slurmjobwriter as slurmjobwriter

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.WARN)

class SlurmJobWriterTestCase(unittest.TestCase):
    """SlurmJobWriterTestCase"""
    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.expected_file = (parent_directory / "resources/expected_slurm.sh").absolute().as_posix()
        self.input_args = {"walltime":"02-00:00:00",
                           "nodes":1,
                           "ntaskspernode":1,
                           "jobname":"Nup49_lowcharge_calc.py",
                           "mailtype":"ALL",
                           "partition":"shortq",
                           "pyscriptname":"Nup49_lowcharge_calc.py",
                           "modules":["gmx"]}
        self.actual_file = "example_slurm.sh"
    def tearDown(self):
        """Clean up after tests.

        Returns
        -------
        None.

        """
        if os.path.isfile(self.actual_file):
            os.remove(self.actual_file)
    def test_create_slurm_file(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        actual_file = slurmjobwriter.create_slurm_file(self.actual_file, **self.input_args)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            with open(self.actual_file, "r") as act_file:
                actual_contents = act_file.read()
                self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_create_slurm_file_contents(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        
        actual_contents = slurmjobwriter.create_slurm_file_contents(**self.input_args)
        with open(self.expected_file, "r") as exp_file:
            expected_contents = exp_file.read()
            self.assertMultiLineEqual(expected_contents, actual_contents)
    def test_write_slurm_section(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """#!/bin/bash
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=Nup49_lowcharge_calc.py
#SBATCH --mail-type=ALL
#SBATCH --partition=shortq
"""
        actual_section = slurmjobwriter.write_slurm_section(walltime="02-00:00:00",
                                                            nodes=1,
                                                            ntaskspernode=1,
                                                            jobname="Nup49_lowcharge_calc.py",
                                                            mailtype="ALL",
                                                            partition="shortq")
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_write_modules_and_envsetup(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """source ~/.bashrc
module add gmx

source activate 1bpa

"""
        actual_section = slurmjobwriter.write_modules_and_envsetup(["gmx"], "1bpa")
        self.assertMultiLineEqual(expected_section, actual_section)
    def test_write_python_call(self):
        """Test expected information is written.

        Returns
        -------
        None.

        """
        expected_section = """
sbatch --dependency=afternotok:${SLURM_JOBID} $0

python Nup49_lowcharge_calc.py &> Nup49_lowcharge_calc.log

exit_code=$(tail -1  Nup49_lowcharge_calc.log)
exit_code="${exit_code: -1}"

echo $exit_code
"""
        actual_section = slurmjobwriter.write_python_call("Nup49_lowcharge_calc.py")
        self.assertMultiLineEqual(expected_section, actual_section)